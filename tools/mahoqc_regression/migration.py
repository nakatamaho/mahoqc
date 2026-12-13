"""Schema migration of the files of a regression tree and of the samples.

docs/design/regression-harness.md, "Migration": when a schema version changes,
every file of that schema is rewritten in the same commit, and no number of a
self reference, a comparison specification, or an external reference may
change.

A migration converts a document at version N to the document at version
N + 1. It is registered in MIGRATIONS under (schema name, N) as a Migration:
the conversion function and its path map. The framework sets the new version
in the schema record; the function does not.

The path map declares, for every number the migration moves, its old path and
its new path. An entry applies to its path and to everything below it, so
that renaming `provenance.threads` to `provenance.thread_counts` is one
entry. A number not covered by the map must stay at its path. The check
compares, outside the schema record, every number of every checked file path
by path: a JSON number by its text, and a string that follows the JSON number
grammar by its text. A number that changes its text, disappears, appears, or
moves without being declared is refused. For a self reference, every side-car
description must keep its file name and SHA-256 (at its mapped path), and the
side-car files themselves must be unchanged in size and checksum before and
after the files are written.

Writing is all or nothing as far as the file system allows: every new file is
first written to a temporary file next to its original, and only when all of
them exist are they renamed over the originals. An OSError while writing the
temporaries leaves every original file unchanged.

M4 upgrades inputs and echoed inputs to 2 and outputs to 3. The earlier
migration of mahoqc-output from version 1 to version 2 (M2
part C; docs/design/input-output-schema.md, "Provenance") adds
"data_files": [] to provenance, after constants_set, and "data_directory":
null to the run record when the document has one (self references are stored
without it). It moves and changes no number, so its path map is empty. The
tests exercise the framework with migrations of their own as well
(tests/test_regression_tools.py).
"""

from __future__ import annotations

import copy
import hashlib
import os
import tempfile
from pathlib import Path
from typing import Callable

from .documents import (CURRENT_VERSIONS, is_ignored, printable, schema_of, symlink_problem, symlinks_below,
                        symlinks_on_path)
from .jsontext import JsonError, JsonNumber, dump_bytes, load_file, number_texts
from .quantities import side_car_descriptions

# The schemas whose numbers the migration check covers.
CHECKED_SCHEMAS = ("mahoqc-input", "mahoqc-output", "mahoqc-comparison", "mahoqc-external-reference")


class Migration:
    """A conversion from version N to N + 1 and the paths of the numbers it moves."""

    def __init__(self, convert: Callable[[dict], dict], moves: dict[str, str] | None = None) -> None:
        self.convert = convert
        self.moves = dict(moves or {})

    def new_path(self, path: str) -> str:
        """The path of a number after the migration, by the longest declared prefix."""
        best = None
        for old in self.moves:
            if path == old or path.startswith(old + ".") or path.startswith(old + "["):
                if best is None or len(old) > len(best):
                    best = old
        return path if best is None else self.moves[best] + path[len(best):]


def output_1_to_2(document: dict) -> dict:
    """mahoqc-output 1 -> 2: provenance.data_files = [] after constants_set
    (before threads), and run.data_directory = null as the last member of run.

    Refuses (by raising) a document that already has either member, or whose
    provenance is not an object or lacks constants_set.
    """
    provenance = document.get("provenance")
    if not isinstance(provenance, dict) or "constants_set" not in provenance:
        raise ValueError("provenance is not an object with constants_set")
    if "data_files" in provenance:
        raise ValueError("provenance.data_files exists already")
    migrated_provenance = {}
    for key, value in provenance.items():
        migrated_provenance[key] = value
        if key == "constants_set":
            migrated_provenance["data_files"] = []
    result = {}
    for key, value in document.items():
        result[key] = migrated_provenance if key == "provenance" else value
    run = result.get("run")
    if isinstance(run, dict):
        if "data_directory" in run:
            raise ValueError("run.data_directory exists already")
        result["run"] = dict(run, data_directory=None)
    return result


def require_schema(document: dict, name: str, version: int) -> None:
    if not isinstance(document, dict) or document.get('schema') != {
            'name': name, 'version': JsonNumber(str(version))}:
        raise ValueError(f'expected exactly {name} version {version}')


def has_scf_method(document: dict) -> bool:
    method = document.get('method')
    return isinstance(method, dict) and method.get('name') in ('rhf', 'uhf', 'rohf')


def mark_historical_scf(document: dict) -> None:
    if 'symmetry' in document:
        raise ValueError('unexpected symmetry in historical SCF input')
    document['symmetry'] = {'enabled': False}
    method = document.get('method')
    guess = method.get('guess') if isinstance(method, dict) else None
    record = guess.get('record') if isinstance(guess, dict) else None
    if isinstance(record, dict):
        if 'symmetry' in record:
            raise ValueError('unexpected symmetry in archived guess')
        record['symmetry'] = {'enabled': False}


def input_1_to_2(document: dict) -> dict:
    require_schema(document, 'mahoqc-input', 1)
    if has_scf_method(document):
        mark_historical_scf(document)
    return document


def output_2_to_3(document: dict) -> dict:
    require_schema(document, 'mahoqc-output', 2)
    success = document.get('status') == 'success'
    scf = document.get('provenance', {}).get('program') == 'mahoqc-scf'
    if document.get('input') is not None:
        echo = document['input']
        require_schema(echo, 'mahoqc-input', 1)
        if scf:
            if success and not has_scf_method(echo):
                raise ValueError('missing SCF method in echo')
            mark_historical_scf(echo)
        echo['schema']['version'] = JsonNumber('2')
    elif success:
        raise ValueError('successful output requires input echo')
    if success and scf:
        results = document['results']
        if 'symmetry' in results:
            raise ValueError('unexpected symmetry in historical results')
        results['symmetry'] = {'enabled': False, 'selection': 'historical_off',
                               'geometry_used': 'original'}
    return document


# (schema name, version N) -> the migration from N to N + 1.
MIGRATIONS: dict[tuple[str, int], Migration] = {
    ("mahoqc-output", 1): Migration(output_1_to_2),
    ("mahoqc-input", 1): Migration(input_1_to_2),
    ("mahoqc-output", 2): Migration(output_2_to_3),
}


class MigrationError(Exception):
    def __init__(self, problems: list[str]) -> None:
        super().__init__("; ".join(problems))
        self.problems = problems


class PlannedFile:
    def __init__(self, path: Path, before: object, after: object, raw: bytes = b"") -> None:
        self.path = path
        self.before = before
        self.after = after
        self.raw = raw


def json_files(root: Path) -> list[Path]:
    """Every JSON file under `root`; none when `root` does not exist.

    Entries whose name begins with "." are ignored, and no symbolic link is
    followed or listed; plan() refuses a tree that holds one.
    """
    root = Path(root)
    return sorted(path for path in root.rglob("*.json")
                  if not any(is_ignored(part) for part in path.relative_to(root).parts)
                  and not symlinks_on_path(root, path) and path.is_file())


def side_car_directory_of(path: Path) -> Path | None:
    """The side-car directory of a self reference <milestone>/<case>/self-reference.<tag>.json."""
    name = path.name
    if name.startswith("self-reference.") and name.endswith(".json"):
        return path.parent / name[: -len(".json")]
    return None


def side_car_state(directory: Path | None) -> dict[str, tuple[int, str]]:
    """The size and SHA-256 of every file of a side-car directory."""
    if directory is None or not directory.is_dir():
        return {}
    state = {}
    for path in sorted(directory.iterdir()):
        if path.is_file():
            data = path.read_bytes()
            state[path.name] = (len(data), hashlib.sha256(data).hexdigest())
    return state


def plan(root: Path, schema: str, from_version: int,
         migrations: dict[tuple[str, int], Migration] | None = None,
         to_version: int | None = None, other_roots: tuple[Path, ...] = ()) -> list[PlannedFile]:
    """Migrates every file of `schema` in memory and checks the result.

    The files are those under `root` and under every directory of
    `other_roots` that exists (the samples directory, whose inputs are
    migrated with the inputs of the cases).

    The new version is from_version + 1. `to_version` overrides it; it exists
    for the tests, whose round trip migrates back to the old version.

    Raises MigrationError, and changes nothing, when a migration is not
    defined, a file of the schema is at another version, a migration fails,
    or a number or a side-car file of a checked file changes or moves without
    being declared.
    """
    table = MIGRATIONS if migrations is None else migrations
    if schema not in CURRENT_VERSIONS:
        raise MigrationError([f'"{schema}" is not a MahoQC schema name'])
    target = from_version + 1 if to_version is None else to_version
    migration = table.get((schema, from_version))
    if migration is None:
        raise MigrationError([f"no migration of {schema} from version {from_version} to "
                              f"{target} is defined"])
    problems: list[str] = []
    planned: list[PlannedFile] = []
    paths = json_files(root)
    for other in other_roots:
        paths += json_files(other)
    for directory in (root, *other_roots):
        if Path(directory).is_symlink():
            problems.append(symlink_problem(Path(directory), Path(directory).name))
        elif Path(directory).is_dir():
            problems += [symlink_problem(link, Path(directory).name) for link in symlinks_below(directory)]
    for path in paths:
        try:
            raw = path.read_bytes()
            document = load_file(path)
        except (OSError, JsonError) as error:
            problems.append(str(error))
            continue
        name, version = schema_of(document)
        if name != schema:
            continue
        if version != from_version:
            problems.append(f"{path}: schema {schema} version {version}, not {from_version}")
            continue
        try:
            migrated = migration.convert(copy.deepcopy(document))
        except Exception as error:  # a defect of the migration, reported per file
            problems.append(f"{path}: the migration failed: {type(error).__name__}: {error}")
            continue
        if not isinstance(migrated, dict) or schema_of(migrated)[0] != schema:
            problems.append(f"{path}: the migration did not return a document of schema {schema}")
            continue
        if migrated['schema'] != document['schema']:
            problems.append(f'{path}: only the migration framework can set the outer version')
            continue
        migrated["schema"]["version"] = JsonNumber(str(target))
        if schema in CHECKED_SCHEMAS:
            problems += number_changes(path, document, migrated, migration)
        if schema == "mahoqc-output":
            problems += side_car_changes(path, document, migrated, migration)
        planned.append(PlannedFile(path, document, migrated, raw))
    if problems:
        raise MigrationError([printable(problem) for problem in problems])
    return planned


def number_changes(path: Path, before: object, after: object, migration: Migration) -> list[str]:
    """The numbers of a document that change, appear, disappear, or move undeclared."""
    old = number_texts(before, skip=("schema",))
    new = dict(number_texts(after, skip=("schema",)))
    problems = []
    # Only this coordinated transition can change an embedded version. Check
    # the complete result too: numbers alone cannot protect hashes or paths.
    nested = False
    for name, version, convert in (('mahoqc-output', 2, output_2_to_3),
                                   ('mahoqc-input', 1, input_1_to_2)):
        if schema_of(before) == (name, version) or migration.convert is convert:
            try:
                require_schema(after, name, version + 1)
                target = convert(copy.deepcopy(before))
                target['schema']['version'] = JsonNumber(str(version + 1))
                if target != after:
                    raise ValueError('unexpected structural or data change')
                nested = name == 'mahoqc-output' and before.get('input') is not None
            except (ValueError, KeyError, TypeError, AttributeError) as error:
                problems.append(f'{path}: invalid M4 migration: {error}')
    expected: set[str] = set()
    for old_path, old_text in old:
        new_path = migration.new_path(old_path)
        expected.add(new_path)
        if nested and old_path == new_path == 'input.schema.version':
            continue
        where = old_path if new_path == old_path else f"{old_path} (declared to move to {new_path})"
        if new_path not in new:
            problems.append(f"{path}: the number {old_text} at {where} is missing after the migration")
        elif new[new_path] != old_text:
            problems.append(f"{path}: the number at {where} changes from {old_text} to {new[new_path]}")
    for new_path, new_text in new.items():
        if new_path not in expected:
            problems.append(f"{path}: the number {new_text} at {new_path} is not the declared place of any "
                            f"number before the migration")
    return problems


def side_car_changes(path: Path, before: object, after: object, migration: Migration) -> list[str]:
    """Side-car descriptions whose file or checksum changes, and files that do not match."""
    problems = []
    after_descriptions = dict(side_car_descriptions(after))
    state = side_car_state(side_car_directory_of(path))
    for old_path, description in side_car_descriptions(before):
        new_path = migration.new_path(old_path)
        moved = after_descriptions.get(new_path)
        if moved is None:
            problems.append(f"{path}: the side-car description at {old_path} is missing at {new_path} "
                            f"after the migration")
            continue
        for member in ("file", "sha256"):
            if moved.get(member) != description.get(member):
                problems.append(f"{path}: {member} of the side-car description at {old_path} changes from "
                                f"{description.get(member)} to {moved.get(member)}")
        if side_car_directory_of(path) is not None:
            recorded = state.get(str(description.get("file")))
            if recorded is None or recorded[1] != description.get("sha256"):
                problems.append(f"{path}: the side-car file {description.get('file')} does not match the "
                                f"SHA-256 of its description")
    return problems


def write(planned: list[PlannedFile]) -> None:
    """Writes every planned file: all temporaries first, then every rename.

    Raises OSError. When a temporary cannot be written, the temporaries
    written so far are removed and no original is changed. After the renames,
    the side-car directories of the self references are checked again for
    unchanged sizes and checksums.
    """
    before_state = {item.path: side_car_state(side_car_directory_of(item.path)) for item in planned}
    temporaries: list[tuple[str, Path]] = []
    try:
        for item in planned:
            data = dump_bytes(item.after)
            handle, temporary = tempfile.mkstemp(dir=item.path.parent, prefix=f".{item.path.name}.",
                                                 suffix=".partial")
            temporaries.append((temporary, item.path))
            with os.fdopen(handle, "wb") as stream:
                stream.write(data)
    except BaseException:
        for temporary, _ in temporaries:
            if os.path.exists(temporary):
                os.unlink(temporary)
        raise
    renamed = 0
    try:
        for temporary, target in temporaries:
            os.replace(temporary, target)
            renamed += 1
    except BaseException:
        # A rename failed after the temporaries were all written. Restore the
        # files already replaced from the documents held in memory.
        for (temporary, target), item in list(zip(temporaries, planned))[:renamed]:
            target.write_bytes(item.raw)
        for temporary, _ in temporaries[renamed:]:
            if os.path.exists(temporary):
                os.unlink(temporary)
        raise
    for item in planned:
        if side_car_state(side_car_directory_of(item.path)) != before_state[item.path]:
            raise OSError(f"{item.path}: its side-car files changed while the migration was written")
