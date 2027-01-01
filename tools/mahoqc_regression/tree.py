"""The regression tree: milestone directories, cases, molecules, and running a case.

Layout (docs/design/regression-harness.md, "Files"):

  <root>/README.md
  <root>/molecules/<name>.xyz and <name>.provenance.json
  <root>/M<6-digit milestone>/README.md (optional)
  <root>/M<6-digit milestone>/<case>/input.json, comparison.json,
      self-reference.<tag>.json, self-reference.<tag>/ (side-car files of that
      self reference), external-reference.json, external/ (inputs written for
      other programs)

A scalar type for which the comparison specification expects an error
document (expected_errors) has no self reference; its run is checked against
the expected error (docs/design/regression-harness.md, "Expected errors").

A case belongs to the milestone whose directory holds it; milestone M0 is the
directory M000000, milestone G4 of the gausslet line G000004. A case name is unique across all milestone directories.
"""

from __future__ import annotations

import copy
import os
import shutil
import subprocess
import time
from pathlib import Path

from . import (cc_checks, cc_gradient_checks, cc_path_checks, density_checks, exact, gausslet_cc_checks,
               gausslet_checks, gausslet_mp2_checks, mp2_checks, mp2_gradient_checks, mp2_path_checks)
from .documents import (CURRENT_VERSIONS, MILESTONE_DIRECTORY, SELF_REFERENCE, Comparison,
                        DocumentError, ExpectedError, ExternalQuantity, bibliography_anchors, case_name_problem,
                        check_molecule_provenance, check_schema, check_xyz, external_precision_problems,
                        first_difference, integer_value, is_ignored, load, milestone_directory_name, milestone_number,
                        milestone_short_name, output_directory_problem, parse_comparison, parse_external_reference, parse_xyz,
                        printable, revision_problem, self_reference_problems, symlink_problem, symlinks_below,
                        symlinks_on_path)
from .jsontext import JsonError, JsonNumber, dumps, load_file

# A run of a case labelled "fast" that takes longer than this many seconds is
# reported with a warning (docs/design/regression-harness.md, "Fast and slow").
FAST_CASE_SECONDS = 10

# The environment variables that set the thread count of common BLAS and
# LAPACK libraries and of OpenMP. Regression runs use one thread
# (docs/design/runtime-model.md, "Threads").
THREAD_VARIABLES = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                    "BLIS_NUM_THREADS", "GOTO_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")

# Do not use a caller's isotope table in place of the producer's data.
# The environment variables removed from every case run. MAHOQC_BASIS_DATA_DIR
# chooses the basis-set data directory outside the input; without it the
# executable of the build tree reads the data directory of the build tree, the
# copy of the committed source directory, so that self references are always
# produced from the committed data (docs/design/basis.md, "Finding the data
# directory"; docs/design/regression-harness.md, "Running a case").
REMOVED_VARIABLES = ("MAHOQC_BASIS_DATA_DIR", "MAHOQC_ISOTOPE_DATA_DIR")


class Case:
    def __init__(self, name: str, directory: Path, input_document: dict, comparison: Comparison,
                 external: list[ExternalQuantity] | None, milestone: str | None = None) -> None:
        self.name = name
        self.directory = directory
        self.input = input_document
        self.comparison = comparison
        self.external = external
        # The short name of the milestone (M0) whose directory holds the case.
        self.milestone = milestone

    def self_reference_path(self, tag: str) -> Path:
        return self.directory / f"self-reference.{tag}.json"

    def self_reference_files(self, tag: str) -> Path:
        return self.directory / f"self-reference.{tag}"

    def stored_self_reference_entries(self, tag: str) -> list[Path]:
        """The self-reference.<tag>.json file and self-reference.<tag>/
        directory of a type that exist (as anything), in that order; for a
        type with an expected error each is a problem."""
        return [path for path in (self.self_reference_path(tag), self.self_reference_files(tag))
                if path.exists() or path.is_symlink()]

    def self_reference_tags(self) -> list[str]:
        tags = []
        for path in sorted(self.directory.iterdir()):
            match = SELF_REFERENCE.fullmatch(path.name)
            if match and path.is_file() and not path.is_symlink():
                tags.append(match.group(1))
        return tags


class Layout:
    """What the directories of a regression tree hold, and the problems of its layout.

    `milestones` holds (number, short name, directory, case names) in milestone
    order; `locations` maps a case name to every milestone directory that
    holds a directory of that name.
    """

    def __init__(self) -> None:
        self.milestones: list[tuple[tuple[int, int], str, Path, list[str]]] = []
        self.locations: dict[str, list[tuple[str, Path]]] = {}
        self.problems: list[str] = []


class Tree:
    def __init__(self, root: Path, repository_root: Path | None = None) -> None:
        self.root = Path(root)
        self.repository_root = Path(repository_root) if repository_root else self.root.resolve().parent

    # -- layout and milestones ----------------------------------------------

    def layout(self) -> Layout:
        """The milestone directories, their cases, and every problem of the layout.

        A problem is an entry of the regression directory other than the
        regular file README.md, the directory molecules/, and milestone
        directories M<6 digits> or G<6 digits>; an entry of a milestone directory other than
        the regular file README.md and case directories; a case directory
        whose name is not a case name; a case name used in more than one
        milestone directory; and a symbolic link at any of these levels, which
        is never followed. Entries whose name begins with "." are ignored.
        Non-printable characters of names are escaped in the problems.
        """
        result = Layout()
        if self.root.is_symlink():
            result.problems.append(printable(symlink_problem(self.root, "regressions")))
            return result
        if not self.root.is_dir():
            result.problems.append(printable(f"{self.root}: the regression directory does not exist"))
            return result
        for path in sorted(self.root.iterdir()):
            name = path.name
            if is_ignored(name):
                continue
            if path.is_symlink():
                result.problems.append(symlink_problem(path, "regressions"))
                continue
            if name == "README.md":
                if not path.is_file():
                    result.problems.append(f"{path}: README.md of the regression directory is a regular file")
                continue
            if name == "molecules":
                if not path.is_dir():
                    result.problems.append(f"{path}: molecules of the regression directory is a directory")
                continue
            if MILESTONE_DIRECTORY.fullmatch(name) is None or not path.is_dir():
                result.problems.append(f"{path}: unexpected entry in the regression directory; only README.md, "
                                       f"molecules/, and milestone directories M<6-digit milestone> such as "
                                       f"M000000, or G in place of M, belong there")
                continue
            number = milestone_number(name)
            short = milestone_short_name(number)
            cases = []
            for entry in sorted(path.iterdir()):
                if is_ignored(entry.name):
                    continue
                if entry.is_symlink():
                    result.problems.append(symlink_problem(entry, "regressions"))
                    continue
                if entry.name == "README.md" and entry.is_file():
                    continue
                if not entry.is_dir():
                    result.problems.append(f"{entry}: unexpected file in a milestone directory; it holds "
                                           f"README.md and case directories")
                    continue
                problem = case_name_problem(entry.name)
                if problem is not None:
                    result.problems.append(f"{entry}: {problem}")
                    continue
                cases.append(entry.name)
                result.locations.setdefault(entry.name, []).append((short, entry))
            result.milestones.append((number, short, path, cases))
        result.milestones.sort(key=lambda entry: entry[0])
        for case, places in sorted(result.locations.items()):
            if len(places) > 1:
                where = " and ".join(str(directory.parent.name) for _, directory in places)
                result.problems.append(f"case {case} is in the milestone directories {where}; a case name is "
                                       f"unique, and a case belongs to the first milestone that needs it")
        result.problems = [printable(problem) for problem in result.problems]
        return result

    def milestones(self) -> list[tuple[str, list[str]]]:
        """Every milestone, by its short name, with its cases, in milestone order.

        Raises DocumentError when the layout has a problem, so that a misplaced
        or misnamed case never goes unregistered.
        """
        layout = self.layout()
        if layout.problems:
            raise DocumentError(layout.problems)
        return [(short, cases) for _, short, _, cases in layout.milestones]

    def case_milestones(self) -> dict[str, str]:
        """The short name of the milestone that holds each case. Raises DocumentError."""
        return {case: milestone for milestone, cases in self.milestones() for case in cases}

    def cases_up_to(self, milestone: str) -> list[str]:
        """The cases of a milestone and of all earlier milestones; for a G milestone all of M are
        earlier, and for an M milestone none of G is.

        `milestone` is the short name (M0) or the directory name (M000000).
        Raises DocumentError, and ValueError for a name that is not a
        milestone name.
        """
        limit = milestone_number(milestone)
        layout = self.layout()
        if layout.problems:
            raise DocumentError(layout.problems)
        if limit not in [number for number, _, _, _ in layout.milestones]:
            raise DocumentError([f"there is no milestone directory {self.root / milestone_directory_name(limit)}"])
        return [case for number, _, _, cases in layout.milestones if number <= limit for case in cases]

    def case_names(self) -> list[str]:
        """Every case name found in a milestone directory."""
        return sorted(self.layout().locations)

    def find_case(self, name: str) -> tuple[str, Path]:
        """The short milestone name and the directory of a case. Raises DocumentError.

        The name must be a case name and name a directory in exactly one
        milestone directory, so that it never addresses a path outside the
        tree.
        """
        problem = case_name_problem(name)
        if problem is not None:
            raise DocumentError([problem])
        places = self.layout().locations.get(name, [])
        if not places:
            raise DocumentError([f"there is no case directory {name} in a milestone directory of {self.root}"])
        if len(places) > 1:
            where = " and ".join(str(directory.parent.name) for _, directory in places)
            raise DocumentError([f"case {name} is in the milestone directories {where}; a case name is unique"])
        return places[0]

    # -- cases --------------------------------------------------------------

    def load_case(self, name: str) -> Case:
        """A case with its input and comparison. Raises DocumentError."""
        milestone, directory = self.find_case(name)
        # No file of a case is read through a symbolic link.
        links = symlinks_below(directory)
        if links:
            raise DocumentError([symlink_problem(link, "regressions") for link in links])
        problems = []
        input_document, input_problems = load(directory / "input.json", "mahoqc-input")
        problems += input_problems
        geometry_links = self._geometry_links(directory, input_document)
        if geometry_links:
            raise DocumentError([symlink_problem(link, "regressions") for link in geometry_links])
        comparison = None
        comparison_document, comparison_problems = load(directory / "comparison.json", "mahoqc-comparison")
        if comparison_problems:
            problems += comparison_problems
        else:
            try:
                comparison = parse_comparison(comparison_document, str(directory / "comparison.json"))
            except DocumentError as error:
                problems += error.problems
        if (directory.parent.name == 'M000003' and comparison and comparison.program == 'mahoqc-scf'
                and not input_problems and input_document.get('symmetry') != {'enabled': False}):
            problems.append(f'{directory}: historical SCF requires explicit symmetry off')
        external = None
        external_path = directory / "external-reference.json"
        if external_path.exists():
            document, external_problems = load(external_path, "mahoqc-external-reference")
            if external_problems:
                problems += external_problems
            else:
                try:
                    external = parse_external_reference(document, str(external_path), directory,
                                                        bibliography_anchors(self.repository_root))
                except DocumentError as error:
                    problems += error.problems
        if problems:
            raise DocumentError(problems)
        return Case(name, directory, input_document, comparison, external, milestone)

    def _geometry_links(self, directory: Path, document: object) -> list[Path]:
        """The symbolic links on the path of the geometry file an input refers to."""
        system = document.get("system") if isinstance(document, dict) else None
        geometry = system.get("geometry") if isinstance(system, dict) else None
        if isinstance(geometry, dict) and isinstance(geometry.get("file"), str):
            return symlinks_on_path(self.root, directory / geometry["file"])
        return []

    # -- validation ---------------------------------------------------------

    def check(self) -> list[str]:
        """Every problem of the tree: the rules of check-regression-files."""
        layout = self.layout()
        problems = list(layout.problems)
        if not self.root.is_dir() or self.root.is_symlink():
            return problems
        anchors = bibliography_anchors(self.repository_root)
        problems += self._check_molecules(anchors)
        for case, places in sorted(layout.locations.items()):
            for _, directory in places:
                problems += self._check_case(directory)
        return [printable(problem) for problem in problems]

    def check_one(self, name: str) -> list[str]:
        """The problems of one case."""
        try:
            _, directory = self.find_case(name)
        except DocumentError as error:
            return error.problems
        return [printable(problem) for problem in self._check_case(directory)]

    def _check_molecules(self, anchors: set[str]) -> list[str]:
        directory = self.root / "molecules"
        problems = []
        if directory.is_symlink() or not directory.is_dir():
            # layout() reports it.
            return problems
        names = {path.name for path in directory.iterdir() if not is_ignored(path.name)}
        for name in sorted(names):
            path = directory / name
            if path.is_symlink():
                problems.append(symlink_problem(path, "regressions"))
            elif name.endswith(".provenance.json"):
                stem = name[: -len(".provenance.json")]
                if f"{stem}.xyz" not in names:
                    problems.append(f"{path}: there is no geometry {stem}.xyz")
                document, schema_problems = load(path, "mahoqc-molecule-provenance")
                problems += schema_problems or check_molecule_provenance(document, str(path), anchors)
            elif name.endswith(".xyz"):
                if f"{name[:-4]}.provenance.json" not in names:
                    problems.append(f"{path}: the geometry has no provenance record {name[:-4]}.provenance.json")
                problems += check_xyz(path)
            else:
                problems.append(f"{path}: only .xyz geometries and .provenance.json records belong in molecules/")
        return problems

    def _check_case(self, directory: Path) -> list[str]:
        problems = []
        try:
            case = self.load_case(directory.name)
        except DocumentError as error:
            return problems + error.problems
        if case.directory != directory:
            # The name is in two milestone directories; layout() reports it.
            return problems
        problems += self._check_input(case)
        problems += self.check_reference_case(case)
        input_ok = not problems
        tags = case.comparison.success_tags
        error_tags = case.comparison.error_tags
        for path in sorted(directory.iterdir()):
            entry = path.name
            if is_ignored(entry):
                continue
            match = SELF_REFERENCE.fullmatch(entry)
            if entry in ("input.json", "comparison.json", "external-reference.json"):
                continue
            if entry == "external" and path.is_dir():
                continue
            if match and path.is_file():
                tag = match.group(1)
                if tag in error_tags:
                    problems.append(f"{path}: the comparison specification expects an error document for {tag}; "
                                    f"no self reference is stored for an expected error")
                    continue
                if tag not in tags:
                    problems.append(f"{path}: the comparison specification does not list the scalar type {tag}")
                    continue
                try:
                    raw = path.read_bytes()
                    document = load_file(path)
                except (OSError, JsonError) as error:
                    problems.append(str(error))
                    continue
                expected = None
                if input_ok:
                    try:
                        expected = expected_echo(case, exact.parse_scalar_tag(tag), output=document)
                    except DocumentError as error:
                        problems += error.problems
                if case.comparison.program == 'mahoqc-scf' and directory.parent.name == 'M000003':
                    results = document.get('results') if isinstance(document, dict) else None
                    record = results.get('symmetry') if isinstance(results, dict) else None
                    historical = {'enabled': False, 'selection': 'historical_off', 'geometry_used': 'original'}
                    if not isinstance(record, dict) or record.get('enabled') is not False or (
                            record != historical and record.get('selection') != 'off'):
                        problems.append(f'{path}: missing or invalid disabled symmetry record')
                problems += self_reference_problems(document, tag, str(path), case.comparison,
                                                    case.self_reference_files(tag), raw, expected)
                continue
            if path.is_dir() and entry.startswith("self-reference."):
                if not case.self_reference_path(entry[len("self-reference."):]).is_file():
                    problems.append(f"{path}: side-car directory without its self reference")
                continue
            problems.append(f"{path}: unexpected file in a case directory")
        for tag in tags:
            if not case.self_reference_path(tag).is_file():
                problems.append(f"{directory}: the comparison specification lists {tag}, so the self "
                                f"reference self-reference.{tag}.json is required")
        problems += case_external_problems(case)
        return problems

    def _check_input(self, case: Case) -> list[str]:
        where = str(case.directory / "input.json")
        document = case.input
        problems = []
        numerics = document.get("numerics")
        if not isinstance(numerics, dict):
            return [f"{where}: numerics: an object is required"]
        if numerics.get("scalar_type") != "binary64":
            problems.append(f"{where}: numerics.scalar_type: the input of a case names binary64")
        if "precision_bits" in numerics:
            problems.append(f"{where}: numerics.precision_bits: not given in the binary64 input of a case")
        if "threads" in numerics and integer_value(numerics["threads"]) != 1:
            problems.append(f"{where}: numerics.threads: regression runs use one thread")
        output = document.get("output")
        if output is not None and not isinstance(output, dict):
            problems.append(f"{where}: output: an object is required")
        elif isinstance(output, dict) and "directory" in output:
            problem = output_directory_problem(output["directory"])
            if problem is not None:
                problems.append(f"{where}: {problem}; it is a nonempty relative path without a \"..\" "
                                f"component")
        system = document.get("system")
        geometry = system.get("geometry") if isinstance(system, dict) else None
        if not (isinstance(geometry, dict) and list(geometry) == ["file"] and isinstance(geometry["file"], str)):
            problems.append(f"{where}: system.geometry: a case refers to its geometry by file and never copies it")
        else:
            target = (case.directory / geometry["file"]).resolve()
            molecules = (self.root / "molecules").resolve()
            if target.parent != molecules or target.suffix != ".xyz" or is_ignored(target.name):
                problems.append(f"{where}: system.geometry.file: the geometry is an .xyz file in molecules/")
            elif not target.is_file():
                problems.append(f"{where}: system.geometry.file: {geometry['file']} does not exist")
        return problems

    def check_reference_case(self, case: Case) -> list[str]:
        """The case whose program runs first (docs/design/regression-harness.md, "Chains of programs")."""
        where, name = str(case.directory / "comparison.json"), case.comparison.reference_case
        needs = REFERENCE_PROGRAMS.get(case.comparison.program)
        if name is None or needs is None:
            return [f"{where}: reference_case: required for {' and '.join(REFERENCE_PROGRAMS)} and for no other program"
                    ] if needs or name is not None else []
        program, section, key = needs
        try:
            first = self.load_case(name)
        except DocumentError as error:
            return [f"{where}: reference_case: {problem}" for problem in error.problems]
        problems = []
        if first.comparison.program != program:
            problems.append(f"{where}: reference_case: {name} is no case of {program}")
        if milestone_number(first.milestone) > milestone_number(case.milestone):
            problems.append(f"{where}: reference_case: {name} belongs to a later milestone")
        for tag in case.comparison.scalar_tags:
            if tag not in first.comparison.success_tags:
                problems.append(f"{where}: reference_case: {name} has no successful run in {tag}")
        given = case.input.get(section)
        path = f"../../{first.directory.parent.name}/{name}/output.json"
        if not isinstance(given, dict) or given.get(key) != path:
            problems.append(f"{case.directory / 'input.json'}: {section}.{key}: {path} is required, the output "
                            f"of the reference case")
        return problems

    # -- listing for CTest --------------------------------------------------

    def test_list(self, enabled: set[str] | None) -> list[tuple[str, ...]]:
        """The tests to register, in milestone order.

        ("test", case, tag, milestone, speed, program, outcome) for a pair of
        a case and a scalar type the build enables, the outcome being
        "success" or, for a type with an expected error, "expected-error";
        and ("invalid", case, milestone,
        message) for a case that cannot be loaded; that case is registered as
        one failing test, and the others stay registered. The milestone is its
        short name (M0). `enabled` holds the names binary32, binary64,
        binary128, mpfr; None enables all. Raises DocumentError when the
        layout of the tree has a problem (Tree.layout).
        """
        result: list[tuple[str, ...]] = []
        for milestone, cases in self.milestones():
            for name in cases:
                try:
                    case = self.load_case(name)
                except DocumentError as error:
                    result.append(("invalid", name, milestone, single_line("; ".join(error.problems))))
                    continue
                for tag in case.comparison.scalar_tags:
                    if enabled is None or exact.parse_scalar_tag(tag).name in enabled:
                        outcome = "expected-error" if tag in case.comparison.expected_errors else "success"
                        result.append(("test", name, tag, milestone, case.comparison.speed, case.comparison.program,
                                       outcome))
        return result


def single_line(text: str) -> str:
    """Text for one field of a tab-separated line read by CMake."""
    return " ".join(printable(text).replace(";", ",").replace("[", "(").replace("]", ")").split())


def reference_revision_problems(case: Case, tags: list[str]) -> list[str]:
    """The self references of `tags` whose source revision does not identify a commit.

    A file that is missing or cannot be read is left to the caller, which
    reports it where it reads the file.
    """
    problems = []
    for tag in tags:
        path = case.self_reference_path(tag)
        if not path.is_file():
            continue
        try:
            document = load_file(path)
        except JsonError:
            continue
        problem = revision_problem(document, str(path))
        if problem is not None:
            problems.append(problem)
    return problems


def case_external_problems(case: Case) -> list[str]:
    """The problems of the external reference of a case against its comparison."""
    problems = []
    if case.external is None:
        return problems
    where = f"{case.directory}/external-reference.json"
    for quantity in case.external:
        entry = case.comparison.find(quantity.path)
        if entry is None:
            problems.append(f"{where}: {quantity.path} is not listed in comparison.json")
        elif entry.integer:
            # docs/design/regression-harness.md, "Integer results".
            problems.append(f"{where}: {quantity.path} is an integer result; an external reference lists no "
                            f"integer entry, integer results are compared with self references only")
    problems += external_precision_problems(case.comparison, case.external, where)
    return problems


def positive_threshold(key: str, record: dict, scalar: exact.ScalarType):
    try:
        value = exact.real_of_json(record[key])
        if value is not None:
            rounded = (exact.round_to_binary(value, scalar.name) if scalar.is_binary
                       else exact.round_significand(value, scalar.precision_bits))
            if rounded > 0:
                return rounded
    except (exact.NumberError, exact.EncodingError):
        pass
    raise DocumentError([f"{key} must be finite and positive in {scalar.tag}"])


def check_geometry_limits(effective: dict, supplied: dict, scalar: exact.ScalarType,
                          unavailable: bool) -> None:
    """Check effective lengths, not the decimal text retained by the echo."""

    if unavailable and effective["symmetry_distance"] is None and effective["symmetry_arithmetic"] is None:
        return
    distance = positive_threshold("symmetry_distance", effective, scalar)
    positive_threshold("symmetry_arithmetic", effective, scalar)
    if "symmetry_distance" in supplied and distance != positive_threshold("symmetry_distance", supplied, scalar):
        raise DocumentError([f"Effective symmetry_distance differs from the override in {scalar.tag}"])


EXTENDED_SCF_PROGRAMS = ("mahoqc-scf-gradient", "mahoqc-optimize", "mahoqc-frequencies", "mahoqc-mp2",
                         "mahoqc-mp2-gradient", "mahoqc-ci", "mahoqc-cc", "mahoqc-cc-gradient")
MP2_PROGRAMS = ("mahoqc-mp2", "mahoqc-mp2-gradient")
GAUSSLET_PROGRAMS = (gausslet_checks.PROGRAM, gausslet_mp2_checks.PROGRAM, gausslet_cc_checks.PROGRAM)
# Programs that read the output of another one: that program, and the section and key with its path.
REFERENCE_PROGRAMS = {gausslet_mp2_checks.PROGRAM: (gausslet_checks.PROGRAM, "gausslet_mp2", "reference"),
                      gausslet_cc_checks.PROGRAM: (gausslet_mp2_checks.PROGRAM, "gausslet_cc", "space")}
MP2_DIAGNOSTICS = {"mp2_energy_change", "mp2_orbital_gradient", "mp2_resolution", "mp2_gap",
                   "mp2_denominator", "mp2_metric", "mp2_frame", "mp2_leakage", "mp2_character_factor"}


def ci_echo(controls: dict, system: dict, output: dict) -> dict:
    """Expand case controls, including the product of open-shell labels."""
    try:
        multiplicity = controls.get('multiplicity', system['multiplicity'])
        defaults = dict(multiplicity=multiplicity, twice_ms=JsonNumber(str(integer_value(multiplicity) - 1)),
                        roots=JsonNumber('1'), max_iterations=JsonNumber('100'), solver='auto',
                        leading_determinants=JsonNumber('5'), memory_mib=JsonNumber('1024'), write_integrals=False)
        if controls['method'] != 'casci':
            defaults['frozen_core'] = JsonNumber('0')
        if 'species' not in controls:
            defaults['species'] = 'all'
            if controls['method'] != 'cis':
                ci = output['results']['ci']
                codes = {x['label']: integer_value(x['code']) for x in ci['blocking']['labels']}
                code = 0
                for orbital in ci['orbitals']['active']:
                    if orbital['class'] == 'open':
                        code ^= codes[orbital['label']]
                defaults['species'], = [name for name, value in codes.items() if value == code]
        if 'density' in controls:
            defaults = defaults | controls
            return defaults | {'density': density_checks.DEFAULTS | controls['density']}
        return defaults | controls
    except (AttributeError, KeyError, TypeError, ValueError):
        raise DocumentError(['Invalid CI controls or orbital labels']) from None


def extended_thresholds(program: str, echo: dict, supplied: dict, output: dict | None, scalar: exact.ScalarType) -> dict:
    """Validate diagnostics separately from defaults that enter the echo."""
    keys = {"overlap_eigenvalue", "energy_change", "orbital_gradient"}
    geometry = {"symmetry_distance", "symmetry_arithmetic"}
    diagnostics = {"gradient_symmetry"}
    limits = set()
    path = mp2_path_checks.asks_for_mp2(program, echo)  # optimization or frequencies with MP2
    cc_path = cc_path_checks.model_of(program, echo) is not None
    if path:
        keys.add("mp2_response")
        diagnostics |= MP2_DIAGNOSTICS | {"mp2_response_resolution", "gradient_noise", "energy_resolution"}
    elif program in MP2_PROGRAMS:
        diagnostics = set(MP2_DIAGNOSTICS)
        if program == "mahoqc-mp2-gradient":
            keys.add("mp2_response")
            diagnostics |= {"gradient_symmetry", "mp2_response_resolution"}
    elif program == "mahoqc-ci":
        keys.update(('ci_residual', 'ci_energy_change'))
        diagnostics = {'ci_spin_squared', 'ci_cluster', 'ci_resolution', 'ci_gap', 'ci_metric',
                       'ci_angular', 'ci_generator'}
        limits = set(density_checks.RDM_LIMITS) if 'density' in echo['ci'] else set()
    elif cc_path or program == "mahoqc-cc-gradient":  # the first with CCSD or CCSD(T) along a path
        keys.update(cc_gradient_checks.THRESHOLDS)
        diagnostics = set(cc_gradient_checks.DIAGNOSTICS)
        if cc_path:
            diagnostics |= {"gradient_noise", "energy_resolution"}
    elif program == "mahoqc-cc":
        keys.update(("cc_residual", "cc_energy_change"))
        diagnostics = {"cc_metric", "cc_forbidden"}
    elif program != "mahoqc-scf-gradient":
        diagnostics.add("energy_resolution")
    if program == "mahoqc-frequencies":
        keys.add("finite_difference_step")
    elif program == "mahoqc-optimize":
        keys.update(("max_force", "rms_force", "max_displacement", "rms_displacement"))
    if not isinstance(supplied, dict) or not supplied.keys() <= keys | {"symmetry_distance"}:
        raise DocumentError([f"{program} input has invalid threshold keys"])
    effective = output.get("thresholds") if isinstance(output, dict) else None
    if limits and isinstance(effective, dict):
        # Applied limits of the density checks: all positive, one record for each check.
        for key in sorted(limits):
            records = effective.get(key)
            if not isinstance(records, list) or not all(isinstance(r, dict) for r in records):
                raise DocumentError([f"Invalid effective {key}"])
            for record in records:
                positive_threshold("limit", record, scalar)
        density_checks.check_record(output, scalar)
        effective = {key: value for key, value in effective.items() if key not in limits}
    density = ("mp2_density" if path or program == "mahoqc-mp2-gradient" else
               "cc_density" if cc_path or program == "mahoqc-cc-gradient" else None)
    if density and isinstance(effective, dict):
        # The limits of the density checks are compared with their records below.
        if not isinstance(effective.get(density), list):
            raise DocumentError([f"Invalid effective {density}"])
        effective = {key: value for key, value in effective.items() if key != density}
    if not isinstance(effective, dict) or effective.keys() != keys | geometry | diagnostics:
        raise DocumentError([f"Invalid effective {program} threshold keys"])
    results = output.get("results")
    if not isinstance(results, dict):
        raise DocumentError(["Missing results"])
    frequency = program == "mahoqc-frequencies"
    reference = results.get("reference") if frequency else results
    if program == "mahoqc-optimize":
        final = results.get("final_geometry")
        atoms = final.get("atoms") if isinstance(final, dict) else None
        expected = echo["system"]["geometry"]["atoms"]
        if (not isinstance(atoms, list) or not all(isinstance(a, dict) for a in atoms)
                or [a.get("element") for a in atoms] != [a["element"] for a in expected]):
            raise DocumentError(["Invalid results.final_geometry atom order"])
    symmetry = reference.get("symmetry") if isinstance(reference, dict) else None
    enabled = echo["symmetry"]["enabled"]
    if (not isinstance(symmetry, dict) or (frequency and "symmetry" in results) or not isinstance(enabled, bool)
            or symmetry.get("enabled") is not enabled
            or symmetry.get("selection") not in (("full", "requested", "partial_aufbau") if enabled else ("off",))
            or not isinstance(symmetry.get("detected_group"), str) or not symmetry["detected_group"]
            or (enabled and symmetry["detected_group"] == "undetermined")):
        raise DocumentError(["Invalid results.reference.symmetry" if frequency else "Invalid results.symmetry"])
    unavailable = len(echo["system"]["geometry"]["atoms"]) == 1 or symmetry["detected_group"] == "undetermined"
    inactive = set()
    if program == 'mahoqc-ci' and symmetry.get('working_group') not in ('O(3)', 'Cinfv', 'Dinfh'):
        inactive.update(('ci_angular', 'ci_generator'))
    if (cc_path or program in ("mahoqc-cc", "mahoqc-cc-gradient")) and not enabled:
        inactive.update({"cc_forbidden", "cc_multipliers_forbidden"} & diagnostics)
    if path or program in MP2_PROGRAMS:
        try:
            mp2 = mp2_path_checks.mp2_member(program, results) if path else results.get("mp2")
        except (KeyError, TypeError):
            mp2 = None
        blocks = mp2.get("blocks") if isinstance(mp2, dict) else None
        if not isinstance(blocks, dict) or any(integer_value(blocks.get(k)) is None
                                               for k in ("candidates", "transformed")):
            raise DocumentError(["Missing MP2 block counts"])
        if not enabled:
            inactive.update(("mp2_frame", "mp2_leakage"))
        if not integer_value(blocks["transformed"]):
            inactive.add("mp2_denominator")
        if (not enabled or not integer_value(blocks["candidates"])
                or symmetry.get("working_group") in ("O(3)", "Cinfv", "Dinfh")):
            inactive.add("mp2_character_factor")
    for key, value in effective.items():
        if key in inactive or (unavailable and key in geometry):
            if value is not None:
                raise DocumentError([f"Expected null {key}"])
        elif not isinstance(value, JsonNumber if scalar.name in ("binary32", "binary64") else str):
            raise DocumentError([f"Wrong effective type for {key}"])
    check_geometry_limits(effective, supplied, scalar, unavailable)
    if unavailable and "symmetry_distance" in supplied:
        positive_threshold("symmetry_distance", supplied, scalar)
    for key in (keys | diagnostics) - inactive:
        value = positive_threshold(key, effective, scalar)
        if key == "mp2_response":
            requested = positive_threshold(key, supplied, scalar) if key in supplied else None
            mp2_gradient_checks.check_response_threshold(value, requested, scalar)
        elif key in cc_gradient_checks.THRESHOLDS and program != "mahoqc-cc":
            pass  # a request above the default is not in effect: cc_gradient_checks.check_thresholds
        elif key in supplied and value != positive_threshold(key, supplied, scalar):
            raise DocumentError([f"Effective {key} differs from the override in {scalar.tag}"])
    if program in ("mahoqc-cc", "mahoqc-cc-gradient"):
        cc_checks.check_record(output, scalar)
    if program == "mahoqc-cc-gradient":
        cc_gradient_checks.check_record(output, scalar)
        retained = integer_value(results["orthogonalization"]["retained_count"])
        cc_gradient_checks.check_thresholds(effective, supplied, retained, scalar)
    if program in MP2_PROGRAMS:
        mp2_checks.check_record(output, scalar)
    if program == "mahoqc-mp2-gradient":
        mp2_gradient_checks.check_record(output, scalar)
    if path:
        mp2_path_checks.check_record(program, output, supplied, scalar)
    if cc_path:
        cc_path_checks.check_record(program, output, supplied, scalar)
    return {key: effective[key] for key in keys} | supplied


def wide_defaults(section: dict, supplied: dict, output: dict | None, scalar: exact.ScalarType) -> None:
    """The defaults of `optimization` in a wide type are texts with the digits of the type: that of the output, if it is
    the default rounded to the type."""
    written = output.get("input") if isinstance(output, dict) else None
    written = written.get("optimization") if isinstance(written, dict) else None
    for key, node in section.items():
        if key in supplied or key == "max_iterations":
            continue
        quantity = written.get(key) if isinstance(written, dict) else None
        text = quantity.get("value") if isinstance(quantity, dict) else None
        name = f"input.optimization.{key}"
        if not isinstance(text, str) or (positive_threshold(name, {name: text}, scalar)
                                         != positive_threshold(name, {name: node["value"]}, scalar)):
            raise DocumentError([f"{name} is not its default in {scalar.tag}"])
        node["value"] = text


def expected_echo(case: Case, scalar_type: exact.ScalarType, input_stem: str = "input",
                  *, output: dict | None = None) -> dict:
    """The echo of the case input for a scalar type, as the MahoQC reader writes it.

    The case input after the scalar-type substitution, completed as
    docs/design/input-output-schema.md, "Output document" (member `input`)
    states: defaults filled in, and the referenced XYZ file read and echoed
    as an inline geometry in angstrom with the decimal text of the file (a
    leading plus sign dropped). The default prefix is the input file name
    without its extension, `input` for the input.json of a case.

    Raises DocumentError when the geometry file cannot be read.
    """
    document = input_for_scalar_type(case.input, scalar_type)
    echo: dict = {"schema": {"name": "mahoqc-input", "version": JsonNumber(str(CURRENT_VERSIONS["mahoqc-input"]))}}
    system = document.get("system", {})
    geometry = system.get("geometry", {})
    if isinstance(geometry, dict) and "file" in geometry:
        atoms, problems = parse_xyz(case.directory / geometry["file"])
        if problems:
            raise DocumentError(problems)
        geometry_echo = {"unit": "angstrom",
                         "atoms": [{"element": element,
                                    "position": [JsonNumber(text[1:] if text.startswith("+") else text)
                                                 for text in coordinates]}
                                   for element, coordinates in atoms]}
    else:
        geometry_echo = {"unit": geometry.get("unit", "angstrom"),
                         "atoms": [{"element": atom.get("element"), "position": atom.get("position")}
                                   for atom in geometry.get("atoms", [])]}
    echo["system"] = {"geometry": geometry_echo, "charge": system.get("charge"),
                      "multiplicity": system.get("multiplicity")}
    for section in ("method", "basis", "symmetry"):
        if section in document:
            echo[section] = document[section]
    numerics = document["numerics"]
    numerics_echo: dict = {"scalar_type": scalar_type.name}
    if scalar_type.name == "mpfr":
        numerics_echo["precision_bits"] = numerics.get("precision_bits", JsonNumber("256"))
    numerics_echo["threads"] = numerics.get("threads", JsonNumber("1"))
    numerics_echo["thresholds"] = {}
    program = case.comparison.program if case.comparison else None
    if program in EXTENDED_SCF_PROGRAMS:
        if (not isinstance(document.get("method"), dict) or not isinstance(document.get("basis"), dict)
                or not isinstance(document.get("symmetry", {}), dict)
                or not isinstance(document.get("frequencies", {}), dict)
                or not isinstance(document.get("optimization", {}), dict)):
            raise DocumentError([f"Invalid {program} case sections"])
        echo["method"] = {"max_iterations": JsonNumber("200"), "guess": {"kind": "core"}} | document["method"]
        echo["basis"] = {"functions": "spherical"} | document["basis"]
        echo["symmetry"] = {"enabled": True} | document.get("symmetry", {})
        path = mp2_path_checks.asks_for_mp2(program, document)
        if path or program in MP2_PROGRAMS:
            controls = document.get("mp2", {})
            if not isinstance(controls, dict) or not controls.keys() <= {"frozen_core", "memory_mib"}:
                raise DocumentError(["Invalid mp2 controls"])
            echo["mp2"] = {"frozen_core": JsonNumber("0"), "memory_mib": JsonNumber("512")} | controls
            if program == "mahoqc-mp2-gradient":
                echo["mp2_gradient"] = mp2_gradient_checks.echo(document.get("mp2_gradient", {}))
            elif path:
                echo["mp2_gradient"] = mp2_path_checks.echo(document.get("mp2_gradient", {}))
        if cc_path_checks.model_of(program, document) is not None:
            echo["cc"] = cc_path_checks.cc_echo(document.get("cc", {}), document["method"].get("name"), scalar_type)
            echo["cc_gradient"] = mp2_path_checks.echo(document.get("cc_gradient", {}), "cc_gradient")
        if program == 'mahoqc-ci':
            echo['ci'] = ci_echo(document.get('ci'), system, output)
        elif program in ("mahoqc-cc", "mahoqc-cc-gradient"):
            echo["cc"] = cc_checks.cc_echo(document.get("cc", {}), document["method"].get("name"), scalar_type)
            if program == "mahoqc-cc-gradient":
                echo["cc_gradient"] = cc_gradient_checks.echo(document.get("cc_gradient", {}))
        elif program == "mahoqc-frequencies":
            echo["frequencies"] = {"masses": []} | document.get("frequencies", {})
        elif program == "mahoqc-optimize":
            echo["optimization"] = {
                "max_iterations": JsonNumber("100"),
                "initial_trust_radius": {"value": JsonNumber("3e-01"), "unit": "bohr"},
                "max_trust_radius": {"value": JsonNumber("1e+00"), "unit": "bohr"},
                "initial_hessian_scale": {"value": JsonNumber("5e-01"), "unit": "hartree_per_bohr_squared"},
            } | document.get("optimization", {})
            if scalar_type.name not in ("binary32", "binary64"):
                wide_defaults(echo["optimization"], document.get("optimization", {}), output, scalar_type)
        numerics_echo["thresholds"] = extended_thresholds(program, echo, numerics.get("thresholds", {}), output, scalar_type)
    elif program in ("mahoqc-scf", "mahoqc-symmetry"):
        # Only the solver defaults enter the echo. Geometry limits are
        # diagnostics; preserve the original text of any distance override.
        keys = {"overlap_eigenvalue"} if "basis" in document else set()
        if program == "mahoqc-scf":
            keys = {"overlap_eigenvalue", "energy_change", "orbital_gradient"}
        effective = output.get("thresholds") if isinstance(output, dict) else None
        geometry = {"symmetry_distance", "symmetry_arithmetic"}
        supplied = numerics.get("thresholds", {})
        if not isinstance(supplied, dict) or not supplied.keys() <= keys | {"symmetry_distance"}:
            raise DocumentError([f"{program} input has invalid threshold keys"])
        results = output.get("results") if isinstance(output, dict) else None
        symmetry = results.get("symmetry") if isinstance(results, dict) else None
        symmetry = symmetry if isinstance(symmetry, dict) else {}
        historical = symmetry.get("selection") == "historical_off" and case.milestone != "M4"
        if isinstance(effective, dict) and effective.keys() == keys | geometry:
            unavailable = (len(geometry_echo["atoms"]) == 1 or
                           (symmetry.get("enabled") is False and symmetry.get("detected_group") == "undetermined"))
            check_geometry_limits(effective, supplied, scalar_type, unavailable)
            effective = {key: effective[key] for key in keys}
        elif (program == "mahoqc-symmetry" or "symmetry_distance" in supplied or
              (not historical and (case.milestone == "M4" or symmetry))):
            raise DocumentError(["Missing effective symmetry limits"])
        try:
            valid = (isinstance(effective, dict) and effective.keys() == keys
                     and all((exact.real_of_json(v) or 0) > 0 for v in effective.values()))
        except exact.NumberError:
            valid = False
        if not valid:
            raise DocumentError([f"{program} output must record positive effective solver thresholds"])
        numerics_echo["thresholds"] = effective | supplied
    elif program == gausslet_checks.PROGRAM:
        echo |= gausslet_checks.echo(document, output, scalar_type)
        numerics_echo["thresholds"] = gausslet_checks.threshold(numerics.get("thresholds", {}), output, scalar_type)
        gausslet_checks.check_record(output, echo, scalar_type)
    elif program == gausslet_mp2_checks.PROGRAM:
        echo |= gausslet_mp2_checks.echo(document)
        gausslet_mp2_checks.check_record(output, echo, scalar_type)
    elif program == gausslet_cc_checks.PROGRAM:
        echo |= gausslet_cc_checks.echo(document, scalar_type)
        gausslet_cc_checks.check_record(output, echo, scalar_type)
    echo["numerics"] = numerics_echo
    output = document.get("output", {})
    echo["output"] = {"directory": output.get("directory", "."), "prefix": output.get("prefix", input_stem),
                      "inline_limit": output.get("inline_limit", JsonNumber("1024"))}
    return echo


# ---------------------------------------------------------------------------
# Running a case


def input_for_scalar_type(document: dict, scalar_type: exact.ScalarType) -> dict:
    """The input of a case for another scalar type.

    numerics.scalar_type is replaced and numerics.precision_bits is set for
    mpfr and removed otherwise; nothing else changes
    (docs/design/regression-harness.md, "Comparison specification").
    """
    result = copy.deepcopy(document)
    numerics = {}
    for key, value in document["numerics"].items():
        if key == "precision_bits":
            continue
        if key == "scalar_type":
            numerics[key] = scalar_type.name
            if scalar_type.name == "mpfr":
                numerics["precision_bits"] = JsonNumber(str(scalar_type.precision_bits))
        else:
            numerics[key] = value
    result["numerics"] = numerics
    return result


class RunResult:
    def __init__(self, directory: Path, output_path: Path, returncode: int | None, stderr: str) -> None:
        self.directory = directory
        self.output_path = output_path
        self.returncode = returncode
        self.stderr = stderr
        self.document: object = None
        self.problems: list[str] = []
        self.seconds: float | None = None

    @property
    def side_car_directory(self) -> Path | None:
        from .quantities import output_side_car_directory
        return output_side_car_directory(self.document, self.output_path)


def scratch_directory(work_directory: Path, scalar_type: exact.ScalarType, case_name: str) -> Path:
    """<work>/<tag>/<case>, resolved; DocumentError unless strictly inside <work>."""
    problem = case_name_problem(case_name)
    if problem is not None:
        raise DocumentError([problem])
    work = Path(work_directory).resolve()
    scratch = (work / scalar_type.tag / case_name).resolve()
    if scratch == work or work not in scratch.parents:
        raise DocumentError([f"the scratch directory {scratch} is not inside the work directory {work}"])
    return scratch


def run_case(tree: Tree, case: Case, scalar_type: exact.ScalarType, program: Path, work_directory: Path,
             timeout: float | None = None, expected: ExpectedError | None = None) -> RunResult:
    """Runs a case in a scratch copy of the tree and reads its output.

    The scratch directory <work>/<tag>/<case>/ mirrors the tree: molecules/ is
    copied and the input is written to <milestone directory>/<case>/input.json,
    so that the relative path of the geometry, and the default prefix of
    side-car files, are those of the case. With `expected`, the run is
    expected to write an error document (check_output).

    A case with a reference case runs the program of that case first, in the
    same scratch copy and from the directory of `program`; that case can have
    a reference case itself.
    """
    problem = _directory_problem(case)
    try:
        if problem is not None:
            raise DocumentError([problem])
        # Only a directory strictly inside the work directory is ever removed.
        scratch = scratch_directory(work_directory, scalar_type, case.name)
        before: list[Case] = []  # in the order of their runs
        name = getattr(case.comparison, "reference_case", None)
        if name or getattr(case.comparison, "program", None) in REFERENCE_PROGRAMS:
            _require_reference_case(tree, case)
        while name:
            before.insert(0, tree.load_case(name))
            if _directory_problem(before[0]) is not None:
                raise DocumentError([_directory_problem(before[0])])
            _require_reference_case(tree, before[0])  # so the chain ends
            name = before[0].comparison.reference_case
    except DocumentError as error:
        refused = RunResult(Path(work_directory), Path(work_directory) / "output.json", None, "")
        refused.problems += error.problems
        return refused
    if scratch.exists():
        shutil.rmtree(scratch)
    scratch.mkdir(parents=True)
    molecules = tree.root / "molecules"
    if molecules.is_dir():
        # A symbolic link is copied as a link and not followed; check-regression-files reports it.
        shutil.copytree(molecules, scratch / "molecules", symlinks=True)
    seconds = 0.0
    for first in before:
        result = _run_program(first, scalar_type, Path(program).parent / first.comparison.program, scratch, timeout)
        if result.problems:
            result.problems = [f"reference case {first.name}: {problem}" for problem in result.problems]
            return result
        seconds += result.seconds
    result = _run_program(case, scalar_type, program, scratch, timeout, expected)
    if result.seconds is not None:
        result.seconds += seconds
    return result


def _require_reference_case(tree: Tree, case: Case) -> None:
    problems = tree.check_reference_case(case)
    if problems:
        raise DocumentError(problems)


def _directory_problem(case: Case) -> str | None:
    problem = output_directory_problem(_output_directory(case.input))
    return None if problem is None else f"{case.directory / 'input.json'}: {problem}"


def _output_directory(document: dict) -> object:
    output = document.get("output")
    return output.get("directory", ".") if isinstance(output, dict) else "."


def _run_program(case: Case, scalar_type: exact.ScalarType, program: Path, scratch: Path,
                 timeout: float | None = None, expected: ExpectedError | None = None) -> RunResult:
    """Runs the program of one case in its directory of the scratch copy, and checks the output."""
    document = input_for_scalar_type(case.input, scalar_type)
    case_directory = scratch / case.directory.parent.name / case.name
    case_directory.mkdir(parents=True)
    (case_directory / "input.json").write_text(dumps(document), encoding="utf-8")
    (case_directory / _output_directory(document)).mkdir(parents=True, exist_ok=True)

    environment = dict(os.environ)
    for variable in THREAD_VARIABLES:
        environment[variable] = "1"
    for variable in REMOVED_VARIABLES:
        environment.pop(variable, None)
    output_path = case_directory / "output.json"
    result = RunResult(case_directory, output_path, None, "")
    if not Path(program).is_file() or not os.access(program, os.X_OK):
        result.problems.append(f"the program {program} does not exist or is not executable")
        return result
    started = time.monotonic()
    try:
        completed = subprocess.run([str(Path(program).resolve()), "input.json"], cwd=case_directory,
                                   env=environment, capture_output=True, timeout=timeout, check=False)
        result.seconds = time.monotonic() - started
    except subprocess.TimeoutExpired:
        result.problems.append(f"the program did not finish within {timeout} seconds")
        return result
    except OSError as error:
        result.problems.append(f"the program {program} cannot be run: {error.strerror}")
        return result
    output_path.write_bytes(completed.stdout)
    (case_directory / "stderr.txt").write_bytes(completed.stderr)
    result.returncode = completed.returncode
    result.stderr = completed.stderr.decode("utf-8", errors="replace")
    try:
        result.document = load_file(output_path)
    except JsonError as error:
        result.problems.append(f"the output is not a JSON document: {error}")
        return result
    result.problems += check_output(result.document, scalar_type, completed.returncode, expected)
    if (not result.problems and expected is None and case.comparison
            and case.comparison.program in (*EXTENDED_SCF_PROGRAMS, *GAUSSLET_PROGRAMS)):
        try:
            echo = expected_echo(case, scalar_type, output=result.document)
            difference = first_difference(result.document.get("input"), echo)
            if difference is not None:
                result.problems.append(f"{case.comparison.program} echo differs at input.{difference}")
            if case.comparison.program in GAUSSLET_PROGRAMS:
                gausslet_checks.check_files(result.document, result.side_car_directory, scalar_type)
        except DocumentError as error:
            result.problems += error.problems
    return result


def check_output(document: object, scalar_type: exact.ScalarType, returncode: int | None,
                 expected: ExpectedError | None = None) -> list[str]:
    """The checks of a regression run that precede any comparison.

    Without `expected`, the output must be a success document. With it (a
    scalar type with an expected error), it must be an error document; a
    success document is an unexpected success. Whether the error is the
    expected one is compare.compare_with_expected_error's check. The schema,
    the agreement of exit status and status, the stated scalar type, and the
    thread record are checked in both cases.
    """
    from .compare import document_scalar_type, unexpected_success

    problems = check_schema(document, "mahoqc-output", "output")
    if problems:
        return problems
    status = document.get("status")
    if expected is not None:
        if status == "success":
            problems.append(unexpected_success(expected))
        elif status != "error":
            problems.append(f'the output has status "{status}"; an error document is expected '
                            f"({expected.describe()})")
    elif status != "success":
        error = document.get("error")
        detail = f": {error.get('kind')}: {error.get('message')}" if isinstance(error, dict) else ""
        problems.append(f'the output has status "{status}"{detail}')
    if returncode is not None and (returncode == 0) != (status == "success"):
        problems.append(f'the exit status {returncode} does not agree with the status "{status}"')
    stated = document_scalar_type(document)
    if stated != scalar_type:
        problems.append(f"the output states the scalar type {stated.tag if stated else 'null'}, "
                        f"the run requested {scalar_type.tag}")
    provenance = document.get("provenance")
    threads = provenance.get("threads") if isinstance(provenance, dict) else None
    count = threads.get("linear_algebra") if isinstance(threads, dict) else None
    if integer_value(count) != 1:
        recorded = "no" if count is None else getattr(count, "text", count)
        problems.append(f"the output records {recorded} linear-algebra threads (provenance.threads."
                        f"linear_algebra); regression runs use one, and the count must be recorded")
    return problems
