"""The regression tree: cases, milestones, molecules, and running a case.

Layout (docs/design/regression-harness.md, "Files"):

  <root>/molecules/<name>.xyz and <name>.provenance.json
  <root>/cases/<case>/input.json, comparison.json, self-reference.<tag>.json,
      self-reference.<tag>/ (side-car files of that self reference),
      external-reference.json, external/ (inputs written for other programs)
  <root>/milestones/M<n>.json
"""

from __future__ import annotations

import copy
import os
import shutil
import subprocess
import time
from pathlib import Path

from . import exact
from .documents import (CURRENT_VERSIONS, IGNORED_FILES, SELF_REFERENCE, Comparison, DocumentError,
                        ExternalQuantity, bibliography_anchors, case_name_problem, check_molecule_provenance,
                        check_schema, check_xyz, external_precision_problems, integer_value, load,
                        milestone_number, output_directory_problem, parse_comparison, parse_external_reference,
                        parse_milestone, parse_xyz, self_reference_problems)
from .jsontext import JsonError, JsonNumber, dumps, load_file

# A run of a case labelled "fast" that takes longer than this many seconds is
# reported with a warning (docs/design/regression-harness.md, "Fast and slow").
FAST_CASE_SECONDS = 10

# The environment variables that set the thread count of common BLAS and
# LAPACK libraries and of OpenMP. Regression runs use one thread
# (docs/design/runtime-model.md, "Threads").
THREAD_VARIABLES = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                    "BLIS_NUM_THREADS", "GOTO_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")


class Case:
    def __init__(self, name: str, directory: Path, input_document: dict, comparison: Comparison,
                 external: list[ExternalQuantity] | None) -> None:
        self.name = name
        self.directory = directory
        self.input = input_document
        self.comparison = comparison
        self.external = external

    def self_reference_path(self, tag: str) -> Path:
        return self.directory / f"self-reference.{tag}.json"

    def self_reference_files(self, tag: str) -> Path:
        return self.directory / f"self-reference.{tag}"

    def self_reference_tags(self) -> list[str]:
        tags = []
        for path in sorted(self.directory.iterdir()):
            match = SELF_REFERENCE.fullmatch(path.name)
            if match and path.is_file():
                tags.append(match.group(1))
        return tags


class Tree:
    def __init__(self, root: Path, repository_root: Path | None = None) -> None:
        self.root = Path(root)
        self.repository_root = Path(repository_root) if repository_root else self.root.resolve().parent

    # -- milestones ---------------------------------------------------------

    def milestones(self) -> list[tuple[str, list[str]]]:
        """Every milestone list in milestone order. Raises DocumentError."""
        directory = self.root / "milestones"
        problems: list[str] = []
        found: list[tuple[int, str, list[str]]] = []
        if directory.is_dir():
            for path in sorted(directory.iterdir()):
                if path.name in IGNORED_FILES:
                    continue
                if path.suffix != ".json" or not path.is_file():
                    problems.append(f"{path}: only milestone lists M<n>.json belong in milestones/")
                    continue
                document, schema_problems = load(path, "mahoqc-milestone")
                if schema_problems:
                    problems += schema_problems
                    continue
                try:
                    milestone, cases = parse_milestone(document, path)
                except DocumentError as error:
                    problems += error.problems
                    continue
                found.append((milestone_number(milestone), milestone, cases))
        if problems:
            raise DocumentError(problems)
        return [(milestone, cases) for _, milestone, cases in sorted(found)]

    def case_milestones(self) -> dict[str, str]:
        """The milestone that lists each case. Raises DocumentError."""
        result: dict[str, str] = {}
        problems = []
        for milestone, cases in self.milestones():
            for case in cases:
                if case in result:
                    problems.append(f"case {case} is listed in {result[case]} and in {milestone}; "
                                    f"lists are cumulative, so a case is listed once")
                else:
                    result[case] = milestone
        if problems:
            raise DocumentError(problems)
        return result

    def cases_up_to(self, milestone: str) -> list[str]:
        """The cases of a milestone and of all earlier milestones."""
        limit = milestone_number(milestone)
        lists = self.milestones()
        if milestone not in [name for name, _ in lists]:
            raise DocumentError([f"there is no milestone list {milestone}.json"])
        return [case for name, cases in lists if milestone_number(name) <= limit for case in cases]

    def case_names(self) -> list[str]:
        directory = self.root / "cases"
        if not directory.is_dir():
            return []
        return sorted(path.name for path in directory.iterdir() if path.name not in IGNORED_FILES)

    # -- cases --------------------------------------------------------------

    def load_case(self, name: str) -> Case:
        """A case with its input and comparison. Raises DocumentError.

        The name must be a case name and name an entry of cases/, so that it
        never addresses a path outside the case directory.
        """
        problem = case_name_problem(name)
        if problem is not None:
            raise DocumentError([problem])
        directory = self.root / "cases" / name
        if name not in self.case_names() or not directory.is_dir():
            raise DocumentError([f"there is no case directory {directory}"])
        problems = []
        input_document, input_problems = load(directory / "input.json", "mahoqc-input")
        problems += input_problems
        comparison = None
        comparison_document, comparison_problems = load(directory / "comparison.json", "mahoqc-comparison")
        if comparison_problems:
            problems += comparison_problems
        else:
            try:
                comparison = parse_comparison(comparison_document, str(directory / "comparison.json"))
            except DocumentError as error:
                problems += error.problems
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
        return Case(name, directory, input_document, comparison, external)

    # -- validation ---------------------------------------------------------

    def check(self) -> list[str]:
        """Every problem of the tree: the rules of check-regression-files."""
        problems: list[str] = []
        if not self.root.is_dir():
            return [f"{self.root}: the regression directory does not exist"]
        for path in sorted(self.root.iterdir()):
            if path.name not in ("README.md", "molecules", "cases", "milestones") and path.name not in IGNORED_FILES:
                problems.append(f"{path}: unexpected entry in the regression directory")
        anchors = bibliography_anchors(self.repository_root)
        problems += self._check_molecules(anchors)
        try:
            listed = self.case_milestones()
        except DocumentError as error:
            problems += error.problems
            listed = {}
        cases = self.case_names()
        for case in listed:
            if case not in cases:
                problems.append(f"milestone {listed[case]} lists the case {case}, which does not exist")
        for case in cases:
            if case not in listed:
                problems.append(f"case {case} is not listed in any milestone")
            problems += self._check_case(case)
        return problems

    def check_one(self, name: str) -> list[str]:
        """The problems of one case, including its listing in the milestones."""
        try:
            listed = self.case_milestones()
        except DocumentError as error:
            return error.problems
        problems = [] if name in listed else [f"case {name} is not listed in any milestone"]
        if name not in self.case_names():
            return problems + [f"{self.root / 'cases' / name}: there is no such case directory"]
        return problems + self._check_case(name)

    def _check_molecules(self, anchors: set[str]) -> list[str]:
        directory = self.root / "molecules"
        problems = []
        if not directory.is_dir():
            return problems
        names = {path.name for path in directory.iterdir()}
        for name in sorted(names):
            path = directory / name
            if name in IGNORED_FILES:
                continue
            if name.endswith(".provenance.json"):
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

    def _check_case(self, name: str) -> list[str]:
        directory = self.root / "cases" / name
        problems = []
        if not directory.is_dir():
            return [f"{directory}: a case is a directory"]
        if case_name_problem(name) is not None:
            return [f"{directory}: {case_name_problem(name)}"]
        try:
            case = self.load_case(name)
        except DocumentError as error:
            return problems + error.problems
        problems += self._check_input(case)
        input_ok = not problems
        tags = case.comparison.scalar_tags
        for path in sorted(directory.iterdir()):
            entry = path.name
            match = SELF_REFERENCE.fullmatch(entry)
            if entry in ("input.json", "comparison.json", "external-reference.json"):
                continue
            if entry == "external" and path.is_dir():
                continue
            if match and path.is_file():
                tag = match.group(1)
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
                        expected = expected_echo(case, exact.parse_scalar_tag(tag))
                    except DocumentError as error:
                        problems += error.problems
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
            if target.parent != molecules or target.suffix != ".xyz":
                problems.append(f"{where}: system.geometry.file: the geometry is an .xyz file in molecules/")
            elif not target.is_file():
                problems.append(f"{where}: system.geometry.file: {geometry['file']} does not exist")
        return problems

    # -- listing for CTest --------------------------------------------------

    def test_list(self, enabled: set[str] | None) -> list[tuple[str, ...]]:
        """The tests to register, in milestone order.

        ("test", case, tag, milestone, speed, program) for a pair of a case
        and a scalar type the build enables, and ("invalid", case, milestone,
        message) for a listed case that cannot be loaded; that case is
        registered as one failing test, and the others stay registered.
        `enabled` holds the names binary32, binary64, binary128, mpfr; None
        enables all. Raises DocumentError when the milestone lists themselves
        are invalid.
        """
        result: list[tuple[str, ...]] = []
        for milestone, cases in self.milestones():
            for name in cases:
                if name in [entry[1] for entry in result]:
                    continue  # listed twice: check-regression-files reports it
                try:
                    case = self.load_case(name)
                except DocumentError as error:
                    result.append(("invalid", name, milestone, single_line("; ".join(error.problems))))
                    continue
                for tag in case.comparison.scalar_tags:
                    if enabled is None or exact.parse_scalar_tag(tag).name in enabled:
                        result.append(("test", name, tag, milestone, case.comparison.speed, case.comparison.program))
        return result


def single_line(text: str) -> str:
    """Text for one field of a tab-separated line read by CMake."""
    return " ".join(text.replace(";", ",").replace("[", "(").replace("]", ")").split())


def case_external_problems(case: Case) -> list[str]:
    """The problems of the external reference of a case against its comparison."""
    problems = []
    if case.external is None:
        return problems
    where = f"{case.directory}/external-reference.json"
    for quantity in case.external:
        if case.comparison.find(quantity.path) is None:
            problems.append(f"{where}: {quantity.path} is not listed in comparison.json")
    problems += external_precision_problems(case.comparison, case.external, where)
    return problems


def expected_echo(case: Case, scalar_type: exact.ScalarType, input_stem: str = "input") -> dict:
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
    for section in ("method", "basis"):
        if section in document:
            echo[section] = document[section]
    numerics = document["numerics"]
    numerics_echo: dict = {"scalar_type": scalar_type.name}
    if scalar_type.name == "mpfr":
        numerics_echo["precision_bits"] = numerics.get("precision_bits", JsonNumber("256"))
    numerics_echo["threads"] = numerics.get("threads", JsonNumber("1"))
    numerics_echo["thresholds"] = {}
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
             timeout: float | None = None) -> RunResult:
    """Runs a case in a scratch copy of the tree and reads its output.

    The scratch directory <work>/<tag>/<case>/ mirrors the tree: molecules/ is
    copied and the input is written to cases/<case>/input.json, so that the
    relative path of the geometry, and the default prefix of side-car files,
    are those of the case.
    """
    document = input_for_scalar_type(case.input, scalar_type)
    output = document.get("output")
    directory_text = output.get("directory", ".") if isinstance(output, dict) else "."
    problem = output_directory_problem(directory_text)
    try:
        if problem is not None:
            raise DocumentError([f"{case.directory / 'input.json'}: {problem}"])
        # Only a directory strictly inside the work directory is ever removed.
        scratch = scratch_directory(work_directory, scalar_type, case.name)
    except DocumentError as error:
        refused = RunResult(Path(work_directory), Path(work_directory) / "output.json", None, "")
        refused.problems += error.problems
        return refused
    if scratch.exists():
        shutil.rmtree(scratch)
    case_directory = scratch / "cases" / case.name
    case_directory.mkdir(parents=True)
    molecules = tree.root / "molecules"
    if molecules.is_dir():
        shutil.copytree(molecules, scratch / "molecules")
    (case_directory / "input.json").write_text(dumps(document), encoding="utf-8")
    (case_directory / directory_text).mkdir(parents=True, exist_ok=True)

    environment = dict(os.environ)
    for variable in THREAD_VARIABLES:
        environment[variable] = "1"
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
    result.problems += check_output(result.document, scalar_type, completed.returncode)
    return result


def check_output(document: object, scalar_type: exact.ScalarType, returncode: int | None) -> list[str]:
    """The checks of a regression run that precede any comparison."""
    from .compare import document_scalar_type

    problems = check_schema(document, "mahoqc-output", "output")
    if problems:
        return problems
    status = document.get("status")
    if status != "success":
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
