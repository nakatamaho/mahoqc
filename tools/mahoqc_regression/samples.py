"""The sample inputs under samples/ and their validation.

Layout (samples/README.md and docs/design/regression-harness.md, "Samples"):

  <root>/README.md
  <root>/M<6-digit milestone>/README.md (optional)
  <root>/M<6-digit milestone>/<sample>/input.json, README.md, and the XYZ
      file the input refers to, if any; and reference-input.json for a sample
      of mahoqc-gausslet-mp2, the input of mahoqc-gausslet-scf for its reference;
      a sample of mahoqc-gausslet-cc has this and space-input.json, the input of
      mahoqc-gausslet-mp2 for its active space

A sample belongs to the milestone whose directory holds it; milestone M0 is
the directory M000000, milestone G4 of the gausslet line G000004. A sample is self-contained: its geometry is inline or
an XYZ file in the sample directory, so that the directory can be copied on
its own. A sample carries no reference values. A sample name is lower case
words of letters and digits joined by hyphens, and is unique across all
milestone directories.

No entry of the samples directory, at any level, is a symbolic link; a link
is a problem and is never followed. Entries whose name begins with "." are
ignored at every level.

These checks cover the layout, the schema record, the geometry reference,
and output.directory. The complete validation of each input by the MahoQC
reader is the CTest test sample:<sample> of each sample, which runs
io_check_input (modules/io/tests/check_input.cpp) on its input.json.
"""

from __future__ import annotations

import re
from pathlib import Path

from .documents import (MILESTONE_DIRECTORY, check_xyz, is_ignored, load, output_directory_problem, printable,
                        symlink_problem)

SAMPLE_NAME = re.compile(r"[a-z0-9]+(?:-[a-z0-9]+)*")

REFERENCE_INPUT = "reference-input.json"

# The further inputs of a sample by the section of its input, in the order of their runs.
FURTHER_INPUTS = {"gausslet_mp2": (REFERENCE_INPUT,), "gausslet_cc": (REFERENCE_INPUT, "space-input.json")}

# The files of a case that hold or describe reference values; none of them
# belongs in a sample.
REFERENCE_FILES = re.compile(r"(self-reference\..*|external-reference\.json|comparison\.json|external)")


def sample_name_problem(name: str) -> str | None:
    if SAMPLE_NAME.fullmatch(name) is None:
        return (f'"{printable(name)}" is not a sample name: lower-case words of letters and digits joined by hyphens, '
                f'such as h2-inline-geometry')
    return None


def sample_directories(root: Path) -> tuple[list[Path], list[str]]:
    """Every sample directory in milestone order, and the problems of the layout."""
    root = Path(root)
    problems: list[str] = []
    samples: list[Path] = []
    if root.is_symlink():
        return samples, [printable(symlink_problem(root, "samples"))]
    if not root.is_dir():
        return samples, [printable(f"{root}: the samples directory does not exist")]
    seen: dict[str, Path] = {}
    for path in sorted(root.iterdir()):
        name = path.name
        if is_ignored(name):
            continue
        if path.is_symlink():
            problems.append(symlink_problem(path, "samples"))
            continue
        if name == "README.md" and path.is_file():
            continue
        if MILESTONE_DIRECTORY.fullmatch(name) is None or not path.is_dir():
            problems.append(f"{path}: unexpected entry in the samples directory; only README.md and milestone "
                            f"directories M<6-digit milestone> such as M000000, or G in place of M, belong there")
            continue
        for entry in sorted(path.iterdir()):
            if is_ignored(entry.name):
                continue
            if entry.is_symlink():
                problems.append(symlink_problem(entry, "samples"))
                continue
            if entry.name == "README.md" and entry.is_file():
                continue
            if not entry.is_dir():
                problems.append(f"{entry}: unexpected file in a milestone directory; it holds README.md and "
                                f"sample directories")
                continue
            problem = sample_name_problem(entry.name)
            if problem is not None:
                problems.append(f"{entry}: {problem}")
                continue
            if entry.name in seen:
                problems.append(f"sample {entry.name} is in the milestone directories {seen[entry.name].parent.name} "
                                f"and {path.name}; a sample name is unique, and a sample belongs to the first "
                                f"milestone that needs it")
                continue
            seen[entry.name] = entry
            samples.append(entry)
    return samples, [printable(problem) for problem in problems]


def check_sample(directory: Path) -> list[str]:
    """The problems of one sample directory; no symbolic link in it is followed."""
    problems: list[str] = []
    input_path = directory / "input.json"
    readme = directory / "README.md"
    if readme.is_symlink():
        problems.append(symlink_problem(readme, "samples"))
    elif not readme.is_file():
        problems.append(f"{directory}: a sample has a README.md stating what it shows and how to run it")
    elif not readme.read_bytes().strip():
        problems.append(f"{readme}: the README.md of a sample is empty")
    geometry_file = None
    inputs = ["input.json"]
    if input_path.is_symlink():
        problems.append(symlink_problem(input_path, "samples"))
    elif not input_path.is_file():
        problems.append(f"{directory}: a sample has an input.json")
    else:
        document, schema_problems = load(input_path, "mahoqc-input")
        problems += schema_problems
        if not schema_problems:
            if directory.parent.name == 'M000003' and document.get('symmetry') != {'enabled': False}:
                problems.append(f'{input_path}: historical SCF requires explicit symmetry off')
            geometry_file, input_problems = _check_input(document, directory, str(input_path))
            problems += input_problems
            for section, names in FURTHER_INPUTS.items():
                if section in document:
                    inputs += names
                    for name in names:
                        problems += _check_further_input(directory, name, section.replace("_", "-"))
    for path in sorted(directory.iterdir()):
        name = path.name
        if is_ignored(name):
            continue
        if path.is_symlink():
            if name not in (*inputs, "README.md") and name != geometry_file:
                problems.append(symlink_problem(path, "samples"))
            continue
        if name in (*inputs, "README.md") or (geometry_file is not None and name == geometry_file):
            continue
        if REFERENCE_FILES.fullmatch(name):
            problems.append(f"{path}: a sample carries no reference values; reference results belong to a "
                            f"regression case")
        else:
            problems.append(f"{path}: unexpected file in a sample directory; it holds input.json, README.md, "
                            f"and the XYZ file the input refers to")
    return problems


def _check_further_input(directory: Path, name: str, program: str) -> list[str]:
    """The input of a program that runs before that of the sample; its geometry is inline."""
    path = directory / name
    if path.is_symlink():
        return [symlink_problem(path, "samples")]
    if not path.is_file():
        return [f"{directory}: a sample of mahoqc-{program} has a {name}"]
    document, problems = load(path, "mahoqc-input")
    return problems or _check_input(document, directory, str(path))[1]


def _check_input(document: object, directory: Path, where: str) -> tuple[str | None, list[str]]:
    """The geometry file name an input refers to, if any, and the problems of the input."""
    problems: list[str] = []
    geometry_file = None
    system = document.get("system") if isinstance(document, dict) else None
    geometry = system.get("geometry") if isinstance(system, dict) else None
    if isinstance(geometry, dict) and "file" in geometry:
        name = geometry["file"]
        if not (isinstance(name, str) and name.endswith(".xyz") and not is_ignored(name)
                and "/" not in name and "\\" not in name):
            problems.append(f"{where}: system.geometry.file: a sample refers to an .xyz file in its own "
                            f"directory, by its plain file name, which does not begin with \".\"")
        elif (directory / name).is_symlink():
            problems.append(symlink_problem(directory / name, "samples"))
            geometry_file = name
        elif not (directory / name).is_file():
            problems.append(f"{where}: system.geometry.file: {name} does not exist in the sample directory")
        else:
            geometry_file = name
            problems += check_xyz(directory / name)
    output = document.get("output") if isinstance(document, dict) else None
    if isinstance(output, dict) and "directory" in output:
        problem = output_directory_problem(output["directory"])
        if problem is not None:
            problems.append(f"{where}: {problem}; it is a nonempty relative path without a \"..\" component")
    return geometry_file, problems


def check_samples(root: Path) -> tuple[int, list[str]]:
    """The number of samples and every problem of the samples directory."""
    samples, problems = sample_directories(root)
    for directory in samples:
        problems += check_sample(directory)
    return len(samples), [printable(problem) for problem in problems]

