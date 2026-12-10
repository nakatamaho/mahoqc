#!/usr/bin/env python3
"""The installation of the executables and the basis-set data directory.

docs/verification/basis.md, "Data directory and reading", build,
installation, and CTest registration; docs/design/basis.md, "Data directory":

  - `cmake --install` of the build into a temporary prefix; the installed
    mahoqc-integrals, with MAHOQC_BASIS_DATA_DIR removed from its environment,
    uses <prefix>/<datadir>/mahoqc/basis/bse (source "executable"), which
    holds README.md and BSE-LICENSE.txt and passes tools/check-basis-data.py;
    the installed tree moved to another prefix gives the same output outside
    the run record, with the data directory of the new prefix;
  - a second installation into the same prefix after a file was added to the
    installed data directory removes that file;
  - the build-tree copy (cmake/MahoqcDataMirror.cmake) in a scratch project
    that uses only that module: a file removed from the source directory is
    gone from the copy after the next build.

The calculation run is a named basis set when the data directory has one
(the first of index.json, on a hydrogen molecule), otherwise an unknown name,
whose error document names the directory as well. The message of that error
states the path of the data directory, which moves with the tree, so the two
documents are compared with the installation prefix in their text replaced
by a placeholder (a tree without imported basis sets, such as the commit
before the first import).

Usage: test_basis_data_installation.py --cmake CMAKE --build-dir DIR --source-dir DIR
           --bindir BINDIR --datadir DATADIR --generator GENERATOR
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


class Checks:
    def __init__(self) -> None:
        self.count = 0
        self.failures = 0

    def check(self, name: str, condition: bool, detail: str = "") -> None:
        self.count += 1
        if not condition:
            self.failures += 1
            print(f"FAIL {name}" + (f": {detail}" if detail else ""))


def run(command: list[str], **keywords) -> subprocess.CompletedProcess:
    return subprocess.run(command, capture_output=True, text=True, check=False, **keywords)


def environment_without_variable() -> dict[str, str]:
    environment = dict(os.environ)
    environment.pop("MAHOQC_BASIS_DATA_DIR", None)
    return environment


def run_installed(program: Path, input_path: Path) -> tuple[int, dict | None]:
    completed = run([str(program), str(input_path)], env=environment_without_variable())
    try:
        return completed.returncode, json.loads(completed.stdout)
    except json.JSONDecodeError:
        print(completed.stdout, completed.stderr)
        return completed.returncode, None


def write_input(directory: Path, data_directory: Path) -> Path:
    index = json.loads((data_directory / "index.json").read_text(encoding="utf-8"))
    name = next(iter(index), "no-such-basis-set")
    document = {
        "schema": {"name": "mahoqc-input", "version": 1},
        "system": {"geometry": {"unit": "bohr", "atoms": [
            {"element": "H", "position": ["0", "0", "0"]}, {"element": "H", "position": ["0", "0", "1.4"]}]},
            "charge": 0, "multiplicity": 1},
        "basis": {"name": name},
        "numerics": {"scalar_type": "binary64"},
    }
    path = directory / "input.json"
    path.write_text(json.dumps(document), encoding="utf-8")
    return path


def without_prefix(document: dict, prefix: Path) -> str:
    """The document outside its run record, as JSON text with the prefix
    (as given and resolved) replaced by a placeholder."""
    text = json.dumps({key: value for key, value in document.items() if key != "run"}, sort_keys=True)
    for form in sorted({str(prefix), os.path.realpath(prefix)}, key=len, reverse=True):
        text = text.replace(json.dumps(form)[1:-1], "<prefix>")
    return text


def install(cmake: str, build: Path, prefix: Path) -> subprocess.CompletedProcess:
    return run([cmake, "--install", str(build), "--prefix", str(prefix)])


def test_installation(checks: Checks, options, scratch: Path) -> None:
    prefix = scratch / "prefix"
    completed = install(options.cmake, options.build_dir, prefix)
    checks.check("cmake --install", completed.returncode == 0, completed.stdout + completed.stderr)
    data = prefix / options.datadir / "mahoqc" / "basis" / "bse"
    program = prefix / options.bindir / "mahoqc-integrals"
    checks.check("installed executable", program.is_file())
    for name in ("README.md", "BSE-LICENSE.txt", "index.json"):
        checks.check(f"installed {name}", (data / name).is_file())
    checker = run([sys.executable, str(options.source_dir / "tools" / "check-basis-data.py"), str(data)])
    checks.check("installed data passes check-basis-data.py", checker.returncode == 0,
                 checker.stdout + checker.stderr)
    work = scratch / "work"
    work.mkdir()
    input_path = write_input(work, data)
    status, first = run_installed(program, input_path)
    checks.check("installed run gives a document", first is not None)
    if first is None:
        return
    directory = first.get("run", {}).get("data_directory") or {}
    checks.check("installed run: source executable", directory.get("source") == "executable", str(directory))
    checks.check("installed run: the installed data directory",
                 os.path.realpath(str(directory.get("path"))) == os.path.realpath(data), str(directory))
    # The installed tree moved as a whole.
    moved = scratch / "moved"
    prefix.rename(moved)
    moved_program = moved / options.bindir / "mahoqc-integrals"
    moved_status, second = run_installed(moved_program, input_path)
    checks.check("moved tree gives a document", second is not None)
    if second is not None:
        same = without_prefix(first, prefix) == without_prefix(second, moved)
        checks.check("moved tree: same output outside the run record, apart from the prefix",
                     same and status == moved_status)
        if first.get("status") == "success":
            checks.check("moved tree: the success document does not name the prefix",
                         without_prefix(first, prefix) == json.dumps(
                             {key: value for key, value in first.items() if key != "run"}, sort_keys=True))
        moved_directory = second.get("run", {}).get("data_directory") or {}
        checks.check("moved tree: the data directory of the new prefix",
                     os.path.realpath(str(moved_directory.get("path")))
                     == os.path.realpath(moved / options.datadir / "mahoqc" / "basis" / "bse"),
                     str(moved_directory))
    moved.rename(prefix)
    # A second installation removes a file added to the installed data directory.
    extra = data / "unrecorded.json"
    extra.write_text("{}\n", encoding="utf-8")
    completed = install(options.cmake, options.build_dir, prefix)
    checks.check("second cmake --install", completed.returncode == 0, completed.stdout + completed.stderr)
    checks.check("second installation removed the added file", not extra.exists())
    checks.check("second installation kept the data", (data / "index.json").is_file())


def test_mirror(checks: Checks, options, scratch: Path) -> None:
    project = scratch / "mirror-project"
    source = scratch / "mirror-source"
    shutil.copytree(options.source_dir / "tests" / "fixtures" / "basis-data" / "valid", source)
    project.mkdir()
    module = options.source_dir / "cmake" / "MahoqcDataMirror.cmake"
    (project / "CMakeLists.txt").write_text(
        "cmake_minimum_required(VERSION 3.25)\n"
        "project(MahoqcMirrorTest NONE)\n"
        f"include([[{module}]])\n"
        f"mahoqc_mirror_directory(mirror [[{source}]] ${{CMAKE_BINARY_DIR}}/copy)\n",
        encoding="utf-8")
    build = scratch / "mirror-build"
    completed = run([options.cmake, "-S", str(project), "-B", str(build), "-G", options.generator])
    checks.check("mirror: configure", completed.returncode == 0, completed.stdout + completed.stderr)
    completed = run([options.cmake, "--build", str(build)])
    checks.check("mirror: first build", completed.returncode == 0, completed.stdout + completed.stderr)
    copy = build / "copy"
    checks.check("mirror: copy made", (copy / "README.md").is_file() and (copy / "test-set.json").is_file())
    (source / "README.md").unlink()
    (source / "added.txt").write_text("added\n", encoding="utf-8")
    completed = run([options.cmake, "--build", str(build)])
    checks.check("mirror: second build", completed.returncode == 0, completed.stdout + completed.stderr)
    checks.check("mirror: removed file gone from the copy", not (copy / "README.md").exists())
    checks.check("mirror: added file copied", (copy / "added.txt").is_file())
    checks.check("mirror: other files kept", (copy / "test-set.json").is_file())


def main(arguments: list[str]) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cmake", required=True)
    parser.add_argument("--build-dir", required=True, type=Path)
    parser.add_argument("--source-dir", required=True, type=Path)
    parser.add_argument("--bindir", required=True)
    parser.add_argument("--datadir", required=True)
    parser.add_argument("--generator", required=True)
    options = parser.parse_args(arguments)
    options.build_dir = options.build_dir.resolve()
    options.source_dir = options.source_dir.resolve()
    checks = Checks()
    with tempfile.TemporaryDirectory(prefix="mahoqc-install-test-") as directory:
        test_installation(checks, options, Path(directory))
        test_mirror(checks, options, Path(directory))
    print(f"{checks.count} checks, {checks.failures} failures")
    return 0 if checks.count and not checks.failures else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
