#!/usr/bin/env python3
"""Tests of the CTest registration of the regression suite (cmake/MahoqcRegression.cmake).

Usage: test_regression_cmake.py <cmake> <ctest>

Each scenario configures a throwaway project that includes
cmake/MahoqcRegression.cmake with a regression tree built from
tests/fixtures/regression-tools/, then inspects the registered tests with
`ctest --show-only=json-v1` and runs the label sets a milestone run uses.
The rules checked are those of docs/design/regression-harness.md, "Tools":

- one test per (case, scalar type) the build enables, labelled "regression",
  its milestone, and its speed, with a TIMEOUT of 300 s (fast) or 1800 s (slow);
- a case whose program target is not built is registered and fails;
- a listed case that cannot be loaded is registered as one failing test, and
  the other cases stay registered;
- when the listing fails as a whole, one placeholder test is registered that
  always fails, labelled "regression" and with every milestone label;
- the test regression-files of the main project carries the label
  "regression" (checked in CMakeLists.txt).
"""

from __future__ import annotations

import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
TOOLS = ROOT / "tools"
FIXTURES = ROOT / "tests" / "fixtures" / "regression-tools"
CASE = "fake-h2-basic"
OTHER = "fake-h2-second"
FAILURES: list[str] = []


def check(name: str, condition: bool, detail: str = "") -> None:
    if not condition:
        FAILURES.append(f"{name}{': ' + detail if detail else ''}")


def run(command: list[str], cwd: Path | None = None) -> subprocess.CompletedProcess:
    return subprocess.run([str(part) for part in command], cwd=cwd, capture_output=True, text=True, check=False)


def make_tree(base: Path) -> Path:
    """The fixture tree with a second case and self references for every listed type."""
    tree = base / "regression"
    shutil.copytree(FIXTURES / "tree", tree)
    shutil.copytree(tree / "cases" / CASE, tree / "cases" / OTHER)
    milestone = tree / "milestones" / "M0.json"
    milestone.write_text('{ "schema": { "name": "mahoqc-milestone", "version": 1 }, "milestone": "M0", '
                         f'"cases": ["{CASE}", "{OTHER}"] }}\n')
    bin_directory = base / "bin"
    bin_directory.mkdir()
    wrapper = bin_directory / "mahoqc-fake"
    wrapper.write_text(f'#!/bin/sh\nexec "{sys.executable}" "{FIXTURES / "fake-program.py"}" "$@"\n')
    wrapper.chmod(0o755)
    for case in (CASE, OTHER):
        for tag in ("binary64", "binary32", "binary128", "mpfr-256"):
            result = run([sys.executable, TOOLS / "update-reference.py", "--regression-dir", tree, "--case", case,
                          "--scalar-type", tag, "--bin-dir", bin_directory, "--work-dir", base / "work"])
            if result.returncode != 0:
                raise RuntimeError(f"update-reference failed: {result.stdout}{result.stderr}")
    return tree


def configure(cmake: str, base: Path, tree: Path, *options: str) -> tuple[Path, subprocess.CompletedProcess]:
    project = base / "project"
    project.mkdir(exist_ok=True)
    (project / "CMakeLists.txt").write_text(
        "cmake_minimum_required(VERSION 3.25)\n"
        "project(RegressionRegistrationTest LANGUAGES NONE)\n"
        "find_package(Python3 COMPONENTS Interpreter REQUIRED)\n"
        "enable_testing()\n"
        f'include("{ROOT / "cmake" / "MahoqcRegression.cmake"}")\n'
        f'mahoqc_add_regression_tests(REGRESSION_DIR "{tree}")\n')
    build = base / "build"
    shutil.rmtree(build, ignore_errors=True)
    result = run([cmake, "-S", project, "-B", build, f"-DPython3_EXECUTABLE={sys.executable}", *options])
    return build, result


def registered(ctest: str, build: Path) -> dict[str, dict]:
    """Every registered test with its labels (sorted, as ctest reports them) and timeout."""
    result = run([ctest, "--show-only=json-v1"], cwd=build)
    tests = {}
    for test in json.loads(result.stdout).get("tests", []):
        properties = {item["name"]: item["value"] for item in test.get("properties", [])}
        tests[test["name"]] = {"labels": sorted(properties.get("LABELS", [])), "timeout": properties.get("TIMEOUT"),
                               "command": test.get("command", [])}
    return tests


def scenario_valid(cmake: str, ctest: str, base: Path) -> None:
    tree = make_tree(base)
    build, result = configure(cmake, base, tree, "-DMAHOQC_ENABLE_MPFR=ON")
    check("valid tree configures", result.returncode == 0, result.stdout + result.stderr)
    tests = registered(ctest, build)
    expected = {f"regression:{case}:{tag}" for case in (CASE, OTHER) for tag in ("binary64", "binary32", "mpfr-256")}
    check("one test per case and enabled type", set(tests) == expected, str(sorted(tests)))
    for name, test in tests.items():
        check(f"{name} labels", test["labels"] == ["M0", "fast", "regression"], str(test["labels"]))
        check(f"{name} timeout", test["timeout"] == 300, str(test["timeout"]))
    result = run([ctest, "-L", "M0"], cwd=build)
    check("a milestone without its program fails", result.returncode != 0, result.stdout)

    comparison = tree / "cases" / OTHER / "comparison.json"
    comparison.write_text(comparison.read_text().replace('"speed": "fast"', '"speed": "slow"'))
    build, result = configure(cmake, base, tree)
    tests = registered(ctest, build)
    slow = tests.get(f"regression:{OTHER}:binary64", {})
    check("a slow case has the timeout 1800 and the label slow",
          slow.get("timeout") == 1800 and slow.get("labels") == ["M0", "regression", "slow"], str(slow))
    check("binary128 and mpfr are not registered when not enabled",
          not any(name.endswith((":binary128", ":mpfr-256")) for name in tests), str(sorted(tests)))


def scenario_invalid_case(cmake: str, ctest: str, base: Path) -> None:
    tree = make_tree(base)
    comparison = tree / "cases" / CASE / "comparison.json"
    comparison.write_text(comparison.read_text().replace('"speed": "fast"', '"speed": "quick"'))
    build, result = configure(cmake, base, tree)
    check("a tree with an invalid case configures", result.returncode == 0, result.stdout + result.stderr)
    tests = registered(ctest, build)
    invalid = tests.get(f"regression:{CASE}:invalid")
    check("the invalid case is registered as one test",
          invalid is not None and invalid["labels"] == ["M0", "regression"] and invalid["timeout"] == 300,
          str(sorted(tests)))
    check("the other case stays registered",
          {f"regression:{OTHER}:binary64", f"regression:{OTHER}:binary32"} <= set(tests), str(sorted(tests)))
    result = run([ctest, "-R", f"regression:{CASE}:invalid", "--output-on-failure"], cwd=build)
    check("the invalid case fails with its problem", result.returncode != 0 and "speed" in result.stdout,
          result.stdout)
    result = run([ctest, "-L", "regression"], cwd=build)
    check("ctest -L regression fails", result.returncode != 0, result.stdout)


def scenario_invalid_listing(cmake: str, ctest: str, base: Path) -> None:
    tree = make_tree(base)
    (tree / "milestones" / "M1.json").write_text(
        '{ "schema": { "name": "mahoqc-milestone", "version": 1 }, "milestone": "M1", "cases": ["Bad Name"] }\n')
    build, result = configure(cmake, base, tree)
    check("a tree with an invalid milestone list configures", result.returncode == 0, result.stdout + result.stderr)
    check("the configuration warns", "regression:configuration-error" in result.stderr, result.stderr)
    tests = registered(ctest, build)
    placeholder = tests.get("regression:configuration-error")
    check("only the placeholder is registered", list(tests) == ["regression:configuration-error"], str(tests))
    check("the placeholder carries every milestone label",
          placeholder is not None and placeholder["labels"] == ["M0", "M1", "regression"], str(placeholder))
    for label in ("regression", "M0", "M1"):
        result = run([ctest, "-L", label, "--output-on-failure"], cwd=build)
        check(f"ctest -L {label} fails with the message",
              result.returncode != 0 and "not a case name" in result.stdout, result.stdout)


def main(arguments: list[str]) -> int:
    if len(arguments) != 2:
        print("usage: test_regression_cmake.py <cmake> <ctest>", file=sys.stderr)
        return 2
    cmake, ctest = arguments
    scratch = Path(tempfile.mkdtemp(prefix="mahoqc-regression-cmake-test-"))
    try:
        for scenario in (scenario_valid, scenario_invalid_case, scenario_invalid_listing):
            base = scratch / scenario.__name__
            base.mkdir()
            try:
                scenario(cmake, ctest, base)
            except Exception as error:  # report and continue with the next scenario
                FAILURES.append(f"{scenario.__name__} raised {type(error).__name__}: {error}")
        text = (ROOT / "CMakeLists.txt").read_text()
        check("regression-files carries the label regression",
              "set_tests_properties(regression-files PROPERTIES LABELS regression)" in text)
    finally:
        shutil.rmtree(scratch, ignore_errors=True)
    if FAILURES:
        print("Regression CMake tests failed:")
        for failure in FAILURES:
            print(f"  {failure}")
        return 1
    print("Regression CMake tests passed")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
