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
- a scalar type with an expected error (expected_errors) is registered as
  the other types are, with the additional label "expected-error";
- the milestone label is the short name of the milestone directory (M0 for
  M000000, M12 for M000012, G4 for G000004);
- a case that cannot be loaded is registered as one failing test, and the
  other cases stay registered;
- when the listing fails as a whole (a layout problem of the regression
  directory), one placeholder test is registered that always fails, labelled
  "regression" and with the label of every milestone directory;
- the test regression-files of the main project carries the label
  "regression" (checked in CMakeLists.txt).

The registration of the samples (cmake/MahoqcSamples.cmake) is checked the
same way: one test sample:<sample> per samples/M<6 digits>/<sample>/input.json, G in place of M included,
running io_check_input on it, labelled "samples" and the short milestone name,
with SKIP_RETURN_CODE 77, and registered only when the build enables the scalar
type of its input; a sample name in two milestone directories is registered
once and does not break the configuration.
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
MILESTONE = "M000000"
FAILURES: list[str] = []


def check(name: str, condition: bool, detail: str = "") -> None:
    if not condition:
        FAILURES.append(f"{name}{': ' + detail if detail else ''}")


def run(command: list[str], cwd: Path | None = None) -> subprocess.CompletedProcess:
    return subprocess.run([str(part) for part in command], cwd=cwd, capture_output=True, text=True, check=False)


def make_tree(base: Path) -> Path:
    """The fixture tree with a second case of M0 and self references for every listed type."""
    tree = base / "regressions"
    shutil.copytree(FIXTURES / "tree", tree)
    shutil.copytree(tree / MILESTONE / CASE, tree / MILESTONE / OTHER)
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

    comparison = tree / MILESTONE / OTHER / "comparison.json"
    comparison.write_text(comparison.read_text().replace('"speed": "fast"', '"speed": "slow"'))
    build, result = configure(cmake, base, tree)
    tests = registered(ctest, build)
    slow = tests.get(f"regression:{OTHER}:binary64", {})
    check("a slow case has the timeout 1800 and the label slow",
          slow.get("timeout") == 1800 and slow.get("labels") == ["M0", "regression", "slow"], str(slow))
    check("binary128 and mpfr are not registered when not enabled",
          not any(name.endswith((":binary128", ":mpfr-256")) for name in tests), str(sorted(tests)))

    # binary32 of the other case moves to expected_errors: the same test name,
    # with the label expected-error (docs/design/regression-harness.md,
    # "Expected errors").
    document = json.loads(comparison.read_text())
    for entry in document["quantities"]:
        for bound in ("absolute", "relative"):
            entry["tolerance"].get(bound, {}).pop("binary32", None)
    document["expected_errors"] = {"binary32": {"kind": "numerical_failure", "location": None,
                                                "message_contains": ["requested by the test"],
                                                "justification": "test"}}
    saved = comparison.read_text()
    comparison.write_text(json.dumps(document))
    build, result = configure(cmake, base, tree)
    tests = registered(ctest, build)
    refused = tests.get(f"regression:{OTHER}:binary32", {})
    check("an expected error is registered with the label expected-error",
          refused.get("labels") == ["M0", "expected-error", "regression", "slow"]
          and refused.get("timeout") == 1800, str(refused))
    check("the success types of that case keep their labels",
          tests.get(f"regression:{OTHER}:binary64", {}).get("labels") == ["M0", "regression", "slow"], str(tests))
    comparison.write_text(saved)

    # A case of milestone M12 is labelled M12, not M000012.
    shutil.move(tree / MILESTONE / OTHER, tree / "M000012" / OTHER)
    build, result = configure(cmake, base, tree)
    tests = registered(ctest, build)
    moved = tests.get(f"regression:{OTHER}:binary64", {})
    check("a case of M000012 is labelled M12", moved.get("labels") == ["M12", "regression", "slow"], str(moved))
    first = tests.get(f"regression:{CASE}:binary64", {})
    check("a case of M000000 is labelled M0", first.get("labels") == ["M0", "fast", "regression"], str(first))

    # The gausslet line has G in place of M.
    shutil.move(tree / "M000012" / OTHER, tree / "G000004" / OTHER)
    build, result = configure(cmake, base, tree)
    lattice = registered(ctest, build).get(f"regression:{OTHER}:binary64", {})
    check("a case of G000004 is labelled G4", lattice.get("labels") == ["G4", "regression", "slow"], str(lattice))


def scenario_invalid_case(cmake: str, ctest: str, base: Path) -> None:
    tree = make_tree(base)
    comparison = tree / MILESTONE / CASE / "comparison.json"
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
    (tree / "M000001" / "Bad-Name").mkdir(parents=True)
    (tree / "G000004").mkdir()
    build, result = configure(cmake, base, tree)
    check("a tree with a misnamed case directory configures", result.returncode == 0, result.stdout + result.stderr)
    check("the configuration warns", "regression:configuration-error" in result.stderr, result.stderr)
    tests = registered(ctest, build)
    placeholder = tests.get("regression:configuration-error")
    check("only the placeholder is registered", list(tests) == ["regression:configuration-error"], str(tests))
    check("the placeholder carries every milestone label",
          placeholder is not None and placeholder["labels"] == ["G4", "M0", "M1", "regression"], str(placeholder))
    for label in ("regression", "M0", "M1"):
        result = run([ctest, "-L", label, "--output-on-failure"], cwd=build)
        check(f"ctest -L {label} fails with the message",
              result.returncode != 0 and "not a case name" in result.stdout, result.stdout)


def scenario_samples(cmake: str, ctest: str, base: Path) -> None:
    samples = base / "samples"
    shutil.copytree(FIXTURES / "samples", samples)
    shutil.copytree(samples / MILESTONE / "h2-geometry-file", samples / "M000012" / "h2-later")
    shutil.copytree(samples / MILESTONE / "h2-geometry-file", samples / "M000013" / "h2-later")
    shutil.copytree(samples / MILESTONE / "h2-geometry-file", samples / "G000004" / "h2-lattice")
    shutil.copytree(samples / MILESTONE / "h2-geometry-file", samples / "M12" / "h2-misplaced")
    shutil.copytree(samples / MILESTONE / "h2-geometry-file", samples / MILESTONE / "h2-mpfr")
    mpfr_input = samples / MILESTONE / "h2-mpfr" / "input.json"
    mpfr_input.write_text(mpfr_input.read_text().replace('"binary64"', '"mpfr"'))
    shutil.copytree(samples / MILESTONE / "h2-geometry-file", samples / MILESTONE / "h2-broken")
    (samples / MILESTONE / "h2-broken" / "input.json").write_text("{ not json")
    # No sample is registered through a symbolic link: a linked milestone
    # directory, sample directory, input.json, or geometry file
    # (docs/design/regression-harness.md, "Samples"). An entry whose name
    # begins with "." is ignored.
    (samples / "M000020").symlink_to(samples / "M000012", target_is_directory=True)
    (samples / MILESTONE / "h2-linked").symlink_to(samples / MILESTONE / "h2-geometry-file",
                                                   target_is_directory=True)
    shutil.copytree(samples / MILESTONE / "h2-geometry-file", samples / MILESTONE / "h2-linked-input")
    (samples / MILESTONE / "h2-linked-input" / "input.json").unlink()
    (samples / MILESTONE / "h2-linked-input" / "input.json").symlink_to(
        samples / MILESTONE / "h2-geometry-file" / "input.json")
    shutil.copytree(samples / MILESTONE / "h2-geometry-file", samples / MILESTONE / "h2-linked-geometry")
    (samples / MILESTONE / "h2-linked-geometry" / "h2.xyz").unlink()
    (samples / MILESTONE / "h2-linked-geometry" / "h2.xyz").symlink_to(
        samples / MILESTONE / "h2-geometry-file" / "h2.xyz")
    (samples / ".DS_Store").write_text("x")
    (samples / MILESTONE / ".DS_Store").write_text("x")
    project = base / "project"
    project.mkdir()
    # A stand-in target: registration only needs the target to exist.
    (project / "CMakeLists.txt").write_text(
        "cmake_minimum_required(VERSION 3.25)\n"
        "project(SampleRegistrationTest LANGUAGES NONE)\n"
        "enable_testing()\n"
        "add_custom_target(io_check_input)\n"
        f'include("{ROOT / "cmake" / "MahoqcSamples.cmake"}")\n'
        f'mahoqc_add_sample_tests(SAMPLES_DIR "{samples}" GAUSSLET_CAPABLE h2-lattice '
        'MP2_OPTIMIZE_CAPABLE h2-later)\n')
    build = base / "build"
    result = run([cmake, "-S", project, "-B", build])
    check("the samples configure", result.returncode == 0, result.stdout + result.stderr)
    tests = registered(ctest, build)
    check("one test per sample, a duplicate once, a misplaced one, an unbuilt type, and links not at all",
          set(tests) == {"sample:h2-geometry-file", "sample:h2-later", "sample:h2-lattice", "sample:h2-broken"},
          str(sorted(tests)))
    first = tests.get("sample:h2-geometry-file", {})
    later = tests.get("sample:h2-later", {})
    check("a sample of M000000 is labelled M0", first.get("labels") == ["M0", "samples"], str(first))
    check("a sample of M000012 is labelled M12", later.get("labels") == ["M12", "samples"], str(later))
    lattice = tests.get("sample:h2-lattice", {})
    check("a sample of G000004 is labelled G4", lattice.get("labels") == ["G4", "samples"], str(lattice))
    # The stand-in is no executable, so ctest shows no command; the test file
    # states it.
    testfile = (build / "CTestTestfile.cmake").read_text()
    sample_input = samples / MILESTONE / "h2-geometry-file" / "input.json"
    # CMake quotes the test name as [=[...]=] in newer releases and as "..." in
    # older ones; accept either.
    expected = [f'add_test({name} "io_check_input" "{sample_input}")'
                for name in ('[=[sample:h2-geometry-file]=]', '"sample:h2-geometry-file"')]
    check("a sample of mahoqc-gausslet-scf is read with its sections",
          '"io_check_input" "--gausslet" "' + str(samples / "G000004/h2-lattice/input.json") in testfile, testfile)
    check("the sample test runs io_check_input on its input",
          any(line in testfile for line in expected), testfile)
    check("a listed sample is read with the option of its program",
          f'"io_check_input" "--mp2-optimize" "{samples / "M000012" / "h2-later" / "input.json"}")' in testfile, testfile)
    result = run([ctest, "--show-only=json-v1"], cwd=build)
    properties = {item["name"]: item["value"] for test in json.loads(result.stdout).get("tests", [])
                  if test["name"] == "sample:h2-geometry-file" for item in test.get("properties", [])}
    check("a sample of an unbuilt scalar type is skipped", properties.get("SKIP_RETURN_CODE") == 77, str(properties))
    result = run([cmake, "-S", project, "-B", build, "-DMAHOQC_ENABLE_MPFR=ON"])
    check("the samples configure with mpfr", result.returncode == 0, result.stdout + result.stderr)
    check("an mpfr sample is registered when mpfr is enabled", "sample:h2-mpfr" in registered(ctest, build),
          str(sorted(registered(ctest, build))))


def main(arguments: list[str]) -> int:
    if len(arguments) != 2:
        print("usage: test_regression_cmake.py <cmake> <ctest>", file=sys.stderr)
        return 2
    cmake, ctest = arguments
    scratch = Path(tempfile.mkdtemp(prefix="mahoqc-regression-cmake-test-"))
    try:
        for scenario in (scenario_valid, scenario_invalid_case, scenario_invalid_listing, scenario_samples):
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
