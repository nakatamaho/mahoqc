#!/usr/bin/env python3
"""Unit tests for tools/check-manual.py, the checker of the user manual.

Each test builds a small repository in a temporary directory: an executable
mahoqc-demo under apps/demo/, two modules (io and basis) whose readers hold
allow-lists, and a manual page. The mutation tests reproduce the defects found
in the review of the manual checker (MAN-01 to MAN-06): each must be reported.
"""

from __future__ import annotations

import importlib.util
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

CHECKER_PATH = Path(__file__).resolve().parents[1] / "tools/check-manual.py"
SPEC = importlib.util.spec_from_file_location("check_manual", CHECKER_PATH)
assert SPEC and SPEC.loader
CHECKER = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = CHECKER  # Needed by the dataclasses of the checker.
SPEC.loader.exec_module(CHECKER)

IO_CMAKE = """add_library(mahoqc_io src/input.cpp)
add_library(mahoqc::io ALIAS mahoqc_io)
target_link_libraries(mahoqc_io PUBLIC mahoqc::core PRIVATE mahoqc_warnings)
"""

BASIS_CMAKE = """add_library(mahoqc_basis src/basis_input.cpp)
add_library(mahoqc::basis ALIAS mahoqc_basis)
target_link_libraries(mahoqc_basis PUBLIC mahoqc::io)
"""

COMMON_READER = """
// A comment with require_known_keys(x, {"commented"}, "") must be ignored.
const std::string root;
void require_known_keys(const JsonValue& object, std::initializer_list<std::string_view> allowed,
                        const std::string& location);
void read_numerics(const JsonValue& document, std::initializer_list<std::string_view> threshold_names) {
    const std::string location = member_location(root, "numerics");
    require_known_keys(*numerics, {"scalar_type", "thresholds"}, location);
    require_known_keys(*thresholds, threshold_names, member_location(location, "thresholds"));
}
void read(const JsonValue& document) {
    require_known_keys(document, {"schema", "system", "numerics", "method", "basis"}, root);
}
"""

BASIS_HEADER = 'inline constexpr std::string_view basis_location = "basis";\n'

BASIS_READER = """
#include "mahoqc/basis/basis_input.hpp"
namespace {
void read_shell(const JsonValue& value, const std::string& location) {
    io::require_known_keys(value, {"atom", "exponents"}, location);
}
}
BasisInput read_basis_input(const JsonValue& section) {
    const std::string location(basis_location);
    io::require_known_keys(section, {"name", "shells"}, location);
    const std::string shells_location = io::member_location(location, "shells");
    for (std::size_t i = 0; i < 2; ++i) {
        read_shell(section, io::element_location(shells_location, i));
    }
    return {};
}
"""

SIDECAR_READER = """
template <typename S>
ArrayData<S> read_array(const JsonValue& d, const std::string& location) {
    require_known_keys(d, {"sha256", "file"}, location);
    return {};
}
extern template ArrayData<float> read_array<float>(const JsonValue&, const std::string&);
"""

DEMO_CMAKE = """add_executable(mahoqc-demo main.cpp)
target_link_libraries(mahoqc-demo PRIVATE mahoqc::basis mahoqc_warnings)
"""

MAIN = """
#include "mahoqc/io/sidecar.hpp"
#include "local.hpp"
constexpr std::string_view distance = "symmetry_distance";
constexpr std::initializer_list<std::string_view> limits{distance, "overlap_eigenvalue"};
int main() {
    require_known_keys(method,
        {"name", "max_iterations"}, "method");
    guess();
}
"""

LOCAL = """
void guess() {
    require_known_keys(g, {"kind"}, "method.guess");
    const auto array = io::read_array<float>(x, "method.guess.record");
}
"""

FEATURE = """
## A feature

### Details

Text.

### Derivation

[`X-EQ-001`](../formulation/x.md#x-eq-001), [design](../design/x.md).

### Basis

[Source](../references/bibliography.md#source), [record](../verification/x.md).
"""

GOOD_PAGE = """# `mahoqc-demo`

Verified at M1.

## Input

| Key | Type | Notes |
| --- | --- | --- |
| `schema`, `system` | object | The envelope |
| `numerics.scalar_type` | string | |
| `numerics.thresholds` | object | Names `symmetry_distance`, `overlap_eigenvalue` |
| `method.name`, `method.max_iterations` | string, integer | |
| `method.guess.kind` | string | |
| `method.guess.record` | object | A side-car description with `file` and `sha256` |
| `basis.name` | string | |
| `basis.shells` | array | Objects with `atom` and `exponents` |

## Examples

Regression case `demo-case-one`.
""" + FEATURE

ROADMAP = """# Roadmap

| Milestone | Name | Scope | Status |
| --- | --- | --- | --- |
| M0 | Foundations | Everything first | Done |
| M1 | System | Molecules | Done |
| M2 | Basis | Integrals | In progress |
"""

EXPECTED_PAIRS = {
    ("", "schema"), ("", "system"), ("", "numerics"), ("", "method"), ("", "basis"),
    ("numerics", "scalar_type"), ("numerics", "thresholds"),
    ("numerics.thresholds", "symmetry_distance"), ("numerics.thresholds", "overlap_eigenvalue"),
    ("method", "name"), ("method", "max_iterations"), ("method.guess", "kind"),
    ("method.guess.record", "sha256"), ("method.guess.record", "file"),
    ("basis", "name"), ("basis", "shells"), ("basis.shells", "atom"), ("basis.shells", "exponents"),
}


class ManualCheckerTests(unittest.TestCase):
    def setUp(self) -> None:
        self.tempdir = tempfile.TemporaryDirectory()
        self.root = Path(self.tempdir.name)
        self.write("modules/io/CMakeLists.txt", IO_CMAKE)
        self.write("modules/io/src/input.cpp", COMMON_READER)
        self.write("modules/io/include/mahoqc/io/sidecar.hpp", SIDECAR_READER)
        self.write("modules/basis/CMakeLists.txt", BASIS_CMAKE)
        self.write("modules/basis/include/mahoqc/basis/basis_input.hpp", BASIS_HEADER)
        self.write("modules/basis/src/basis_input.cpp", BASIS_READER)
        self.write("apps/demo/CMakeLists.txt", DEMO_CMAKE)
        self.write("apps/demo/main.cpp", MAIN)
        self.write("apps/demo/local.hpp", LOCAL)
        self.write("docs/manual/README.md", "Verified at M1.\n[demo](mahoqc-demo.md)\n")
        self.write("docs/manual/mahoqc-demo.md", GOOD_PAGE)
        self.write("docs/formulation/x.md", '<a id="x-eq-001"></a>\n<a id="x-eq-002"></a>\n')
        self.write("docs/provenance/equation-id-registry.tsv",
                   "id\tstatus\tdocument\tanchor\n"
                   "X-EQ-001\tactive\tdocs/formulation/x.md\tx-eq-001\n"
                   "X-EQ-002\tactive\tdocs/formulation/x.md\tx-eq-002\n"
                   "X-EQ-003\tretired\tdocs/formulation/x.md\tx-eq-003\n")
        self.write("docs/references/bibliography.md", '<a id="source"></a>\n')
        self.write("ROADMAP.md", ROADMAP)
        self.write("regressions/M000001/demo-case-one/README.md", "A case.\n")

    def tearDown(self) -> None:
        self.tempdir.cleanup()

    def write(self, relative: str, text: str) -> None:
        path = self.root / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")

    def append(self, relative: str, text: str) -> None:
        path = self.root / relative
        path.write_text(path.read_text(encoding="utf-8") + text, encoding="utf-8")

    def replace(self, relative: str, old: str, new: str) -> None:
        path = self.root / relative
        text = path.read_text(encoding="utf-8")
        self.assertIn(old, text)
        path.write_text(text.replace(old, new), encoding="utf-8")

    def problems(self) -> list[str]:
        return CHECKER.check_manual(self.root)[2]

    def assert_one_problem(self, fragment: str) -> None:
        problems = self.problems()
        self.assertEqual(len(problems), 1, problems)
        self.assertIn(fragment, problems[0])

    def demo(self):
        return CHECKER.executables(self.root)["mahoqc-demo"]

    # Keys and their parent paths.

    def test_keys_are_read_with_their_parent_paths(self) -> None:
        # Literal, constant, member_location, element_location, a local
        # variable, a parameter resolved through its call site, and the named
        # threshold list.
        self.assertEqual(CHECKER.keys_of_executable(self.demo(), self.root), EXPECTED_PAIRS)

    def test_local_constants_do_not_escape_their_scope(self) -> None:
        self.append("modules/io/src/input.cpp", '''
void unrelated() { constexpr std::string_view key = "foreign"; }
''')
        self.append("apps/demo/main.cpp", '''
void other() { constexpr std::string_view other_key = "other"; }
void inspect() {
    const std::string parent = "outer";
    { const std::string parent = "inner";
      require_known_keys(x, {"a"}, parent); }
    require_known_keys(x, {"b"}, parent);
    require_known_keys(x, {"c"}, key);
    require_known_keys(x, {"d"}, other_key);
}
''')
        scan = CHECKER.scan_executable(self.demo(), self.root)
        self.assertEqual(scan.pairs - EXPECTED_PAIRS, {("inner", "a"), ("outer", "b")})
        self.assertEqual(len(scan.problems), 2, scan.problems)
        for name in ("key", "other_key"):
            self.assertTrue(any(f"location {name} " in problem for problem in scan.problems))

    def test_literal_range_shadows_and_restores_constant(self) -> None:
        self.append("apps/demo/main.cpp", '''
void inspect() {
    const std::string_view key = "outer";
    for (const std::string_view key : {"low", "high"}) {
        require_known_keys(x, {"unit"}, member_location("limits", key));
    }
    require_known_keys(x, {"after"}, key);
    for (auto key : {"partial", dynamic()}) {
        require_known_keys(x, {"unknown"}, key);
    }
}
''')
        scan = CHECKER.scan_executable(self.demo(), self.root)
        self.assertEqual(scan.pairs - EXPECTED_PAIRS,
                         {("limits.low", "unit"), ("limits.high", "unit"), ("outer", "after")})
        self.assertEqual(len(scan.problems), 1, scan.problems)
        self.assertIn("cannot be evaluated", scan.problems[0])

    def test_optimizer_list_keys(self) -> None:
        lines = subprocess.check_output([sys.executable, str(CHECKER_PATH), "--list-keys"], text=True)
        keys = {line.split("\t")[1] for line in lines.splitlines() if line.startswith("mahoqc-optimize\t")}
        required = {f"optimization.{parent}.{child}" for child in ("unit", "value")
                    for parent in ("initial_trust_radius", "max_trust_radius", "initial_hessian_scale")}
        self.assertFalse({key for key in keys if key.startswith("optimization.model name.")})
        self.assertFalse(required - keys)

    def test_frequency_paths_in_the_shared_driver(self) -> None:
        # The nested mass object is inside an indexed array. An unrelated
        # quantity's unit/value keys must not stand in for this object's.
        root = CHECKER_PATH.parents[1]
        programs = CHECKER.executables(root)
        required = {('frequencies', 'masses'), ('frequencies.masses', 'atom'),
                    ('frequencies.masses', 'mass'), ('frequencies.masses.mass', 'value'),
                    ('frequencies.masses.mass', 'unit'),
                    ('numerics.thresholds', 'finite_difference_step')}
        keys = CHECKER.keys_of_executable(programs['mahoqc-frequencies'], root)
        self.assertTrue(required <= keys, required - keys)
        for name in ('mahoqc-scf', 'mahoqc-scf-gradient', 'mahoqc-optimize'):
            self.assertFalse(required & CHECKER.keys_of_executable(programs[name], root), name)

    def test_complete_manual_passes(self) -> None:
        self.assertEqual(self.problems(), [])

    def test_missing_page_is_reported(self) -> None:
        (self.root / "docs/manual/mahoqc-demo.md").unlink()
        self.assert_one_problem("has no manual page")

    def test_missing_key_is_reported(self) -> None:
        self.replace("docs/manual/mahoqc-demo.md", "| `method.guess.kind` | string | |\n", "")
        self.assert_one_problem("`method.guess.kind`")

    def test_key_outside_a_code_span_does_not_count(self) -> None:
        self.replace("docs/manual/mahoqc-demo.md", "`method.guess.kind`", "method.guess.kind")
        self.assert_one_problem("`method.guess.kind`")

    def test_common_name_elsewhere_does_not_document_a_key(self) -> None:
        # MAN-02: "unit" added to the method allow-list must not pass because
        # `unit` occurs in an unrelated code span, in or outside the Input
        # section.
        self.replace("apps/demo/main.cpp", '"max_iterations"}', '"max_iterations", "unit"}')
        self.replace("docs/manual/mahoqc-demo.md", "| `basis.name` | string | |",
                     "| `basis.name` | string | Not a `unit` |")
        self.append("docs/manual/mahoqc-demo.md", "\nThe `unit` of energies is `hartree`.\n")
        self.assert_one_problem("`method.unit`")

    def test_key_outside_the_input_section_does_not_count(self) -> None:
        # MAN-02: the full path, but only in the Examples section.
        self.replace("docs/manual/mahoqc-demo.md", "| `method.guess.kind` | string | |\n", "")
        self.replace("docs/manual/mahoqc-demo.md", "Regression case", "With `method.guess.kind`; regression case")
        self.assert_one_problem("`method.guess.kind`")

    def test_key_under_a_parent_heading_counts(self) -> None:
        # A section whose heading names the parent documents its keys.
        self.replace("docs/manual/mahoqc-demo.md",
                     "| `method.guess.record` | object | A side-car description with `file` and `sha256` |\n", "")
        self.append("docs/manual/mahoqc-demo.md",
                    "\n## The record `method.guess.record`\n\nMembers `file` and `sha256`.\n")
        self.assertEqual(self.problems(), [])

    def test_row_must_name_the_parent_in_its_subject(self) -> None:
        # A row that only mentions the parent among its content spans does
        # not document the key.
        self.replace("docs/manual/mahoqc-demo.md",
                     "| `method.guess.record` | object | A side-car description with `file` and `sha256` |",
                     "| `method.guess.kind` | string | Not `method.guess.record` with `file` and `sha256` |")
        problems = self.problems()
        self.assertEqual(len(problems), 2, problems)
        self.assertTrue(all("method.guess.record." in problem for problem in problems))

    def test_unevaluated_location_in_executable_sources_is_reported(self) -> None:
        self.write("apps/demo/local.hpp", LOCAL.replace('"method.guess")', "where())"))
        problems = self.problems()
        self.assertTrue(any("cannot be evaluated" in problem for problem in problems), problems)

    # Executable sources (MAN-03) and module allow-lists (MAN-04).

    def test_sources_are_read_from_add_executable(self) -> None:
        # MAN-03: a second executable in the same directory with its own
        # source file and key, and a page copied from the first.
        self.append("apps/demo/CMakeLists.txt",
                    "add_executable(mahoqc-other other.cpp)\n"
                    "target_link_libraries(mahoqc-other PRIVATE mahoqc::basis)\n")
        self.write("apps/demo/other.cpp",
                   MAIN.replace('"max_iterations"}', '"max_iterations", "finite_difference_step"}'))
        self.write("docs/manual/mahoqc-other.md", GOOD_PAGE.replace("mahoqc-demo", "mahoqc-other"))
        self.append("docs/manual/README.md", "[other](mahoqc-other.md)\n")
        self.assert_one_problem("`method.finite_difference_step` accepted by mahoqc-other")

    def test_unreached_app_file_is_not_attributed(self) -> None:
        self.write("apps/demo/unused.hpp", 'void f() { require_known_keys(x, {"stray"}, "method"); }\n')
        self.assertNotIn(("method", "stray"), CHECKER.keys_of_executable(self.demo(), self.root))

    def test_missing_source_file_is_reported(self) -> None:
        self.replace("apps/demo/CMakeLists.txt", "main.cpp)", "main.cpp extra.cpp)")
        self.assert_one_problem("the source extra.cpp of mahoqc-demo does not exist")

    def test_module_allow_list_is_attributed_through_linking(self) -> None:
        # MAN-04: a new reader in a linked module.
        self.write("modules/basis/src/options.cpp",
                   'void g(const JsonValue& m) { io::require_known_keys(m, {"level_shift"}, "method"); }\n')
        self.assert_one_problem("`method.level_shift`")

    def test_unattributed_module_allow_list_is_reported(self) -> None:
        # MAN-04: a module that no executable links.
        self.write("modules/orphan/CMakeLists.txt", "add_library(mahoqc_orphan src/o.cpp)\n")
        self.write("modules/orphan/src/o.cpp",
                   'void g(const JsonValue& m) { require_known_keys(m, {"x"}, "orphan"); }\n')
        self.assert_one_problem("modules/orphan/src/o.cpp:1: this require_known_keys call is attributed")

    # Features (MAN-01).

    def test_each_feature_needs_its_own_derivation_and_basis(self) -> None:
        self.append("docs/manual/mahoqc-demo.md", "\n## Second feature\n\n### Details\n\nText.\n")
        problems = self.problems()
        self.assertEqual(len(problems), 2, problems)
        self.assertTrue(any('"Second feature" has no "Derivation"' in problem for problem in problems))
        self.assertTrue(any('"Second feature" has no "Basis"' in problem for problem in problems))

    def test_executable_page_needs_a_feature(self) -> None:
        self.replace("docs/manual/mahoqc-demo.md", FEATURE, "")
        self.assert_one_problem("no feature section")

    def test_missing_sections_are_reported(self) -> None:
        self.replace("docs/manual/mahoqc-demo.md", "### Derivation", "### Formulas")
        self.replace("docs/manual/mahoqc-demo.md", "### Basis", "### Sources")
        problems = self.problems()
        self.assertTrue(any('"Derivation"' in problem for problem in problems))
        self.assertTrue(any('"Basis"' in problem for problem in problems))

    def test_sections_without_links_are_reported(self) -> None:
        self.replace("docs/manual/mahoqc-demo.md", "[`X-EQ-001`](../formulation/x.md#x-eq-001), ", "")
        self.replace("docs/manual/mahoqc-demo.md", "[record](../verification/x.md)", "record")
        problems = self.problems()
        self.assertTrue(any("links to no equation" in problem for problem in problems))
        self.assertTrue(any("no verification record" in problem for problem in problems))

    def test_features_of_other_pages_are_checked(self) -> None:
        self.append("docs/manual/README.md", "\n## Library feature\n\n### Details\n\nText.\n")
        problems = self.problems()
        self.assertEqual(len(problems), 2, problems)
        self.assertTrue(all("docs/manual/README.md" in problem for problem in problems))

    def test_headings_inside_fences_do_not_count(self) -> None:
        self.replace("docs/manual/mahoqc-demo.md", "### Basis", "```text\n### Basis\n```")
        self.assertTrue(any('"Basis"' in problem for problem in self.problems()))

    # Index, verification marker (MAN-05), references, case names (MAN-06).

    def test_index_must_link_the_page(self) -> None:
        self.write("docs/manual/README.md", "# Manual\n\nVerified at M1.\n")
        self.assert_one_problem("does not link to mahoqc-demo.md")

    def test_readers_of_other_documents_give_no_input_keys(self) -> None:
        reader = 'void read(const JsonValue& x) { io::require_known_keys(x, {"amplitudes"}, "line"); }\n'
        for name, problems in (("gausslet_line.hpp", 0), ("another_line.hpp", 1)):
            self.write(f"apps/common/{name}", reader)
            path = self.root / "apps/demo/main.cpp"
            text = path.read_text(encoding="utf-8")
            path.write_text(f'#include "../common/{name}"\n' + text, encoding="utf-8")
            self.assertEqual(len(self.problems()), problems, name)
            path.write_text(text, encoding="utf-8")

    def test_refused_section_gives_no_keys(self) -> None:
        # Without a row for a key of `method`, unless the program refuses that section.
        self.replace("docs/manual/mahoqc-demo.md", "| `method.guess.kind` | string | |\n", "")
        self.assertNotEqual(self.problems(), [])
        CHECKER.REFUSED_SECTIONS["mahoqc-demo"] = ("method",)
        self.addCleanup(CHECKER.REFUSED_SECTIONS.pop, "mahoqc-demo")
        self.assertEqual(self.problems(), [])

    def test_cases_of_the_gausslet_line_exist(self) -> None:
        self.write("regressions/G000004/demo-lattice-one/README.md", "A case.\n")
        self.append("docs/manual/mahoqc-demo.md", "\nThe regression case `demo-lattice-one`.\n")
        self.assertEqual(self.problems(), [])
        self.append("docs/manual/mahoqc-demo.md", "\nThe regression case `demo-lattice-two`.\n")
        self.assert_one_problem("demo-lattice-two")

    def test_missing_verified_marker_is_reported(self) -> None:
        self.replace("docs/manual/mahoqc-demo.md", "Verified at M1.\n", "")
        self.assert_one_problem("Verified at M<n>")

    def test_verified_before_the_latest_done_milestone_is_reported(self) -> None:
        self.replace("docs/manual/mahoqc-demo.md", "Verified at M1.", "Verified at M0.")
        self.assert_one_problem("verified at M0, before M1")

    def test_part_suffix_counts_as_its_milestone(self) -> None:
        self.replace("docs/manual/mahoqc-demo.md", "Verified at M1.", "Verified at M2 part A (commit x).")
        self.assertEqual(self.problems(), [])
        self.replace("ROADMAP.md", "| M2 | Basis | Integrals | In progress |", "| M2 | Basis | Integrals | Done |")
        self.replace("docs/manual/mahoqc-demo.md", "Verified at M2 part A", "Verified at M1 part B")
        problems = self.problems()
        self.assertEqual(len(problems), 2, problems)  # The page and the index.
        self.assertTrue(all("before M2" in problem for problem in problems))

    def test_broken_equation_sample_and_source_links_are_reported(self) -> None:
        self.append("docs/manual/mahoqc-demo.md",
                    "\n[`X-EQ-002`](../formulation/x.md#x-eq-001) `X-EQ-003` "
                    "[sample](../../samples/M000001/none/README.md) "
                    "[gone](../references/bibliography.md#gone)\n")
        problems = self.problems()
        self.assertEqual(len(problems), 4, problems)
        self.assertTrue(any("not to docs/formulation/x.md#x-eq-002" in p for p in problems))
        self.assertTrue(any("X-EQ-003 is not an active equation ID" in p for p in problems))
        self.assertTrue(any("the target no longer exists" in p for p in problems))
        self.assertTrue(any("no anchor gone" in p for p in problems))

    def test_missing_regression_case_is_reported(self) -> None:
        # MAN-06: a renamed case on an Examples line, and on a line that
        # mentions a regression case outside Examples.
        self.replace("docs/manual/mahoqc-demo.md", "`demo-case-one`", "`demo-case-two`")
        self.append("docs/manual/README.md", "\nThe regression case `demo-case-three` shows it.\n")
        problems = self.problems()
        self.assertEqual(len(problems), 2, problems)
        self.assertTrue(any("`demo-case-two` does not exist" in p for p in problems))
        self.assertTrue(any("`demo-case-three` does not exist" in p for p in problems))

    def test_other_code_spans_on_examples_lines_are_not_case_names(self) -> None:
        self.replace("docs/manual/mahoqc-demo.md", "Regression case `demo-case-one`.",
                     "Regression case `demo-case-one` with `mahoqc-demo` and "
                     "[`demo-sample`](../../samples/M000001/demo-sample/README.md).")
        self.write("samples/M000001/demo-sample/README.md", "A sample.\n")
        self.assertEqual(self.problems(), [])


if __name__ == "__main__":
    unittest.main()
