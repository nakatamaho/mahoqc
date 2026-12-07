#!/usr/bin/env python3
"""Tests of tools/check-scalar-rules.py."""

import importlib.util
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SPEC = importlib.util.spec_from_file_location("check_scalar_rules", ROOT / "tools" / "check-scalar-rules.py")
checker = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(checker)

FAILURES = []


def rules(source: str) -> list[str]:
    return [message.split(":")[0] for _, message in checker.check_text(source)]


def rules_with_aliases(source: str) -> list[str]:
    return [message.split(":")[0] for _, message in checker.check_text(source, aliases_allowed=True)]


def expect(name: str, source: str, expected: list[str]) -> None:
    found = rules(source)
    if found != expected:
        FAILURES.append(f"{name}: expected {expected}, found {found}")


# Accepted code.
expect("templated code", "template <RealScalar Real> Real f(const Real& x) { Real y = x * Real(2); return y; }", [])
expect("integer literals", "Index n = 10; Real x = Real(1) / Real(2); int k = n + 1;", [])
expect("comment", "// double x = 0.5; std::sqrt(x)\nReal y;", [])
expect("block comment", "/* float z = 1e-10; */ Real y;", [])
expect("string", 'Real x = parse_decimal<Real>("1.5e-3");', [])
expect("character", "char c = 'e'; int n = 1'000;", [])
expect("math namespace", "Real y = math::sqrt(x); Real z = mahoqc::math::exp(x);", [])
expect("auto without arithmetic", "auto it = values.begin(); const auto& item = table[index];", [])
expect("auto with arrow", "auto name = object->name();", [])
expect("member named like a type", "int floating = 1; Real doubled = x;", [])
expect("hexadecimal integer", "unsigned mask = 0x1e5;", [])
expect("version-like token", "int a = v1.size();", [])

# Rejected code.
expect("double", "double x;", ["rule 1"])
expect("float", "static float f(float x);", ["rule 1", "rule 1"])
expect("long double", "long double x;", ["rule 1"])
expect("literal with point", "Real x = 0.5;", ["rule 2"])
expect("literal with exponent", "Real x = 1e-10;", ["rule 2"])
expect("literal with trailing point", "Real x = 2.;", ["rule 2"])
expect("literal with leading point", "Real x = .5;", ["rule 2"])
expect("literal with suffix", "Real x = 1.5f;", ["rule 2"])
expect("std function", "Real y = std::sqrt(x);", ["rule 4"])
expect("std function spaced", "Real y = std :: exp (x);", ["rule 4"])
expect("macro", "Real y = M_PI;", ["rule 4"])
expect("auto arithmetic", "auto t = a * b + c;", ["rule 8"])
expect("const auto arithmetic", "const auto t = a - b;", ["rule 8"])
expect("several", "double x = 0.5;\nauto y = x * x;\n", ["rule 1", "rule 2", "rule 8"])

# Line numbers.
if checker.check_text("Real a;\n\ndouble b;\n")[0][0] != 3:
    FAILURES.append("line number of a finding")
if checker.check_text('const char* s = "a\\"b";\ndouble c;\n')[0][0] != 2:
    FAILURES.append("line number after an escaped quote")

# Rule 1: other spellings and the MahoQC aliases.
expect("float128", "_Float128 x; __float128 y; std::float64_t z;", ["rule 1", "rule 1", "rule 1"])
expect("float_t", "float_t x; double_t y;", ["rule 1", "rule 1"])
expect("alias as a type", "Binary64 x = y;", ["rule 1"])
expect("alias in a declaration", "using Wide = mahoqc::MultiPrecision;", ["rule 1"])
expect("alias as template argument", "f<Binary32>(); g<Real, mahoqc::Binary64>(); h<mahoqc::MultiPrecision, Real>();", [])
expect("alias in instantiation", "template struct UnitConversion<Binary128>;", [])
if rules_with_aliases("Binary64 x = y;") != []:
    FAILURES.append("aliases are permitted in the listed files")

# Rule 2: hexadecimal floats and other suffixes.
expect("hex float", "Real x = 0x1p-3;", ["rule 2"])
expect("hex float with point", "Real x = 0x1.8p1;", ["rule 2"])
expect("q suffix", "Real x = 1.5q;", ["rule 2"])
expect("f128 suffix", "Real x = 1.5f128;", ["rule 2"])
expect("digit separator", "Real x = 1'000.5;", ["rule 2"])
expect("literal after prefixed character", "wchar_t q = L'\"'; Real x = 0.5;", ["rule 2"])
expect("literal after continued comment", "// comment \\\nstill comment 0.5\nReal x = 0.5;", ["rule 2"])

# Rule 4: every way of reaching <cmath>.
expect("unqualified call", "Real y = sqrt(x);", ["rule 4"])
expect("global call", "Real y = ::sqrt(x);", ["rule 4"])
expect("using declaration", "using std::sqrt;", ["rule 4"])
expect("using directive", "using namespace std;", ["rule 4"])
expect("function pointer", "f(&std::exp);", ["rule 4"])
expect("suffixed function", "Real y = std::sqrtf(x);", ["rule 4"])
expect("other functions", "Real y = std::fmod(a, b); Real z = std::copysign(a, b);", ["rule 4", "rule 4"])
expect("std numbers", "Real y = std::numbers::pi;", ["rule 4"])
expect("numeric_limits of Real", "Real y = std::numeric_limits<Real>::epsilon();", ["rule 4"])
expect("numeric_limits of an integer", "Index n = std::numeric_limits<Index>::max() + std::numeric_limits<std::int64_t>::min();", [])
expect("call after return", "return exp(x);", ["rule 4"])
expect("call after an operator", "Real y = a * exp(x); bool b = a > log(x); Real z = (sin(x));", ["rule 4", "rule 4", "rule 4"])
expect("definition of a math function", "template <RealType Real> Real atan2(const Real& y, const Real& x) { return detail::atan2(y, x); }", [])
expect("member call", "Real y = object.exp(x) + pointer->log(x);", [])
expect("std filesystem", "bool present = std::filesystem::exists(path);", [])

# Rule 8: every way of deducing the type of an arithmetic result.
expect("deduced return type", "template <RealScalar Real> auto square(const Real& x) { return x * x; }", ["rule 8"])
expect("trailing return type", "template <RealScalar Real> auto square(const Real& x) -> Real { return x * x; }", [])
expect("brace initialization", "auto t{a * b};", ["rule 8"])
expect("parenthesis initialization", "auto t(a * b);", ["rule 8"])
expect("decltype auto", "decltype(auto) t = a * b;", ["rule 8"])
expect("lambda without type", "std::transform(a, b, c, [](const Real& x) { return x * x; });", ["rule 8"])
expect("lambda with type", "std::transform(a, b, c, [](const Real& x) -> Real { return x * x; });", [])
expect("lambda without arithmetic", "run([] { test(); return; });", [])
expect("generic lambda", "for_each([]<typename Real>(std::type_identity<Real>) { test<Real>(); });", [])
expect("named lambda with type", "const auto f = [k](const Real& x) -> Real { return x * k; };", [])
expect("named lambda without type", "const auto f = [k](const Real& x) { return x * k; };", ["rule 8"])
expect("subscript is not a lambda", "values[i] = Real(2); if (flags[j]) { n = n + 1; }", [])
expect("attribute is not a lambda", "[[nodiscard]] Real f(const Real& x) { return x * x; }", [])

# Exemptions are fixed in the tool; a file cannot exempt itself.
expect("no self-exemption", "// mahoqc-scalar-rules: exempt (implements the types)\ndouble x;", ["rule 1"])
for name in checker.EXEMPT | checker.ALIASES_ALLOWED:
    if not (ROOT / name).is_file():
        FAILURES.append(f"listed file does not exist: {name}")
if len(checker.EXEMPT) > 3:
    FAILURES.append("the list of exempt files grew; review it")

if FAILURES:
    for failure in FAILURES:
        print(failure, file=sys.stderr)
    sys.exit(1)
print("scalar-rules checker tests passed")
