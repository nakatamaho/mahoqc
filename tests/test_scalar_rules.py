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

# Exemption needs a reason and must be near the top.
expect("exempt", "// mahoqc-scalar-rules: exempt (implements the types)\ndouble x = 0.5;", [])
expect("exempt without reason", "// mahoqc-scalar-rules: exempt\ndouble x;", ["rule 1"])
expect("exempt too late", "\n" * 12 + "// mahoqc-scalar-rules: exempt (late)\ndouble x;", ["rule 1"])

if FAILURES:
    for failure in FAILURES:
        print(failure, file=sys.stderr)
    sys.exit(1)
print("scalar-rules checker tests passed")
