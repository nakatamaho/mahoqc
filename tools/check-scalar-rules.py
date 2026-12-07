#!/usr/bin/env python3
"""Check the mechanical rules for templated code.

The rules are those of docs/design/scalar-types.md, "Rules for templated code":

  1. no fixed floating-point type (`double`, `float`);
  2. no floating-point literal;
  4. mathematical functions through `mahoqc::math`, not `std::`, and no `M_PI`;
  8. no `auto` for the result of an arithmetic expression.

Every C++ file under `modules/` and `apps/` is checked. A file that implements
the scalar types themselves is exempt when one of its first ten lines contains

    // mahoqc-scalar-rules: exempt (<reason>)

Comments and string literals are not checked. The check for rule 8 is textual:
it reports every `auto` declaration whose initializer contains an arithmetic
operator, and such a declaration is to be written with its type.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

EXEMPT_MARKER = re.compile(r"//\s*mahoqc-scalar-rules:\s*exempt\s*\(\s*\S[^)]*\)")

FIXED_TYPE = re.compile(r"\b(double|float)\b")
FLOATING_LITERAL = re.compile(
    r"(?<![\w.])(?:\d[\d']*\.[\d']*(?:[eE][+-]?\d+)?|\.\d[\d']*(?:[eE][+-]?\d+)?|\d[\d']*[eE][+-]?\d+)"
    r"(?:[fFlL]|f\d+|F\d+)?(?![\w.])"
)
STD_FUNCTIONS = (
    "abs|fabs|sqrt|cbrt|fma|floor|ceil|round|trunc|exp|exp2|expm1|log|log2|log10|log1p|pow|"
    "sin|cos|tan|asin|acos|atan|atan2|sinh|cosh|tanh|erf|erfc|tgamma|lgamma|hypot|fmin|fmax|"
    "isfinite|isnan|isinf|ldexp|frexp|nextafter"
)
STD_MATH = re.compile(r"\bstd\s*::\s*(" + STD_FUNCTIONS + r")\s*\(")
MATH_MACRO = re.compile(r"\bM_(PI|PI_2|PI_4|E|LN2|LN10|SQRT2|SQRT1_2|1_PI|2_PI|2_SQRTPI|LOG2E|LOG10E)\w*\b")
AUTO_DECLARATION = re.compile(r"\bauto\b[^;=(){}]*=(?!=)([^;]*);")
ARITHMETIC_OPERATOR = re.compile(r"[+\-*/]")


def strip_comments_and_strings(text: str) -> str:
    """Replace comments, string literals, and character literals by spaces.

    Line breaks are kept, so positions map to the same line numbers.
    """
    result = []
    i = 0
    n = len(text)

    def blank(segment: str) -> str:
        return "".join("\n" if character == "\n" else " " for character in segment)

    while i < n:
        character = text[i]
        if text.startswith("//", i):
            end = text.find("\n", i)
            end = n if end == -1 else end
            result.append(blank(text[i:end]))
            i = end
        elif text.startswith("/*", i):
            end = text.find("*/", i + 2)
            end = n if end == -1 else end + 2
            result.append(blank(text[i:end]))
            i = end
        elif character == "R" and text.startswith('R"', i):
            opening = re.match(r'R"([^()\\\s]{0,16})\(', text[i:])
            if opening is None:
                result.append(character)
                i += 1
                continue
            closing = ")" + opening.group(1) + '"'
            end = text.find(closing, i + opening.end())
            end = n if end == -1 else end + len(closing)
            result.append(blank(text[i:end]))
            i = end
        elif character == '"' or (character == "'" and not (i > 0 and text[i - 1].isalnum())):
            quote = character
            j = i + 1
            while j < n and text[j] != quote and text[j] != "\n":
                j += 2 if text[j] == "\\" else 1
            j = min(j + 1, n)
            result.append(blank(text[i:j]))
            i = j
        else:
            result.append(character)
            i += 1
    return "".join(result)


def is_exempt(text: str) -> bool:
    return any(EXEMPT_MARKER.search(line) for line in text.splitlines()[:10])


def check_text(text: str) -> list[tuple[int, str]]:
    """Return (line number, message) for every violation in `text`."""
    if is_exempt(text):
        return []
    code = strip_comments_and_strings(text)
    findings: list[tuple[int, str]] = []

    def line_of(position: int) -> int:
        return code.count("\n", 0, position) + 1

    for match in FIXED_TYPE.finditer(code):
        findings.append((line_of(match.start()), f"rule 1: fixed floating-point type `{match.group(1)}`"))
    for match in FLOATING_LITERAL.finditer(code):
        findings.append((line_of(match.start()), f"rule 2: floating-point literal `{match.group(0)}`"))
    for match in STD_MATH.finditer(code):
        findings.append(
            (line_of(match.start()), f"rule 4: `std::{match.group(1)}`; use `mahoqc::math::{match.group(1)}`")
        )
    for match in MATH_MACRO.finditer(code):
        findings.append((line_of(match.start()), f"rule 4: macro `{match.group(0)}`; use `mahoqc::math`"))
    for match in AUTO_DECLARATION.finditer(code):
        initializer = match.group(1).replace("->", "  ")
        if ARITHMETIC_OPERATOR.search(initializer):
            findings.append(
                (line_of(match.start()), "rule 8: `auto` for an arithmetic expression; write the type")
            )
    return sorted(findings)


def source_files(root: Path) -> list[Path]:
    files: list[Path] = []
    for directory in ("modules", "apps"):
        base = root / directory
        if base.is_dir():
            files.extend(
                path for path in base.rglob("*") if path.suffix in {".hpp", ".cpp", ".h", ".cc"} and path.is_file()
            )
    return sorted(files)


def main() -> int:
    root = Path(__file__).resolve().parent.parent
    files = source_files(root)
    violations = 0
    exempt = 0
    for path in files:
        text = path.read_text(encoding="utf-8")
        if is_exempt(text):
            exempt += 1
            continue
        for line, message in check_text(text):
            print(f"{path.relative_to(root)}:{line}: {message}", file=sys.stderr)
            violations += 1
    if violations:
        print(f"{violations} violation(s) of the scalar-type rules", file=sys.stderr)
        return 1
    print(f"Scalar-type rules hold in {len(files) - exempt} file(s); {exempt} exempt")
    return 0


if __name__ == "__main__":
    sys.exit(main())
