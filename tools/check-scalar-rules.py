#!/usr/bin/env python3
"""Check the mechanical rules for templated code.

The rules are those of docs/design/scalar-types.md, "Rules for templated code":

  1. no fixed floating-point type, by its own name or by a MahoQC alias outside
     a template argument list;
  2. no floating-point literal;
  4. mathematical functions through `mahoqc::math`: no function of <cmath>,
     qualified or not, no `std::numbers`, no `M_PI`, and no `std::numeric_limits`
     of a type that is not an integer type;
  8. no `auto` for the result of an arithmetic expression: no `auto` variable
     initialized with an arithmetic expression, no deduced return type, and no
     lambda that returns an arithmetic expression without stating its type.

Every C++ file under `modules/` and `apps/` is checked. The files that
implement the scalar types are listed below with the rules they are exempt
from; a file cannot exempt itself. Comments and string literals are not
checked. The checks are textual and err on the side of reporting.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

SOURCE_SUFFIXES = {".hpp", ".cpp", ".h", ".cc", ".cxx", ".hh", ".hxx", ".tpp", ".ipp", ".inl"}

# Files exempt from every rule: they name the real types and wrap the
# functions of the C library and of MPFR for them.
EXEMPT = {
    "modules/core/include/mahoqc/core/real_types.hpp",
    "modules/core/include/mahoqc/core/scalar_traits.hpp",
    "modules/core/include/mahoqc/core/detail/real_math.hpp",
}

# Files that may name the type aliases outside a template argument list,
# because they implement an operation separately for each type. Every other
# rule applies to them.
ALIASES_ALLOWED = {
    "modules/core/include/mahoqc/core/decimal.hpp",
    "modules/core/src/decimal.cpp",
    "modules/core/src/math.cpp",
    "modules/core/tests/test_numerical_context.cpp",
    "modules/io/src/sidecar_instances.cpp",
    "modules/linalg/include/mahoqc/linalg/operations.hpp",
    "modules/linalg/src/backend.hpp",
    "modules/linalg/src/backend_blas.cpp",
    "modules/linalg/src/backend_mplapack_binary128.cpp",
    "modules/linalg/src/backend_mplapack_mpfr.cpp",
    "modules/linalg/src/operations_instances.cpp",
    "modules/system/include/mahoqc/system/detail/molecule_instances.hpp",
    "modules/system/src/molecule_instances.cpp",
    "modules/basis/include/mahoqc/basis/detail/basis_instances.hpp",
    "modules/basis/src/basis_instances.cpp",
    "modules/integrals/include/mahoqc/integrals/detail/boys_instances.hpp",
    "modules/integrals/src/boys_instances.cpp",
    "modules/integrals/include/mahoqc/integrals/detail/integrals_instances.hpp",
    "modules/integrals/src/integrals_instances.cpp",
}

FIXED_TYPE = re.compile(
    r"\b(long\s+double|double|float|_Float\d+x?|__float\d+|__ibm128|float_t|double_t|float\d+_t|bfloat16_t)\b"
)
TYPE_ALIAS = re.compile(
    r"\b(Binary32|Binary64|Binary128|MultiPrecision|ComplexBinary32|ComplexBinary64|ComplexBinary128|"
    r"ComplexMultiPrecision)\b"
)
FLOATING_SUFFIX = r"(?:[fFlLqQ]|[fF]\d+|bf16|BF16)?"
FLOATING_LITERAL = re.compile(
    r"(?<![\w.])(?:"
    r"0[xX][0-9a-fA-F']*\.?[0-9a-fA-F']*[pP][+-]?\d+"
    r"|\d[\d']*\.[\d']*(?:[eE][+-]?\d+)?"
    r"|\.\d[\d']*(?:[eE][+-]?\d+)?"
    r"|\d[\d']*[eE][+-]?\d+"
    r")" + FLOATING_SUFFIX + r"(?![\w.])"
)
MATH_FUNCTIONS = (
    "abs|fabs|sqrt|cbrt|fma|floor|ceil|round|lround|llround|trunc|rint|nearbyint|exp|exp2|expm1|log|log2|"
    "log10|log1p|logb|ilogb|pow|sin|cos|tan|asin|acos|atan|atan2|sinh|cosh|tanh|asinh|acosh|atanh|erf|erfc|"
    "tgamma|lgamma|hypot|fmin|fmax|fdim|fmod|remainder|remquo|modf|copysign|signbit|scalbn|scalbln|ldexp|"
    "frexp|nextafter|nexttoward|lerp|midpoint|isfinite|isnan|isinf|isnormal|fpclassify"
)
MATH_NAME = r"(?:" + MATH_FUNCTIONS + r")[fl]?"
STD_MATH = re.compile(r"\bstd\s*::\s*(" + MATH_NAME + r")\b(?!\s*::)")
CALLED_MATH = re.compile(r"(?<![\w~])(" + MATH_NAME + r")\s*\(")
NOT_A_TYPE = {"return", "co_return", "co_yield", "throw", "else", "case", "do", "and", "or", "not", "new"}
USING_STD = re.compile(r"\busing\s+namespace\s+std\s*;")
STD_NUMBERS = re.compile(r"\bstd\s*::\s*numbers\b")
MATH_MACRO = re.compile(r"\bM_(PI|PI_2|PI_4|E|LN2|LN10|SQRT2|SQRT1_2|1_PI|2_PI|2_SQRTPI|LOG2E|LOG10E)\w*\b")
NUMERIC_LIMITS = re.compile(r"\bstd\s*::\s*numeric_limits\s*<\s*([^<>]*)>")
INTEGER_TYPE = re.compile(
    r"(?:(?:std|mahoqc)\s*::\s*)?(?:u?int(?:_fast|_least)?\d+_t|u?intmax_t|u?intptr_t|size_t|ptrdiff_t|Index|"
    r"(?:(?:un)?signed\s+)?(?:char|short|int|long|long\s+long)(?:\s+int)?|(?:un)?signed|bool)$"
)

DECLTYPE_AUTO = re.compile(r"\bdecltype\s*\(\s*auto\s*\)")
AUTO_VARIABLE = re.compile(r"\bauto\b\s*(?:const\b\s*)?(?:&&?|\*)?\s*[A-Za-z_]\w*\s*(?:=(?!=)|\{)([^;]*);")
AUTO_FUNCTION = re.compile(r"\bauto\b\s*(?:&&?|\*)?\s*(?:[A-Za-z_]\w*\s*::\s*)*(?:[A-Za-z_]\w*|operator\s*[^\s(]+)\s*\(")
LAMBDA = re.compile(
    r"(?<![\w)\]])\[[^\[\]{};]*\]\s*(?:<[^{};]*?>\s*)?(?:\([^{};]*?\)\s*)?(?:(?:mutable|constexpr|consteval|"
    r"static|noexcept(?:\s*\([^{};]*?\))?)\s*)*\{"
)
RETURN_STATEMENT = re.compile(r"\breturn\b([^;]*);")
ARITHMETIC_OPERATOR = re.compile(r"[+\-*/]")


def strip_comments_and_strings(text: str) -> str:
    """Replace comments, string literals, and character literals by spaces.

    Line breaks are kept, so positions map to the same line numbers.
    """
    result: list[str] = []
    i = 0
    n = len(text)

    def blank(segment: str) -> str:
        return "".join("\n" if character == "\n" else " " for character in segment)

    def is_digit_separator(position: int) -> bool:
        # A quote inside a numeric token, as in 1'000 or 0xFF'FF.
        start = position
        while start > 0 and (text[start - 1].isalnum() or text[start - 1] in "_'."):
            start -= 1
        return start < position and text[start].isdigit()

    while i < n:
        character = text[i]
        if text.startswith("//", i):
            end = i
            while True:
                end = text.find("\n", end)
                if end == -1:
                    end = n
                    break
                if text[end - 1] != "\\":
                    break
                end += 1
            result.append(blank(text[i:end]))
            i = end
        elif text.startswith("/*", i):
            end = text.find("*/", i + 2)
            end = n if end == -1 else end + 2
            result.append(blank(text[i:end]))
            i = end
        elif character == '"' and i > 0 and text[i - 1] == "R":
            opening = re.match(r'"([^()\\\s]{0,16})\(', text[i:])
            if opening is None:
                result.append(character)
                i += 1
                continue
            closing = ")" + opening.group(1) + '"'
            end = text.find(closing, i + opening.end())
            end = n if end == -1 else end + len(closing)
            result.append(blank(text[i:end]))
            i = end
        elif character == '"' or (character == "'" and not is_digit_separator(i)):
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


def has_arithmetic(expression: str) -> bool:
    return ARITHMETIC_OPERATOR.search(expression.replace("->", "  ")) is not None


def matching_brace(code: str, opening: int) -> int:
    """The position of the brace that closes the one at `opening`."""
    depth = 0
    for position in range(opening, len(code)):
        if code[position] == "{":
            depth += 1
        elif code[position] == "}":
            depth -= 1
            if depth == 0:
                return position
    return len(code)


def matching_parenthesis(code: str, opening: int) -> int:
    depth = 0
    for position in range(opening, len(code)):
        if code[position] == "(":
            depth += 1
        elif code[position] == ")":
            depth -= 1
            if depth == 0:
                return position
    return len(code)


def is_template_argument(code: str, start: int, end: int) -> bool:
    """Whether the alias at code[start:end] stands alone as a template argument."""
    before = code[:start].rstrip()
    qualifier = re.search(r"(?:\bmahoqc\s*)?::\s*$", before)
    if qualifier is not None:
        before = before[: qualifier.start()].rstrip()
    after = code[end:].lstrip()
    return before.endswith(("<", ",")) and after.startswith((">", ","))


def check_text(text: str, aliases_allowed: bool = False) -> list[tuple[int, str]]:
    """Return (line number, message) for every violation in `text`."""
    code = strip_comments_and_strings(text)
    findings: list[tuple[int, str]] = []

    def line_of(position: int) -> int:
        return code.count("\n", 0, position) + 1

    def report(position: int, message: str) -> None:
        findings.append((line_of(position), message))

    # Rule 1.
    for match in FIXED_TYPE.finditer(code):
        report(match.start(), f"rule 1: fixed floating-point type `{' '.join(match.group(1).split())}`")
    if not aliases_allowed:
        for match in TYPE_ALIAS.finditer(code):
            if not is_template_argument(code, match.start(), match.end()):
                report(match.start(), f"rule 1: type alias `{match.group(1)}` outside a template argument list")

    # Rule 2.
    for match in FLOATING_LITERAL.finditer(code):
        report(match.start(), f"rule 2: floating-point literal `{match.group(0)}`")

    # Rule 4.
    for match in STD_MATH.finditer(code):
        report(match.start(), f"rule 4: `std::{match.group(1)}`; use `mahoqc::math`")
    for match in CALLED_MATH.finditer(code):
        before = code[: match.start()].rstrip()
        if before.endswith((".", "->")):
            continue  # a member function
        if before.endswith("::"):
            scope = before[:-2].rstrip()
            if scope and (scope[-1].isalnum() or scope[-1] in "_>"):
                continue  # qualified by a namespace or class; `std::` is reported above
            report(match.start(), f"rule 4: `::{match.group(1)}`; use `mahoqc::math`")
            continue
        # A name that follows a type is being declared, not called.
        previous = re.search(r"([A-Za-z_]\w*)$", before)
        if previous is not None and previous.group(1) not in NOT_A_TYPE:
            continue
        report(match.start(), f"rule 4: unqualified `{match.group(1)}`; use `mahoqc::math`")
    for match in USING_STD.finditer(code):
        report(match.start(), "rule 4: `using namespace std`")
    for match in STD_NUMBERS.finditer(code):
        report(match.start(), "rule 4: `std::numbers`; use `mahoqc::math`")
    for match in MATH_MACRO.finditer(code):
        report(match.start(), f"rule 4: macro `{match.group(0)}`; use `mahoqc::math`")
    for match in NUMERIC_LIMITS.finditer(code):
        if INTEGER_TYPE.fullmatch(" ".join(match.group(1).split())) is None:
            report(match.start(), "rule 4: `std::numeric_limits` of a non-integer type; use `scalar_traits`")

    # Rule 8.
    for match in DECLTYPE_AUTO.finditer(code):
        report(match.start(), "rule 8: `decltype(auto)`; write the type")
    for match in AUTO_VARIABLE.finditer(code):
        initializer = match.group(1).lstrip()
        if not initializer.startswith("[") and has_arithmetic(initializer):
            report(match.start(), "rule 8: `auto` for an arithmetic expression; write the type")
    for match in AUTO_FUNCTION.finditer(code):
        closing = matching_parenthesis(code, match.end() - 1)
        rest = code[closing + 1 : closing + 200]
        declarator_end = re.search(r"[{;=]", rest)
        declarator = rest if declarator_end is None else rest[: declarator_end.start()]
        if "->" not in declarator:
            report(match.start(), "rule 8: deduced return type or `auto` initialized in parentheses; write the type")
    for match in LAMBDA.finditer(code):
        opening = match.end() - 1
        body = code[opening : matching_brace(code, opening) + 1]
        for statement in RETURN_STATEMENT.finditer(body):
            if has_arithmetic(statement.group(1)):
                report(match.start(), "rule 8: lambda returns an arithmetic expression; state `-> Type`")
                break
    return sorted(findings)


def source_files(root: Path) -> list[Path]:
    files: list[Path] = []
    for directory in ("modules", "apps"):
        base = root / directory
        if base.is_dir():
            files.extend(path for path in base.rglob("*") if path.suffix in SOURCE_SUFFIXES and path.is_file())
    return sorted(files)


def main() -> int:
    root = Path(__file__).resolve().parent.parent
    files = source_files(root)
    names = {path.relative_to(root).as_posix() for path in files}
    stale = sorted((EXEMPT | ALIASES_ALLOWED) - names)
    if stale:
        for name in stale:
            print(f"{name}: listed in the checker but not present", file=sys.stderr)
        return 1
    violations = 0
    for path in files:
        name = path.relative_to(root).as_posix()
        if name in EXEMPT:
            continue
        for line, message in check_text(path.read_text(encoding="utf-8"), name in ALIASES_ALLOWED):
            print(f"{name}:{line}: {message}", file=sys.stderr)
            violations += 1
    if violations:
        print(f"{violations} violation(s) of the scalar-type rules", file=sys.stderr)
        return 1
    print(f"Scalar-type rules hold in {len(files) - len(EXEMPT)} file(s); {len(EXEMPT)} exempt")
    return 0


if __name__ == "__main__":
    sys.exit(main())
