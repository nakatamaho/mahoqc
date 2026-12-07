#!/usr/bin/env python3
"""Reference values for the tests of the io module.

The values are written to modules/io/tests/reference_values.hpp. They come from
routes that are independent of the code under test:

  - SHA-256 digests: Python's hashlib, of messages defined by a formula below;
  - side-car file contents: exact rational arithmetic (fractions.Fraction) that
    rounds each decimal to the nearest value of the format, ties to even, and
    encodes it by the definition of the IEEE 754 interchange formats; the
    binary32 and binary64 encodings are also checked against Python's struct
    module;
  - mpfr text files: the same rounding to 256 bits, followed by exact decimal
    rounding to 79 significant digits;
  - the shortest binary64 forms of inline numbers: Python's repr of float, which
    gives the shortest decimal that reads back to the same value.

No value is taken from a standard or from another program. To regenerate the
header of the tests:

    python3 tools/reference/io-test-values.py --header > modules/io/tests/reference_values.hpp
"""

import hashlib
import struct
import sys
from decimal import Decimal
from fractions import Fraction

# Message i of the SHA-256 tests has length MESSAGE_LENGTHS[i]; its byte j is
# (131 * j + 17) mod 256. The lengths cover the padding boundaries of the
# 64-byte block: a message of 55 bytes is the longest that leaves room for the
# length in its last block.
MESSAGE_LENGTHS = [0, 1, 3, 55, 56, 57, 63, 64, 65, 119, 120, 127, 128, 129, 1000, 1000003]


def message(length: int) -> bytes:
    return bytes((131 * j + 17) % 256 for j in range(length))


# The decimals of the side-car tests, in the JSON number grammar. Every one is
# within the range of binary32.
DECIMALS = ["1", "-0", "-3.25", "0.5", "0.1", "-1e+30", "6.02214076e23", "1e-5"]

# IEEE formats: name -> (precision p, exponent field width w).
IEEE_FORMATS = {"binary32": (24, 8), "binary64": (53, 11), "binary128": (113, 15)}

MPFR_PRECISION = 256
MPFR_DIGITS = 79  # ceil(256 * log10(2)) + 1


def floor_log2(value: Fraction) -> int:
    """The integer e with 2^e <= value < 2^(e + 1), for value > 0."""
    exponent = value.numerator.bit_length() - value.denominator.bit_length()
    if Fraction(2) ** exponent > value:
        exponent -= 1
    if Fraction(2) ** (exponent + 1) <= value:
        exponent += 1
    return exponent


def round_to_binary(value: Fraction, precision: int, minimum_exponent: int | None) -> Fraction:
    """The nearest number with `precision` significant bits, ties to even.

    With `minimum_exponent` (IEEE emin), numbers below 2^emin have the fixed
    quantum 2^(emin - p + 1): the subnormal numbers.
    """
    if value == 0:
        return Fraction(0)
    sign = -1 if value < 0 else 1
    magnitude = abs(value)
    exponent = floor_log2(magnitude)
    if minimum_exponent is not None and exponent < minimum_exponent:
        exponent = minimum_exponent
    quantum = Fraction(2) ** (exponent - precision + 1)
    scaled = magnitude / quantum
    integer = scaled.numerator // scaled.denominator
    remainder = scaled - integer
    if remainder > Fraction(1, 2) or (remainder == Fraction(1, 2) and integer % 2 == 1):
        integer += 1
    return sign * integer * quantum


def ieee_parameters(name: str) -> tuple[int, int, int, int]:
    """(p, w, bias, emin) of an IEEE format."""
    precision, width = IEEE_FORMATS[name]
    bias = 2 ** (width - 1) - 1
    return precision, width, bias, 1 - bias


def ieee_specials(name: str) -> list[tuple[Fraction, bool]]:
    """The largest finite value, minus the smallest normal value, and the
    smallest subnormal value, as (value, negative)."""
    precision, _, bias, minimum_exponent = ieee_parameters(name)
    largest = (2 - Fraction(2) ** (1 - precision)) * Fraction(2) ** bias
    smallest_normal = Fraction(2) ** minimum_exponent
    smallest_subnormal = Fraction(2) ** (minimum_exponent - precision + 1)
    return [(largest, False), (-smallest_normal, True), (smallest_subnormal, False)]


def encode_ieee(value: Fraction, negative: bool, name: str) -> bytes:
    """The little-endian interchange encoding of a representable value."""
    precision, width, bias, minimum_exponent = ieee_parameters(name)
    magnitude = abs(value)
    if magnitude == 0:
        biased = 0
        fraction = 0
    else:
        exponent = floor_log2(magnitude)
        if exponent < minimum_exponent:
            biased = 0
            scaled = magnitude / Fraction(2) ** (minimum_exponent - precision + 1)
        else:
            biased = exponent + bias
            scaled = magnitude / Fraction(2) ** (exponent - precision + 1) - 2 ** (precision - 1)
        assert scaled.denominator == 1, "the value is not representable"
        fraction = scaled.numerator
    bits = (int(negative) << (width + precision - 1)) | (biased << (precision - 1)) | fraction
    return bits.to_bytes((width + precision) // 8, "little")


def decimal_value(text: str) -> tuple[Fraction, bool]:
    return Fraction(text), text.startswith("-")


def ieee_values(name: str) -> list[tuple[Fraction, bool]]:
    precision, _, _, minimum_exponent = ieee_parameters(name)
    values = []
    for text in DECIMALS:
        exact, negative = decimal_value(text)
        values.append((round_to_binary(exact, precision, minimum_exponent), negative))
    return values + ieee_specials(name)


def complex_pairs(values: list) -> list:
    """Complex element k is (values[k], values[k + 1]), cyclically."""
    return [(values[k], values[(k + 1) % len(values)]) for k in range(len(values))]


def check_with_struct(name: str, values: list[tuple[Fraction, bool]]) -> None:
    code = {"binary32": "<f", "binary64": "<d"}.get(name)
    if code is None:
        return
    for value, negative in values:
        number = float(value)
        if value == 0 and negative:
            number = -0.0
        assert struct.pack(code, number) == encode_ieee(value, negative, name), (name, value)


def binary_file(name: str, complex_elements: bool) -> bytes:
    values = ieee_values(name)
    check_with_struct(name, values)
    elements = complex_pairs(values) if complex_elements else [(v,) for v in values]
    return b"".join(encode_ieee(v, n, name) for element in elements for v, n in element)


def mpfr_decimal(value: Fraction, negative: bool) -> str:
    """The form MahoQC writes for an mpfr value of 256 bits."""
    sign = "-" if negative else ""
    if value == 0:
        return sign + "0." + "0" * (MPFR_DIGITS - 1) + "e+00"
    magnitude = abs(value)
    exponent = 0
    while Fraction(10) ** exponent > magnitude:
        exponent -= 1
    while Fraction(10) ** (exponent + 1) <= magnitude:
        exponent += 1
    for _ in range(2):
        scaled = magnitude / Fraction(10) ** (exponent - MPFR_DIGITS + 1)
        integer = scaled.numerator // scaled.denominator
        remainder = scaled - integer
        if remainder > Fraction(1, 2) or (remainder == Fraction(1, 2) and integer % 2 == 1):
            integer += 1
        if integer < 10**MPFR_DIGITS:
            break
        exponent += 1
    digits = str(integer)
    assert len(digits) == MPFR_DIGITS
    exponent_sign = "-" if exponent < 0 else "+"
    return f"{sign}{digits[0]}.{digits[1:]}e{exponent_sign}{abs(exponent):02d}"


def mpfr_file(complex_elements: bool) -> bytes:
    values = []
    for text in DECIMALS:
        exact, negative = decimal_value(text)
        values.append((round_to_binary(exact, MPFR_PRECISION, None), negative))
    elements = complex_pairs(values) if complex_elements else [(v,) for v in values]
    lines = [" ".join(mpfr_decimal(v, n) for v, n in element) for element in elements]
    return "".join(line + "\n" for line in lines).encode("ascii")


def shortest_binary64(value: Fraction, negative: bool) -> str:
    """The shortest decimal that reads back to the value, in MahoQC's form."""
    number = float(value)
    if value == 0:
        return ("-" if negative else "") + "0e+00"
    sign, digits, exponent = Decimal(repr(number)).normalize().as_tuple()
    text = "".join(str(d) for d in digits)
    scientific_exponent = exponent + len(text) - 1
    mantissa = text[0] + ("." + text[1:] if len(text) > 1 else "")
    exponent_sign = "-" if scientific_exponent < 0 else "+"
    return f"{'-' if sign else ''}{mantissa}e{exponent_sign}{abs(scientific_exponent):02d}"


def cpp_string(text: str) -> str:
    return '"' + text.replace("\\", "\\\\").replace('"', '\\"').replace("\n", "\\n") + '"'


def header() -> str:
    lines = [
        "#ifndef MAHOQC_IO_TESTS_REFERENCE_VALUES_HPP",
        "#define MAHOQC_IO_TESTS_REFERENCE_VALUES_HPP",
        "",
        "// Generated by tools/reference/io-test-values.py --header; do not edit.",
        "//",
        "// Reference values from routes independent of the code under test: SHA-256",
        "// digests from Python's hashlib, side-car file contents from exact rational",
        "// arithmetic and the definition of the IEEE 754 interchange formats, and the",
        "// shortest binary64 decimals from Python's repr of float.",
        "",
        "#include <array>",
        "#include <cstddef>",
        "#include <string_view>",
        "",
        "namespace mahoqc::test::reference {",
        "",
        "// SHA-256 message i has length sha256_message_lengths[i]; its byte j is",
        "// (131 * j + 17) mod 256.",
        f"inline constexpr std::array<std::size_t, {len(MESSAGE_LENGTHS)}> sha256_message_lengths{{",
    ]
    lines += [f"    {length}," for length in MESSAGE_LENGTHS]
    lines += ["};", ""]
    lines.append(f"inline constexpr std::array<std::string_view, {len(MESSAGE_LENGTHS)}> sha256_digests{{")
    lines += [f'    "{hashlib.sha256(message(length)).hexdigest()}",' for length in MESSAGE_LENGTHS]
    lines += ["};", ""]

    lines += [
        "// The decimals of the side-car tests. For the IEEE types the values are these",
        "// decimals followed by the largest finite value, minus the smallest normal",
        "// value, and the smallest subnormal value. Complex element k is the pair of",
        "// values k and k + 1, cyclically.",
        f"inline constexpr std::array<std::string_view, {len(DECIMALS)}> sidecar_decimals{{",
    ]
    lines += [f'    "{text}",' for text in DECIMALS]
    lines += ["};", ""]
    lines += [
        "// The bytes of a side-car file, in hexadecimal, and their SHA-256.",
        "struct ExpectedFile {",
        "    std::string_view hex;",
        "    std::string_view sha256;",
        "};",
        "",
    ]
    for name in IEEE_FORMATS:
        for complex_elements in (False, True):
            contents = binary_file(name, complex_elements)
            variable = f"{name}_{'complex' if complex_elements else 'real'}_file"
            lines.append(f"inline constexpr ExpectedFile {variable}{{")
            lines.append(f'    "{contents.hex()}",')
            lines.append(f'    "{hashlib.sha256(contents).hexdigest()}",')
            lines += ["};", ""]
    for complex_elements in (False, True):
        contents = mpfr_file(complex_elements)
        variable = f"mpfr256_{'complex' if complex_elements else 'real'}_file"
        lines.append(f"// The text file of the mpfr values at {MPFR_PRECISION} bits.")
        lines.append(f"inline constexpr ExpectedFile {variable}{{")
        lines.append(f"    {cpp_string(contents.decode('ascii'))},")
        lines.append(f'    "{hashlib.sha256(contents).hexdigest()}",')
        lines += ["};", ""]

    binary64 = ieee_values("binary64")
    lines += [
        "// The binary64 values above in the inline form: the shortest decimal that",
        "// reads back to the same value, in scientific form.",
        f"inline constexpr std::array<std::string_view, {len(binary64)}> binary64_inline{{",
    ]
    lines += [f'    "{shortest_binary64(v, n)}",' for v, n in binary64]
    lines += ["};", "", "} // namespace mahoqc::test::reference", "", "#endif", ""]
    return "\n".join(lines)


def main() -> int:
    if sys.argv[1:] == ["--header"]:
        sys.stdout.write(header())
        return 0
    print(__doc__, file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())
