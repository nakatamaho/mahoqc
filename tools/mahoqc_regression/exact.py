"""Exact numbers: decimal text, IEEE 754 interchange encodings, scalar types.

Every value is a fractions.Fraction obtained exactly from the decimal text or
from the bits of an encoding. Nothing passes through float.
"""

from __future__ import annotations

import re
from decimal import Decimal, localcontext
from fractions import Fraction

from .jsontext import NUMBER_PATTERN, JsonNumber

# ---------------------------------------------------------------------------
# Scalar types (docs/design/scalar-types.md, "Supported real types")

BINARY_FORMATS = {
    # name: (precision in bits, exponent field bits, bytes per real)
    "binary32": (24, 8, 4),
    "binary64": (53, 11, 8),
    "binary128": (113, 15, 16),
}
MINIMUM_MPFR_BITS = 256
SCALAR_TAG = re.compile(r"(binary32|binary64|binary128)|mpfr-([1-9][0-9]*)")


class ScalarType:
    """A scalar type of a run: a name and a precision in bits.

    Its tag names files and tolerance entries: the name, and for mpfr the
    name followed by a hyphen and the precision, as in `mpfr-256`.
    """

    def __init__(self, name: str, precision_bits: int) -> None:
        self.name = name
        self.precision_bits = precision_bits

    @property
    def tag(self) -> str:
        return f"mpfr-{self.precision_bits}" if self.name == "mpfr" else self.name

    @property
    def is_binary(self) -> bool:
        return self.name in BINARY_FORMATS

    def __eq__(self, other: object) -> bool:
        return (isinstance(other, ScalarType) and other.name == self.name
                and other.precision_bits == self.precision_bits)

    def __hash__(self) -> int:
        return hash((self.name, self.precision_bits))

    def __repr__(self) -> str:
        return f"ScalarType({self.tag})"


def parse_scalar_tag(tag: str) -> ScalarType:
    """The scalar type of a tag. Raises ValueError."""
    match = SCALAR_TAG.fullmatch(tag)
    if match is None:
        raise ValueError(f'"{tag}" is not a scalar type tag (binary32, binary64, binary128, mpfr-<bits>)')
    if match.group(1):
        return ScalarType(match.group(1), BINARY_FORMATS[match.group(1)][0])
    bits = int(match.group(2))
    if bits < MINIMUM_MPFR_BITS:
        raise ValueError(f'"{tag}": the mpfr precision is at least {MINIMUM_MPFR_BITS} bits')
    return ScalarType("mpfr", bits)


# ---------------------------------------------------------------------------
# Decimal text


# The largest magnitude of the decimal exponent written in a number
# (docs/design/regression-harness.md, "Numbers"). A value with a larger
# exponent is rejected as unsupported, so that no comparison builds a power of
# ten of unbounded size.
MAXIMUM_DECIMAL_EXPONENT = 100000


class NumberError(ValueError):
    """Text that is not a supported decimal number."""


def is_number_text(text: str) -> bool:
    return NUMBER_PATTERN.fullmatch(text) is not None


def decimal_exponent(text: str) -> int:
    """The exponent written after e or E in decimal text, 0 when there is none.

    Raises NumberError when its magnitude exceeds MAXIMUM_DECIMAL_EXPONENT;
    the digits of the exponent are counted before any conversion.
    """
    position = max(text.find("e"), text.find("E"))
    if position < 0:
        return 0
    exponent = text[position + 1:]
    sign = -1 if exponent.startswith("-") else 1
    digits = exponent.lstrip("+-").lstrip("0") or "0"
    if len(digits) > len(str(MAXIMUM_DECIMAL_EXPONENT)) or int(digits) > MAXIMUM_DECIMAL_EXPONENT:
        raise NumberError(f'"{_excerpt(text)}": the decimal exponent exceeds {MAXIMUM_DECIMAL_EXPONENT} in '
                          f'magnitude; such a value is not supported')
    return sign * int(digits)


def _excerpt(text: str) -> str:
    return text if len(text) <= 40 else f"{text[:20]}...{text[-15:]}"


def fraction_of_text(text: str) -> Fraction:
    """The exact value of a decimal number in the JSON number grammar.

    Raises NumberError for text outside the grammar or with an exponent
    beyond MAXIMUM_DECIMAL_EXPONENT.
    """
    if not is_number_text(text):
        raise NumberError(f'"{_excerpt(text)}" is not a decimal number')
    decimal_exponent(text)
    return Fraction(text)


def real_of_json(value: object) -> Fraction | None:
    """The exact value of a JSON real: a number token or a numeric string.

    None when the value is neither; NumberError when it is one with an
    unsupported exponent.
    """
    if isinstance(value, JsonNumber):
        return fraction_of_text(value.text)
    if isinstance(value, str) and is_number_text(value):
        return fraction_of_text(value)
    return None


def format_fraction(value: Fraction | None, digits: int = 6) -> str:
    """A value for reports: scientific form with `digits` significant digits.

    None stands for an infinite ratio (a relative change from zero).
    """
    if value is None:
        return "inf"
    if value == 0:
        return "0"
    with localcontext() as context:
        context.prec = digits
        decimal = Decimal(value.numerator) / Decimal(value.denominator)
    return f"{decimal:.{digits - 1}e}"


def square_root_for_report(value: Fraction) -> Fraction:
    """A 40-digit approximation of a square root, used in reports only."""
    with localcontext() as context:
        context.prec = 40
        root = (Decimal(value.numerator) / Decimal(value.denominator)).sqrt()
    return Fraction(root)


# ---------------------------------------------------------------------------
# IEEE 754 interchange encodings (docs/design/side-car-format.md, "Binary files")


class EncodingError(ValueError):
    """An encoding that is not a finite value."""


def decode_binary(encoding: bytes, name: str) -> Fraction:
    """The exact value of a little-endian IEEE 754 binary interchange encoding.

    The layout is that of IEEE 754-2019, clause 3.4: a sign bit, a biased
    exponent field of w bits, and a trailing significand field of p - 1 bits.
    """
    precision, exponent_bits, size = BINARY_FORMATS[name]
    if len(encoding) != size:
        raise EncodingError(f"a {name} encoding has {size} bytes, not {len(encoding)}")
    bits = int.from_bytes(encoding, "little")
    fraction_bits = precision - 1
    trailing = bits & ((1 << fraction_bits) - 1)
    biased = (bits >> fraction_bits) & ((1 << exponent_bits) - 1)
    negative = bits >> (size * 8 - 1)
    bias = (1 << (exponent_bits - 1)) - 1
    if biased == (1 << exponent_bits) - 1:
        raise EncodingError("the value is not finite")
    if biased == 0:
        # Zero and subnormal numbers: 0.f * 2^(1 - bias).
        magnitude = Fraction(trailing, 1 << fraction_bits) * Fraction(2) ** (1 - bias)
    else:
        magnitude = Fraction((1 << fraction_bits) + trailing, 1 << fraction_bits) * Fraction(2) ** (biased - bias)
    return -magnitude if negative else magnitude


def round_to_binary(value: Fraction, name: str) -> Fraction:
    """The value of the binary format `name` nearest to `value`, ties to even.

    This is the rounding of IEEE 754-2019, clause 4.3.1 (roundTiesToEven),
    done in exact rational arithmetic: the result is the integer multiple of
    the quantum 2^(e - p + 1) nearest to the value, where e is the exponent of
    the value, but not less than the smallest normal exponent 1 - bias, and p
    the precision. Raises EncodingError when the value rounds to infinity.
    """
    precision, exponent_bits, _ = BINARY_FORMATS[name]
    bias = (1 << (exponent_bits - 1)) - 1
    rounded = round_significand(value, precision, 1 - bias)
    largest = (2 - Fraction(2) ** (1 - precision)) * Fraction(2) ** bias
    if abs(rounded) > largest:
        raise EncodingError(f"the value rounds to infinity in {name}")
    return rounded


def round_significand(value: Fraction, precision: int, minimum_exponent: int | None = None) -> Fraction:
    """Round to precision bits, ties to even; MPFR needs no subnormal floor here."""
    if value == 0:
        return Fraction(0)
    magnitude = abs(value)
    # The exponent e with 2^e <= magnitude < 2^(e+1).
    exponent = magnitude.numerator.bit_length() - magnitude.denominator.bit_length()
    if Fraction(2) ** exponent > magnitude:
        exponent -= 1
    if minimum_exponent is not None:
        exponent = max(exponent, minimum_exponent)
    quantum = Fraction(2) ** (exponent - precision + 1)
    # round() of a Fraction rounds half to even.
    return round(value / quantum) * quantum
