"""Shared code of the MahoQC regression-harness tools.

The tools are tools/run-regression.py, tools/compare-output.py,
tools/update-reference.py, tools/migrate-schema.py,
tools/check-regression-files.py, and tools/check-samples.py. Their contract is
docs/design/regression-harness.md. This package uses the Python standard
library only. Numbers are never converted to float: they are kept as their
decimal text and compared as exact rationals.
"""

import sys as _sys

# An mpfr value of p bits is written with about 0.3 p decimal digits, so a
# precision above about 14 000 bits exceeds Python's default limit on the
# digits of an int converted from or to a string. The tools lift that limit;
# the cost of a conversion is bounded instead by the exponent rule of
# exact.MAXIMUM_DECIMAL_EXPONENT and by the size of the files read.
if hasattr(_sys, "set_int_max_str_digits"):
    _sys.set_int_max_str_digits(0)
