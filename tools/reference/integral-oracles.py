#!/usr/bin/env python3
"""Driver of the independent integral oracles.

The oracles of docs/verification/integrals.md ("Independent oracles") live in
the package tools/reference/integral_oracles/ (see its __init__.py for the
interface a test generator calls). This driver runs their cross-checks:

    python3 tools/reference/integral-oracles.py --self-check --quick
    python3 tools/reference/integral-oracles.py --self-check

The quick mode works at 30 decimal digits with a reduced sample; the full
mode works at 50 digits on the complete sample, plus a few cases at 100
digits. Agreement is required to the oracle precision minus 10 digits. Every
oracle-3 value is computed with its self-verification (double evaluation)
switched on. The check runs in 2 worker processes by default (--jobs).
The exit status is 0 if every check passes, 1 on any disagreement, 2 on a
usage error, and 77 (the CTest skip status) if SymPy or mpmath is not
available.

The oracles use only the Python standard library, SymPy (core), and mpmath;
they do not call MahoQC and are written from the MahoQC formulation and the
cited papers.
"""

from __future__ import annotations

import argparse
import os
import sys


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--self-check", action="store_true",
                        help="run the cross-checks of the oracles")
    parser.add_argument("--quick", action="store_true",
                        help="reduced sample at 30 digits (with --self-check)")
    parser.add_argument("--jobs", type=int, default=2,
                        help="worker processes (default: 2, so that the check does not "
                             "oversubscribe the processors under ctest -j; 0 means the "
                             "number of processors)")
    parser.add_argument("--verbose", action="store_true", help="report every task")
    args = parser.parse_args(argv)
    if not args.self_check:
        parser.print_help()
        return 2
    if args.jobs < 0:
        parser.error("--jobs must be nonnegative")
    try:
        import mpmath  # noqa: F401
        import sympy  # noqa: F401
    except ImportError as exc:
        print(f"skipped: {exc}", file=sys.stderr)
        return 77
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from integral_oracles import selfcheck
    return selfcheck.run(quick=args.quick, jobs=args.jobs, verbose=args.verbose)


if __name__ == "__main__":
    sys.exit(main())
