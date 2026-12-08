#!/usr/bin/env python3
"""Compare one MahoQC output document with one reference.

The reference is a self reference (a MahoQC output document, schema
mahoqc-output) or an external reference (schema mahoqc-external-reference); its
kind is taken from its schema record. The comparison specification names the
compared results and their tolerances per scalar type. The rules are those of
docs/design/regression-harness.md, "Comparison rules": values are compared as
exact decimal numbers, side-car arrays are read exactly after their size and
SHA-256 are checked, and a missing result, a different unit, or a different
shape is a failure.

A self reference and the output are of the same scalar type, except for one
pair: a binary64 output against a self reference of higher precision. That
comparison measures the rounding error of the binary64 run; it is reported as
such and has no pass or fail verdict of its own. Any other pair of different
scalar types is a usage error.

The side-car files of a self reference named self-reference.<tag>.json are
read by default from the sibling directory self-reference.<tag>/, where
update-reference stores them; those of any other document from its directory
joined with its echoed output.directory.

Exit status: 0 when every compared quantity passes (or, for a rounding-error
measurement, when every quantity could be measured), 1 otherwise, 2 for a
usage error.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from mahoqc_regression.compare import (compare_with_external_reference, compare_with_self_reference,  # noqa: E402
                                       document_scalar_type, measures_rounding_error)
from mahoqc_regression.documents import (SELF_REFERENCE, DocumentError, parse_comparison, printable,  # noqa: E402
                                         parse_external_reference, schema_of)
from mahoqc_regression.jsontext import JsonError, load_file  # noqa: E402
from mahoqc_regression.quantities import output_side_car_directory  # noqa: E402


def tree_side_car_directory(reference: Path) -> Path | None:
    """The sibling self-reference.<tag>/ of a self reference of a case, if any."""
    match = SELF_REFERENCE.fullmatch(reference.name)
    if match is None:
        return None
    directory = reference.parent / f"self-reference.{match.group(1)}"
    return directory if directory.is_dir() else None


def main(arguments: list[str]) -> int:
    parser = argparse.ArgumentParser(
        prog="compare-output",
        description="Compare one MahoQC output document with one reference under a comparison specification.",
        epilog="Exit status: 0 pass, 1 failure, 2 usage error.")
    parser.add_argument("comparison", type=Path, help="the comparison specification (comparison.json)")
    parser.add_argument("output", type=Path, help="the output document to check")
    parser.add_argument("reference", type=Path, help="a self reference or an external reference")
    parser.add_argument("--output-files", type=Path, metavar="DIR",
                        help="directory of the side-car files of the output (default: the directory of "
                             "the output joined with its echoed output.directory)")
    parser.add_argument("--reference-files", type=Path, metavar="DIR",
                        help="directory of the side-car files of a self reference (default: as for the output)")
    parser.add_argument("--json", action="store_true", help="write the report as one JSON document")
    options = parser.parse_args(arguments)

    try:
        comparison = parse_comparison(load_file(options.comparison), str(options.comparison))
        output = load_file(options.output)
        reference = load_file(options.reference)
    except (JsonError, DocumentError) as error:
        print(printable(f"compare-output: {error}"), file=sys.stderr)
        return 1
    output_files = options.output_files or output_side_car_directory(output, options.output)
    name, _ = schema_of(reference)
    try:
        if name == "mahoqc-output":
            output_type = document_scalar_type(output)
            reference_type = document_scalar_type(reference)
            if output_type is not None and reference_type is not None and output_type != reference_type and \
                    not measures_rounding_error(output_type, reference_type):
                print(f"compare-output: the output is {output_type.tag} and the reference {reference_type.tag}; "
                      f"outputs of different scalar types are compared only to measure the rounding error of a "
                      f"binary64 output against a higher-precision self reference", file=sys.stderr)
                return 2
            reference_files = options.reference_files or tree_side_car_directory(options.reference) or \
                output_side_car_directory(reference, options.reference)
            report = compare_with_self_reference(output, output_files, reference, reference_files, comparison,
                                                 str(options.reference))
        elif name == "mahoqc-external-reference":
            quantities = parse_external_reference(reference, str(options.reference),
                                                  options.reference.resolve().parent)
            report = compare_with_external_reference(output, output_files, quantities, comparison,
                                                     str(options.reference))
        else:
            print(printable(f"compare-output: {options.reference}: neither a self reference nor an external reference"),
                  file=sys.stderr)
            return 1
    except DocumentError as error:
        print(printable(f"compare-output: {error}"), file=sys.stderr)
        return 1
    if options.json:
        print(json.dumps(report.as_json(), indent=2))
    else:
        print("\n".join(report.lines()))
    return 0 if report.passed else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
