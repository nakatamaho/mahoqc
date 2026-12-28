#!/usr/bin/env python3
"""Independent verifier of the MP2 gradients, milestone M10: the command line.

docs/verification/mp2-gradients.md. Python with mpmath; nothing of MahoQC is imported or run. One file
for each part, with its method and the format of its fixture:

  mp2_gradient_densities.py   part A, amplitudes, D(0) and Theta: modules/posthf/tests/data/mp2-densities.json
  mp2_gradient_response.py    part B, orbital response of RHF and UHF, with the numbers, matrices and
                              integrals of part A: modules/response_gradient/tests/data/response.json
  mp2_gradient_rohf.py        part B2, orbital response of ROHF, with those of parts A and B:
                              modules/response_gradient/tests/data/rohf-response.json
  mp2_gradient_contraction.py part C, contraction with derivative integrals, for models of parts B and B2, whose two
                              files it reads: modules/scf_gradient/tests/data/correlated-gradient.json

Usage, --part densities (default), response, rohf or contraction:
  mp2-gradient-oracle.py --part PART > FILE     generate, --jobs N
  mp2-gradient-oracle.py --part PART --check FILE     inputs built again and compared, relations, metric,
                                          modes, and one way of the calculation again from the numbers in
                                          FILE, to 180 digits. Not the exact way, not the iterations, not
                                          the repetition
  mp2-gradient-oracle.py --part PART --compare FILE   generate everything again, compare the bytes
  mp2-gradient-oracle.py --part PART --model NAME     only this model; may be repeated. For inspection:
                                          --check and --compare need a file with all models
  mp2-gradient-oracle.py --part PART --differences    not for densities: the derivative of the energy against
                                          differences of energies with 40 digits, and the orders of the raw
                                          and the corrected energy; for rohf also the response matrix against
                                          second differences; for contraction the sum of the electronic terms
                                          for every nuclear coordinate. Experiments without a fixture
Exit status 77 if mpmath is missing. The bytes depend on basic arithmetic and square roots of mpmath only,
which round correctly, and on SHA-256 for the random integers.
"""

import argparse
import importlib.util
import sys


def main():
    parser = argparse.ArgumentParser(description="Reference values of the MP2 gradients.")
    parser.add_argument("--part", choices=("densities", "response", "rohf", "contraction"), default="densities",
                        help="part A, B, B2 or C, default densities")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--check", metavar="FILE", help="check the numbers of a file, without the exact part and the iterations")
    group.add_argument("--compare", metavar="FILE", help="generate everything again and compare the bytes")
    group.add_argument("--differences", action="store_true", help="not for densities: derivative against differences of energies")
    parser.add_argument("--model", action="append", metavar="NAME", help="make and check only this model, print its record")
    parser.add_argument("--jobs", type=int, default=1, help="processes, default 1")
    options = parser.parse_args()
    if options.jobs < 1:
        parser.error("--jobs must be at least 1")
    if options.model and (options.check is not None or options.compare is not None):
        parser.error("--model goes with neither --check nor --compare")
    if options.differences and options.part == "densities":
        parser.error("--differences needs --part response, rohf or contraction")
    if importlib.util.find_spec("mpmath") is None:
        print("mp2-gradient-oracle: mpmath is missing", file=sys.stderr)
        return 77
    if options.part == "densities":
        import mp2_gradient_densities as part
        names = [*part.exact_models(), *part.numerical_models()]
    elif options.part == "response":
        import mp2_gradient_response as part
        names = list(part.scf_models() if options.differences else part.all_models())
    elif options.part == "contraction":
        import mp2_gradient_contraction as part
        names = part.difference_models() if options.differences else list(part.all_models())
    else:
        import mp2_gradient_rohf as part
        names = part.difference_models() if options.differences else list(part.all_models())
    for name in options.model or ():
        if name not in names:
            parser.error(f"no model {name}; there are {', '.join(names)}")
    try:
        if options.check is not None:
            part.check(options.check, options.jobs)
        elif options.differences:
            part.differences(options.jobs, options.model)
        else:
            text = part.text_of(part.generate(options.jobs, options.model))
            if options.compare is not None:
                with open(options.compare, encoding="utf-8", newline="") as file:
                    part.require(file.read() == text, "the file differs from what is generated")
                print("mp2-gradient-oracle: equal bytes")
            else:
                sys.stdout.write(text)
    except (part.Fault, OSError, UnicodeDecodeError) as error:
        print(f"mp2-gradient-oracle: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
