#!/usr/bin/env python3
"""Line data of a gausslet in the repository: conversion and comparison.

The numbers are made by `tools/symbolic/integrate_gausslet.py --prepare FILE` with the MPFR
program of G0. That text and the JSON files of modules/gausslet/data/ hold the same numbers, the
complete set of docs/design/gausslet-integrals.md, "Without MPFR"; the form of the JSON files is
in docs/design/gausslet-executable.md, "Line data".

  write     text to JSON, `<name>-p<bits>.json` in the directory of --data
  compare   text and JSON hold the same numbers
  print     JSON to text, for a program that reads the text

Numbers are exact: a significand and a power of two, in base 2 in the text and in base 16 here.
"""
import argparse
import json
import sys
from pathlib import Path

DATA = Path(__file__).resolve().parents[1]/'modules/gausslet/data'
FORMAT = {'name': 'mahoqc-gausslet-line', 'version': 1}
WIDTH = 110  # of a line of the file


def number(text, base):
    """(m, e) for m 2^e with m odd, or (0, 0)."""
    digits, exponent = text.split('p')
    m, e = int(digits, base), int(exponent)
    if m == 0:
        return 0, 0
    zeros = (m & -m).bit_length()-1
    return m >> zeros, e+zeros


def hexadecimal(x):
    return f'{"-" if x[0] < 0 else ""}{abs(x[0]):x}p{x[1]}'


def binary(x):
    return f'{"-" if x[0] < 0 else ""}{abs(x[0]):b}p{x[1]}'


def read_text(path, name, banks, bits):
    words = Path(path).read_text().split()
    words.reverse()
    count = lambda: int(words.pop())
    real = lambda: hexadecimal(number(words.pop(), 2))
    reals = lambda n: [real() for _ in range(n)]
    data = {'format': FORMAT, 'name': name, 'precision_bits': bits, 'bank': banks}
    data['spacing'] = real()
    data['width'] = [count(), count()]
    data['stages'] = count()
    data['domain'] = {'sites': count(), 'extent': count()}
    data['budgets'] = {'point': reals(3), 'area': real(), 'moment': real(), 'metric': real()}
    data['weighted'] = reals(count())
    width, precision, cutoff = [count(), count()], count(), count()
    data['fine'] = {'width': width, 'precision_bits': precision, 'lower': reals(count()),
                    'upper': reals(count()), 'omitted': real(), 'tail': real()}
    data['first'] = count()
    data['amplitudes'] = reals(1-2*data['first'])
    changes = count() if words else 0
    if words or changes or not (cutoff == len(data['fine']['lower']) == len(data['fine']['upper'])
                                and precision == bits and len(banks) == data['stages']):
        raise SystemExit('The text is not a line without changes for this precision and bank')
    return data


def print_text(data):
    real = lambda s: binary(number(s, 16))
    fine, b = data['fine'], data['budgets']
    return ' '.join(map(str, [
        real(data['spacing']), *data['width'], data['stages'], data['domain']['sites'],
        data['domain']['extent'], *map(real, [*b['point'], b['area'], b['moment'], b['metric']]),
        len(data['weighted']), *map(real, data['weighted']), *fine['width'],
        fine['precision_bits'], len(fine['lower']), len(fine['lower']), *map(real, fine['lower']),
        len(fine['upper']), *map(real, fine['upper']), real(fine['omitted']), real(fine['tail']),
        data['first'], *map(real, data['amplitudes'])]))


def layout(value, indent=0):
    """JSON with short lists on one line and long ones wrapped."""
    pad = ' '*(indent+1)
    if isinstance(value, dict):
        return '{\n'+',\n'.join(f'{pad}{json.dumps(k)}: {layout(v, indent+1)}'
                                for k, v in value.items())+'\n'+' '*indent+'}'
    if not isinstance(value, list) or len(json.dumps(value)) < WIDTH-indent:
        return json.dumps(value)
    lines, now = [], ''
    for item in map(json.dumps, value):
        if now and len(now)+len(item)+2 > WIDTH-indent:
            lines.append(now)
            now = ''
        now += (', ' if now else '')+item
    return '[\n'+',\n'.join(pad+line for line in [*lines, now])+'\n'+' '*indent+']'


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('action', choices=('write', 'compare', 'print'))
    parser.add_argument('--text')
    parser.add_argument('--precision', type=int, required=True)
    parser.add_argument('--banks', nargs='+', default=['W652'], help='filter of each stage')
    parser.add_argument('--data', type=Path, default=DATA)
    args = parser.parse_args()
    if len(set(args.banks)) != 1:
        raise SystemExit('A line of several filters has no name yet')
    name = f'{args.banks[0].lower()}-{len(args.banks)}'
    path = args.data/f'{name}-p{args.precision}.json'
    if args.action == 'print':
        print(print_text(json.loads(path.read_bytes())))
        return
    made = read_text(args.text, name, args.banks, args.precision)
    if args.action == 'write':
        path.write_text(layout(made)+'\n')
        print(f'{path.name}: {path.stat().st_size} bytes, {len(made["amplitudes"])} amplitudes')
        return
    stored = json.loads(path.read_bytes())
    for key in {**made, **stored}:
        if made.get(key) != stored.get(key):
            sys.exit(f'{path.name}: `{key}` is not that of the new preparation')
    print(f'{path.name}: every number was made again, {len(made["amplitudes"])} amplitudes')


if __name__ == '__main__':
    main()
