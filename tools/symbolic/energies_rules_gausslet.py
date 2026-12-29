#!/usr/bin/env python3
"""Tests of the records and conditions of energies_gausslet.py (G3, part E).

Equations: those of energies_gausslet.py. Criteria: docs/verification/gausslet-rhf.md, "Rows of the
promotion table", and its record of part E. This is numerics, not symbolic proof.

rules     numbers of the exchange, and the conditions of the rows on made-up records;
small     the way from the starts over the pieces to the joint energy on 45 functions in binary64,
          and records that must be refused.

Common inputs are the amplitudes of the line, the definition of the map and the request.
Assumptions: charges, core sizes, strength, spacing and exponents positive, all real.
"""
import argparse
import contextlib
import io
import json
import tempfile
from pathlib import Path
from types import SimpleNamespace

from mpmath import mp, mpf

import complete_gausslet as complete
from energies_gausslet import (FINER, Energies, Used, binary, checksum, dyadic, finer_than, joined,
                               line_words, packed, same_but, unpacked, with_conversion)
from integrate_gausslet import check, decode, encode, rounded
from product_gausslet import FEW_TERMS, FULL_SUM, Request
from solve_gausslet import Solved


class SmallEnergies(Energies):
    """The same functions on a small set with a short sum: two nuclei on z, so that two axes have
    different maps and the long one two centers. A goal of 12 bits stands for the usual preparation
    and one of 20 bits, still in binary64, for the finer one."""
    MOLECULES = {'X': [(3, ('0', '0', '0')), (1, ('0', '0', '1.5'))],
                 'Y': [(3, ('0', '0', '0')), (1, ('0', '0', '1.75'))]}
    FUNCTIONS = dict.fromkeys('XY', ((0, 3), (0, 1), (1, 1)))
    STARTS, UPDATES = dict.fromkeys('XY', ('S1', 'S2')), dict.fromkeys('XY', 40)
    PIECES, FINE, RECORD_SHARE = dict.fromkeys('XY', 3), (53, 20), 1
    SITES = (-1, 1), (-1, 1), (-1, 3)
    SUMS = dict(zip((*FULL_SUM, *FINER), (*FEW_TERMS, '0.25', '24', '2000')))

    def wanted(self, nuclei, strength, sums=FULL_SUM, margin='10', spacing='10', more=(0, 0)):
        """So few functions need two more sites for the widest pair factor."""
        return Request(self.p, nuclei, strength=strength, spacing=spacing, sites=self.SITES,
                       alignment=('both',)*3, more=(more[0]+2, more[1]), bits=12,
                       sums=[self.SUMS[v] for v in sums])

    def ends(self, action):
        """What reading ends with: records are read afresh."""
        self.read.clear()
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                action()
        except (complete.Unresolved, AssertionError) as reason:
            return str(reason)
        return 'accepted'

    def signed(self, group, change):
        """A record with another content, signed again; and the old one."""
        path = self.kept.path(self.place(group))
        old = path.read_text()
        body = json.loads(old)
        change(body)
        body.pop('digest')
        path.write_text(json.dumps({**body, 'digest': self.kept.digest(body)}))
        return path, old

    def refused(self, group, change, action, reason):
        """The record with this fault is refused for this reason."""
        path, old = self.signed(group, change)
        got = self.ends(action)
        path.write_text(old)
        check(reason in got, f'{group}, expected "{reason}": {got[:200]}')

    def whole(self):
        """From the starts over the pieces to the joint energy, then what must be refused."""
        self.kept.programs = lambda: self.kept.origin  # every use of a record forms it, 25 ms
        self.begin()
        for energy in 'point', 'halo':
            for label in 'S1', 'S2':
                self.start('X', '0.28', label, energy)
            self.choice('X', '0.28', 'S1,S2', energy)
        for name, energy in ('X', 'window'), ('X', 'transfer'), ('Y', 'point'):
            self.start(name, '0.28', 'S1', energy)
        for k in range(3):
            self.piece('X', '0.28', k)
        self.start('X', '0.28', 'S1', 'joint')
        self.start('X', '0.28', 'S2', 'joint')
        self.choice('X', '0.28', 'S1,S2', 'joint')
        self.read.clear()
        # The joined arrays against those of one preparation of all terms with the finer goal.
        fine = self.request('X', '0.28', 'joint')
        fine.bits = self.FINE[1]
        rows = self.good([fine.words(), ['prepare'], ['used'], *self.commands(
            'X', 'S1', updates=40)])
        used, x = Used(' '.join(rows[2])), Solved(rows[3])
        joint = self.chosen('X', '0.28', 'joint')
        check([a.sums for a in used.sets] == [a.sums for a in joint.used.sets], 'joined arrays')
        check(joint.label == 'S1' and (x.total, x.parts, x.residual, x.epsilon) == (
            joint.record.energy, joint.solved.parts, joint.record.residual, joint.solved.epsilon),
            'energy with the joined arrays')
        point = self.chosen('X', '0.28').used
        check(joint.used.sets[0].sums != point.sets[0].sums,
              'the finer arrays are those of the point')
        pieces = [self.read[f'piece:X:0.28:{k}'] for k in range(3)]
        for some, usual, want in (
                (pieces, point, 'accepted'), (pieces[:2], point, 'terms of the pieces'),
                ([*pieces, pieces[0]], point, 'terms of the pieces'),
                (pieces, used, 'step not smaller')):  # no finer than those that they are
            with contextlib.redirect_stdout(io.StringIO()):
                try:
                    got = self.outcome_of(lambda: joined(usual, some))
                except AssertionError as fault:
                    got = str(fault)
            check(got == want, f'joined pieces: {got} in place of {want}')
        self.refusals_of_records()

    def refusals_of_records(self):
        def read(energy='point'):
            if energy == 'new choice':  # the writer sees it first
                return lambda: self.choice('X', '0.28', 'S1,S2', 'halo')
            if energy in ('window', 'transfer'):  # one start
                return lambda: same_but(self.begun('X', '0.28', 'S1', energy).used, self.begun(
                    'X', '0.28', 'S1', 'point').used, energy)
            return lambda: self.chosen('X', '0.28', energy)

        def data(body):
            return body['content']['data']

        def word(part, place, new):
            """Another word of an answer, by its place or by its value."""
            def change(body):
                words = data(body)[part].split()
                where = words.index(place) if isinstance(place, str) else place
                words[where] = new(words[where]) if callable(new) else new
                data(body)[part] = ' '.join(words)
            return change

        def copied(source):
            """All data of another record."""
            content = json.loads(self.kept.path(self.place(source)).read_text())['content']
            return lambda body: body.update(content=content)
        for energy in 'point', 'halo', 'window', 'transfer', 'joint':
            check(self.ends(read(energy)) == 'accepted', f'{energy} as it is')
        one_, usual = 'start:X:0.28:S1:point', self.begun('X', '0.28', 'S1', 'point')
        energy = encode(usual.record.energy)
        last = usual.data['solution'].split()
        lower = encode(usual.record.energy-abs(usual.record.energy)*mpf(2)**-40)
        # The error of the kinetic energy of the first set, as the joint energy has it.
        declared = encode(self.begun('X', '0.28', 'S1', 'joint').used.sets[0].records[
            'kinetic'][0].error)
        # Five of the six fields and their sum end three words before epsilon.
        place = len(last)-1-last[::-1].index(encode(usual.solved.arrays))-6
        check([decode(w) for w in last[place:place+7]] == [
            *usual.solved.fields, usual.solved.arrays], 'places of the fields')
        cases = [
            # Of another system, energy, start or strength, as it is or without its own question.
            (one_, copied('start:Y:0.28:S1:point'), 'point', 'centers'),
            (one_, copied('start:X:0.28:S1:halo'), 'point', 'accuracy'),
            ('start:X:0.28:S1:transfer', copied(one_), 'transfer', 'line'),
            ('start:X:0.28:S1:window', copied('start:X:0.28:S1:halo'), 'window', 'accuracy'),
            ('start:X:0.28:S1:joint', copied(one_), 'joint', 'values of'),
            (one_, copied('start:X:0.28:S2:point'), 'point', 'file of the orbitals'),
            (one_, lambda body: body['key'].update(group='x'), 'point', 'another question'),
            (one_, lambda body: body['key']['question'].update(start='S2'), 'point',
             'another question'),
            (one_, lambda body: body.update(run='0'*32), 'point', 'another run'),
            (one_, lambda body: body.update(origin='0'*64), 'point', 'another origin'),
            (one_, lambda body: body['content'].update(seconds=1741.), 'point', '1741.0 seconds'),
            (one_, lambda body: body['content'].update(GiB=2.5), 'point', '2.5 GiB'),
            # One number of what was used.
            (one_, word('used', 4, '13'), 'point', 'accuracy'),
            (one_, word('used', 3, '7'), 'point', 'line'),
            (one_, word('used', 8, lambda w: encode(decode(w)*(1+mpf(2)**-40))), 'point', 'sum'),
            (one_, word('used', 46, lambda w: encode(decode(w)*(1+mpf(2)**-30))), 'point',
             'strength'),
            # The window of the last pair factor, and the error of a declared array.
            ('start:X:0.28:S1:halo', word('used', -9, lambda w: str(int(w)+1)),
             'new choice', 'halo: ('),
            ('start:X:0.28:S1:joint', word('used', declared, lambda w: encode(2*decode(w))),
             'joint', 'errors of'),
            # The energy alone, then in every place of the answer.
            (one_, word('solution', energy, lower), 'point', 'solution of another update'),
            (one_, lambda body: data(body).update(solution=' '.join(
                lower if w == energy else w for w in last)), 'point', 'sum of the parts'),
            (one_, lambda body: data(body).update(orbitals='0'*64), 'point', 'file of the orb'),
            *((one_, word('solution', place+k, lambda w: encode(rounded(decode(w)*(
                1+mpf(2)**-10), 53))), 'point', f'field {name}')
              for k, name in ((0, 'kinetic'), (2, 'metric'), (6, 'arrays'))),
            # The choice at the point is a part of the question of every other one.
            ('choice:X:0.28:point', lambda body: data(body)['answers'].update({
                'odd S1': '1p-60 0p0'}), 'halo', 'another question'),
            # The choice: all curvatures with the other sign, so that an escape is asked for, which
            # the record does not have; and an answer that is missing. Which start is the lowest,
            # and so which curvatures are there, is up to the rounding of the back end.
            ('choice:X:0.28:point', lambda body: data(body)['answers'].update({
                k: ' '.join('-'+w if j % 3 == 0 else w for j, w in enumerate(v.split()))
                for k, v in data(body)['answers'].items() if k.startswith('curvature')}), 'point',
             "'escape'"),
            ('choice:X:0.28:point', lambda body: data(body)['answers'].pop('odd S1'), 'point',
             'odd S1'),
            # The pieces: a value, its conversion, the terms of another one.
            ('piece:X:0.28:1', lambda body: data(body)['sets'][1].update(pair=[packed(
                [v*(1+2.**-50) for v in unpacked(data(body)['sets'][1]['pair'][0])]),
                data(body)['sets'][1]['pair'][1]]), 'joint', 'values of pair'),
            ('piece:X:0.28:1', lambda body: data(body)['sets'][0]['kinetic'].__setitem__(
                1, ['1p-20']), 'joint', 'conversion'),
            ('piece:X:0.28:1', copied('piece:X:0.28:0'), 'joint', 'terms of the piece'),
            ('piece:X:0.28:2', word('used', 4, '39'), 'joint', 'preparation')]
        for group, change, which, reason in cases:
            self.refused(group, change, read(which), reason)
        # A number that no rule sees makes another solution, and the choice belongs to the old one.
        self.refused(one_, word('solution', place+3, lambda w: encode(rounded(
            decode(w)*(1+mpf(2)**-30), 53))), read(), 'another question')
        # Pieces that are no finer than the point, and records of the same and of
        # other programs.
        point = self.begun('X', '0.28', 'S1', 'point').used
        check(self.outcome_of(lambda: finer_than(point, point, range(len(point.exponents)))) ==
              'step not smaller', 'an equal step accepted')
        self.begin()
        check(self.ends(read()) == 'accepted', 'the run goes on')
        self.kept.origin = '1'*64
        self.begin()
        check('no record' in self.ends(read()), 'records of other programs')
        print(f'  small set: the joined arrays are those of one preparation; {len(cases)+3} '
              'records refused')

    @staticmethod
    def outcome_of(action):
        try:
            action()
        except complete.Unresolved as reason:
            return str(reason).split(': ')[-1]
        return 'accepted'

    @classmethod
    def comparisons(cls):
        """`finer_than` and `same_but` on made-up records, one fault at a time."""
        def q(**more):
            return SimpleNamespace(**{**dict(nodes=9, halo=9, window=0, halved=0, step=mpf(1)/12,
                                             error=mpf(0)), **more})

        def used(change=None, terms=2, **more):
            x = SimpleNamespace(n=3, records={
                'weights': [q()], 'overlap': [q()], 'kinetic': [q()],
                'gaussian': [q(), q(halo=0, window=18, step=mpf(7)/20)]*(terms//2),
                'pair': [q(sharp=mpf(7)/20, local=0),
                         q(sharp=mpf(7)/20, local=3, window=18)]*(terms//2)})
            for name, k, values in change or ():
                x.records[name][k] = SimpleNamespace(**{**vars(x.records[name][k]), **values})
            made = SimpleNamespace(sets=[x], exponents=[0]*terms, **more)
            made.arrays = lambda: Used.arrays(made)
            return made
        fine = [*((name, 0, {'step': mpf(1)/14, 'halo': 12}) for name in Used.NAMES[:4]),
                ('gaussian', 1, {'step': mpf(3)/10, 'window': 21}),
                ('pair', 0, {'step': mpf(1)/14, 'sharp': mpf(3)/10, 'halo': 12}),
                ('pair', 1, {'step': mpf(1)/28, 'sharp': mpf(3)/20, 'halved': 1, 'halo': 12,
                             'window': 21})]
        cases = [((), 'accepted'), ((('kinetic', 0, {'step': mpf(1)/12}),), 'step not smaller'),
                 ((('gaussian', 1, {'step': mpf(7)/20}),), 'step not smaller'),
                 ((('gaussian', 1, {'window': 20}),), 'shorter window'),
                 ((('gaussian', 1, {'window': 21, 'step': mpf(3)/10}),), 'accepted'),
                 ((('pair', 1, {'window': 20}),), 'shorter window'),
                 ((('pair', 1, {'sharp': mpf(7)/20, 'halved': 0}),), 'step not smaller'),
                 ((('pair', 0, {'sharp': mpf(1)}),), 'accepted'),  # rule V has no part in it
                 ((('pair', 0, {'step': mpf(1)/12}),), 'step not smaller'),
                 ((('pair', 0, {'halo': 8}),), 'shorter halo'),
                 ((('weights', 0, {'halo': 8}),), 'shorter halo')]
        for change, want in cases:
            got = cls.outcome_of(lambda: finer_than(used([*fine, *change]), used(), [0, 1]))
            check(got == want, f'finer preparation with {change}: {got}')
        # The production step halved, so that a finer step need not be smaller; terms by place.
        halved = used([('gaussian', 1, {'step': mpf(7)/40, 'halved': 1})])
        check(cls.outcome_of(lambda: finer_than(used(fine), halved, [0, 1])) ==
              'step not smaller', 'half the step at the point')
        four = used([('gaussian', 2, {'step': mpf(1)/99})], 4)
        for places, want in ([0, 1], 'accepted'), ([2, 3], 'step not smaller'):
            check(cls.outcome_of(lambda: finer_than(used(fine), four, places)) == want,
                  f'terms {places}')
        moved = {'halo': 13}, {'window': 22}, {'halved': 1}, {'step': mpf(1)/13}
        for energy, right in (('halo', 0), ('window', 1), ('transfer', None)):
            good = [(name, k, change) for name in Used.NAMES for k in (0, 1)
                    for change in [{'halo': 13} if energy == 'halo' and not (name, k) == (
                        'gaussian', 1) else {'window': 22} if energy == 'window' and (name, k) in (
                            ('gaussian', 1), ('pair', 1)) else {}]
                    if k < len(used().sets[0].records[name])]
            same_but(used(good), used(), energy)
            for change in ({'halo': 12}, {'window': 21}, *(
                    x for k, x in enumerate(moved) if k != right), {'sharp': mpf(1)}):
                try:
                    same_but(used([*good, ('pair', 1, change)]), used(), energy)
                except AssertionError:
                    continue
                raise AssertionError(f'{energy} with {change} accepted')
            # Rule V on the added nodes only, of which there are eight here.
            for local, nodes, fits in ((8, 17, True), (9, 17, False), (8, 16, False)):
                change = 'pair', 0, {'window': 18, 'local': local, 'nodes': nodes}
                try:
                    same_but(used([*good, change]), used(), energy)
                    found = True
                except AssertionError:
                    found = False
                check(found is (fits and energy == 'halo'), f'{energy}: rule V at {local} nodes')
        print('  conditions of the rows on made-up records')

    @staticmethod
    def numbers():
        """Numbers of the exchange: rounding once, also below the normal range, and checksums."""
        with mp.workprec(600):
            # The third to last is rounded up; with 60 bits in between it would become a tie.
            words = ['0p0', '1p0', '-101p-3', '1p-1074', '1p-1075', '11p-1075', '1p-2000',
                     '1'+'0'*52+'1p0', '1'+'0'*51+'11p0', '1'+'0'*52+'1'+'0'*16+'1p-70', '1p40',
                     '-1p-1080']
            want = [0., 1., -0.625, 2.**-1074, 0., 2.**-1073, 0., 2.**53, 2.**53+4, 1+2.**-52,
                    2.**40, 0.]
            for w, v in zip(words, want, strict=True):
                check(binary(w) == v, f'{w} is rounded to {binary(w)}')
                check(decode(dyadic(binary(w))) == mpf(binary(w)), f'{w} there and back')
        check(checksum([0.]) == checksum([-0.]) != checksum([0., 0.]) and
              checksum([1., 2.]) != checksum([2., 1.]) != checksum([2., 2.**-1074]), 'checksums')
        values = [1.5, -0., 2.**-1074]
        check(list(unpacked(packed(values))) == values, 'numbers of a record')
        for error, moved in ((mpf(3), mpf(1)), (mpf(1)/3, mpf(5)), (mpf(0), mpf(1)/7)):
            check(0 <= with_conversion(error, moved)/(error+moved)-1 <= mpf(2)**-35,
                  'error with the conversion')


def small(args):
    """In a folder of its own. The line in the place of that of binary128 has two other tiny
    amplitudes."""
    with tempfile.TemporaryDirectory() as folder:
        front, first, amplitudes = line_words(Path(args.line).read_text())
        for place in 0, -1:
            digits, exponent = amplitudes[place].split('p')
            amplitudes[place] = f'{3*int(digits, 2):b}p{int(exponent)-1}'
        args.records, args.fine_line = folder, f'{folder}/line.txt'
        Path(args.fine_line).write_text(' '.join([*front, str(first), *amplitudes])+'\n')
        SmallEnergies(args).whole()


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('probe')
    parser.add_argument('--line', required=True, help='line data of the checker of G1')
    parser.add_argument('--group', required=True, choices=('rules', 'small'))
    args = parser.parse_args()
    args.precision, mp.prec = 53, 180
    if args.group == 'small':
        small(args)
        return
    SmallEnergies.numbers()
    SmallEnergies.comparisons()


if __name__ == '__main__':
    main()
