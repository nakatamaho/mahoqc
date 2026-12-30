#!/usr/bin/env python3
# Offline M10 tool: <pyscf-venv>/bin/python -I tools/blackbox/mp2-total-energies.py CASE...
#
# Total energies for the external references of regressions/M000010. The input written for PySCF is
# external/pyscf.json of a case directory CASE: positions in bohr, the basis data of this repository, method,
# frozen orbitals of each spin, tolerances. Two runs, the second with the tighter tolerances that are written
# last; an energy that is not finite or changes by more than CHANGE is refused. Read are the convergence flag of the SCF and the two total energies,
# nothing else of the calculation. An error shows its type only. Exit 1 for a refusal, 2 for a tool error.
import sys
sys.tracebacklimit = 0

import argparse
from importlib import metadata
import json
import math
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from boundary import NotConverged, Refusal, finish

from pyscf import gto, mp, scf

CHANGE = 1e-10  # hartree: a tenth of the limit for the same state, docs/verification/mp2-gradients.md#rohf-forces-external


def settled(runs):
    """The energies of the second run. A comparison with NaN is false, so that finite numbers are required first."""
    first, second = runs
    if not all(map(math.isfinite, (*first, *second))):
        raise Refusal('an energy is not finite')
    if max(abs(a - b) for a, b in zip(first, second, strict=True)) > CHANGE:
        raise Refusal('the energies change on tightening')
    return second


def energies(data):
    if len(data['tolerances']) != 2:
        raise Refusal('two pairs of tolerances are required')
    basis = {element: [[l, *([float(x) for x in primitive] for primitive in primitives)] for l, primitives in shells]
             for element, shells in data['basis'].items()}
    mol = gto.M(atom=[[element, [float(x) for x in position]] for element, position in data['atoms']], unit='Bohr',
                basis=basis, cart=False, charge=data['charge'], spin=data['multiplicity'] - 1, verbose=0)
    density, runs = None, []
    for energy, gradient in data['tolerances']:
        mf = {'rhf': scf.RHF, 'uhf': scf.UHF, 'rohf': scf.ROHF}[data['method']](mol)
        mf.conv_tol, mf.conv_tol_grad, mf.max_cycle = energy, gradient, data['cycles']
        mf.direct_scf, mf.chkfile = False, None
        mf.kernel(dm0=density)
        if not mf.converged:
            raise NotConverged('the SCF of the other program has not converged')
        density = mf.make_rdm1()  # the start of the second run
        second = mp.MP2(mf, frozen=data['frozen'] or None)
        second.kernel()
        runs.append((float(mf.e_tot), float(second.e_tot)))
    return settled(runs)


def main():
    parser = argparse.ArgumentParser(description='Total energies of MP2 with PySCF for external references.')
    parser.add_argument('cases', type=Path, nargs='+')
    print('PySCF', metadata.version('pyscf'))
    for case in parser.parse_args().cases:
        reference, total = energies(json.loads((case / 'external/pyscf.json').read_text(encoding='utf-8')))
        print(f'{case.name}: determinant {reference:.12f}, second order {total:.12f} hartree')
    return 0


if __name__ == '__main__':
    finish('mp2-total-energies', main)
