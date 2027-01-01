"""Outputs of mahoqc-gausslet-scf: the echo with its defaults, and the record by itself.

docs/design/regression-harness.md, "Gausslet checks", states what is checked.
"""

from fractions import Fraction

from . import exact
from .documents import DocumentError, integer_value
from .jsontext import JsonNumber
from .quantities import QuantityError, check_stored_side_car, side_car_descriptions

PROGRAM = 'mahoqc-gausslet-scf'
RESULTS = ('energy', 'electron_counts', 'orbitals', 'solver', 'error_estimates', 'basis', 'hamiltonian', 'memory')
REQUIRED = ('line', 'strength', 'core_factor', 'spacing', 'box', 'on_sites', 'integral_bits', 'coulomb_sum', 'start')


def require(ok, message):
    if not ok:
        raise DocumentError([f'Gausslet: {message}'])


def written(value, scalar):
    """A default that is a power of two, as an output of this type has it."""
    text = {'binary128': '1.25' + 33 * '0' + 'e-01', 'mpfr': '1.25' + (digits(scalar) - 3) * '0' + 'e-01'}
    return text[scalar.name] if scalar.name in text else JsonNumber(value)


def digits(scalar):
    """The significant digits of MPFR numbers, docs/design/scalar-types.md, "Output"."""
    count = 0
    while 10**count < 2**scalar.precision_bits:
        count += 1
    return count + 1


def echo(document, output, scalar):
    """The sections `method` and `gausslet` of a case with their defaults."""
    method, given = document.get('method'), document.get('gausslet')
    require(isinstance(method, dict) and isinstance(given, dict) and given.keys() >= set(REQUIRED),
            'invalid sections of a case')
    require('basis' not in document and 'symmetry' not in document, 'a section that the program refuses')
    try:
        occupied = integer_value(output['results']['electron_counts']['n_alpha'])
    except (KeyError, TypeError):
        occupied = None
    require(occupied is not None and occupied > 0, 'no electron counts')
    number = JsonNumber
    defaults = {'more_sites': number('0'), 'more_nodes': number('0'), 'least_shift': written('1.25e-01', scalar),
                'max_vectors': number(str(max(24, 6 * occupied))), 'memory_mib': number('1024')}
    files = {'hamiltonian': True, 'dense': False, 'dense_mib': number('64')} | given.get('export', {})
    return {'method': {'max_iterations': number('40')} | method,
            'gausslet': defaults | given | {'export': files}}


def value(node, unit, what):
    require(isinstance(node, dict) and node.keys() == {'value', 'unit'} and node['unit'] == unit,
            f'{what} is not a quantity in {unit}')
    number = exact.real_of_json(node['value'])
    require(number is not None, f'{what} is not a number')
    return number


def threshold(supplied, output, scalar):
    """The threshold of the echo: the given text, or the default e^(3/8), e the spacing at one."""
    require(isinstance(supplied, dict) and supplied.keys() <= {'gausslet_residual'}, 'invalid threshold keys')
    effective = output.get('thresholds') if isinstance(output, dict) else None
    require(isinstance(effective, dict) and
            effective.keys() == {'gausslet_residual', 'small_problem_gradient', 'energy_allowance'},
            'invalid effective thresholds')
    found = {key: exact.real_of_json(node) for key, node in effective.items()}
    require(all(x is not None and x > 0 for x in found.values()), 'a threshold is not positive')
    spacing = Fraction(1, 2**(scalar.precision_bits - 1))
    if 'gausslet_residual' not in supplied:
        # x^8 = e^3 within 16 spacings of x, 128 of the power.
        require(abs(found['gausslet_residual']**8 / spacing**3 - 1) <= 256 * spacing, 'another default threshold')
    return {'gausslet_residual': effective['gausslet_residual']} | supplied


def check_arrays(results, export):
    """Every array that the request asks for is described as a file with the name of its quantity."""
    def described(node, name, *keys):
        for key in keys:
            node = node.get(key) if isinstance(node, dict) else None
        file = node.get('file') if isinstance(node, dict) else None
        require(isinstance(file, str) and file.endswith((f'.gausslet_{name}.bin', f'.gausslet_{name}.txt')),
                f'no file for {name}')
    described(results['orbitals'], 'orbitals', 'spatial', 'coefficients')
    hamiltonian = results['hamiltonian']
    if hamiltonian is None:
        return
    sets, pairs = hamiltonian['sets'], hamiltonian['interaction']['operator']['pairs']
    require(sets and len(sets) == len(pairs) and
            {integer_value(axis['set']) for axis in hamiltonian['axes']} == set(range(len(sets))), 'sets of arrays')
    for number, (one, pair) in enumerate(zip(sets, pairs)):
        for name in ('overlap', 'kinetic', 'gaussian'):
            described(one, f'{name}_{number}', name)
        described(one, f'one_body_records_{number}', 'records', 'numbers')
        described(pair, f'pair_{number}', 'factors')
        described(pair, f'pair_records_{number}', 'records', 'numbers')
    for name in ('one_body', 'interaction'):
        if export['dense']:
            described(hamiltonian['dense'], f'dense_{name}', name, 'values')
        else:
            require(hamiltonian['dense'][name] is None, f'dense {name} without a request')


def check_files(output, directory, scalar):
    """The files that the output of a run describes: presence, size, type and checksum."""
    problems = []
    for path, node in side_car_descriptions(output['results'], 'results', stored_results=True):
        try:
            check_stored_side_car(node, path, directory, scalar)
        except QuantityError as error:
            problems.append(str(error))
    if problems:
        raise DocumentError(problems)


def check_record(output, echoed, scalar):
    """Sums and relations within one output. `e` is the spacing at one of the type."""
    results = output['results']
    require(tuple(results) == RESULTS, 'members of the results')
    require(tuple(output['input'])[2:4] == ('method', 'gausslet'), 'order of the echo')
    spacing = Fraction(1, 2**(scalar.precision_bits - 1))
    energy = {key: value(node, 'hartree', f'energy.{key}') for key, node in results['energy'].items()}

    def adds(whole, *parts):
        terms = [energy[key] for key in parts]
        require(abs(energy[whole] - sum(terms)) <= 4 * spacing * max(map(abs, (energy[whole], *terms))),
                f'{whole} is not the sum of its parts')
    adds('two_electron', 'coulomb', 'exchange')
    adds('total', 'nuclear_repulsion', 'one_electron', 'coulomb', 'exchange')

    solver = results['solver']
    rows = solver['updates']
    require(solver['outcome'] == 'converged' and rows and all(row['accepted'] for row in rows), 'outcome')
    residual = value(solver['residual'], 'hartree', 'residual')
    require(rows[-1]['residual'] == solver['residual'] and rows[-1]['energy'] == results['energy']['total'] and
            residual <= exact.real_of_json(output['thresholds']['gausslet_residual']),
            'the last update is not the solution')
    basis, functions = results['basis'], 1
    for axis in basis['axes']:
        functions *= integer_value(axis['sites']['last']) - integer_value(axis['sites']['first']) + 1
    require(integer_value(basis['functions']) == functions, 'number of functions')
    counts = results['electron_counts']
    require(counts['n_alpha'] == counts['n_beta'] and
            results['orbitals']['spatial']['coefficients']['shape'] == [basis['functions'], counts['n_alpha']],
            'shape of the orbitals')
    memory = {key: integer_value(node) for key, node in results['memory'].items()}
    require(0 < memory['planned_bytes'] <= memory['limit_bytes'] ==
            integer_value(echoed['gausslet']['memory_mib']) * 2**20, 'memory')
    require((results['hamiltonian'] is not None) == echoed['gausslet']['export']['hamiltonian'], 'export')
    check_arrays(results, echoed['gausslet']['export'])
    files = output['provenance']['data_files']
    require(len(files) == 1 and files[0]['kind'] == 'gausslet_line' and
            files[0]['name'] == echoed['gausslet']['line'], 'record of the line data')
