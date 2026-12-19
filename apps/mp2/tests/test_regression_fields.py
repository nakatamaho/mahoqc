"""Exercise the MP2 runner's same-type checks without repeating the solve."""

import importlib.util
import io
import unittest
from argparse import Namespace
from contextlib import redirect_stdout
from copy import deepcopy
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[3]
spec = importlib.util.spec_from_file_location('runner', ROOT / 'tools/run-regression.py')
runner = importlib.util.module_from_spec(spec)
spec.loader.exec_module(runner)

from mahoqc_regression.jsontext import JsonNumber  # noqa: E402
from mahoqc_regression.tree import RunResult  # noqa: E402


class RegressionFields(unittest.TestCase):
    def test_same_type(self):
        tree = runner.Tree(ROOT / 'regressions')
        case = tree.load_case('mp2-rhf-water-core')
        path = case.self_reference_path('binary64')
        files = case.self_reference_files('binary64')
        live = RunResult(files, files / 'output.json', 0, '')
        live.document = runner.load_file(path)
        stored = runner.load_file(path)
        options = Namespace(program=case.comparison.program, timeout=None)

        def check(reference, field=None):
            # Leave stored-file validation and the live echo intact. Only the
            # runner's final reference load sees the one-field mismatch.
            log = io.StringIO()
            with (patch.object(runner, 'run_case', return_value=live),
                  patch.object(runner, 'load_file', return_value=reference), redirect_stdout(log)):
                passed = runner.run_one(tree, case.name, 'binary64', case.milestone, options, Path.cwd())
            lines = log.getvalue().splitlines()
            self.assertIn('== result: PASS', lines, log.getvalue())  # Ordinary quantities
            self.assertEqual(passed, field is None, f'unexpected case verdict for {field}')
            failures = [line for line in lines if line.startswith('FAIL')]
            self.assertEqual(failures, [] if field is None else [f'FAIL  Incorrect symmetry result: {field}'])

        check(stored)
        for key, value in (('enabled', False), ('detected_group', 'C1'), ('working_group', 'C1'),
                           ('selection', 'off'), ('geometry_used', 'original'), ('occupations', [])):
            with self.subTest(field=key):
                reference = deepcopy(stored)
                reference['results']['symmetry'][key] = value
                check(reference, key)
        for spin in ('alpha', 'beta'):
            with self.subTest(spin=spin):
                reference = deepcopy(stored)
                reference['results']['mp2'][spin]['frozen'] = [JsonNumber('1')]
                check(reference, f'{spin} frozen IDs')


if __name__ == '__main__':
    unittest.main()
