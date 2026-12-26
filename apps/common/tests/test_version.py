"""`--version` of every executable, docs/design/runtime-model.md, "The option --version".

Usage: test_version.py VERSION_LINE APPS EXECUTABLE...

VERSION_LINE prints the line for given texts. APPS is the source directory of the
executables; every executable that a CMakeLists.txt below it defines must be given, so
that a later one cannot be forgotten.
"""
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest

LINE, APPS, PROGRAMS = sys.argv[1], Path(sys.argv[2]), [Path(p).resolve() for p in sys.argv[3:]]
TIME = 20  # seconds; a program that waits for an input never ends


def run(program, *arguments, **options):
    return subprocess.run([program, *arguments], stderr=subprocess.PIPE, text=True, timeout=TIME,
                          **({'stdout': subprocess.PIPE, 'stdin': subprocess.DEVNULL} | options))


def line(*texts):
    return run(LINE, *texts).stdout


class Version(unittest.TestCase):
    def test_line(self):
        commit = '0123abcdef0123456789abcdef0123456789abcd'
        for revision, shown in ((commit, '0123abc'), (commit + '-modified', '0123abc-modified'),
                                ('f' * 64, 'fffffff'), ('unknown', 'unknown')):
            self.assertEqual(line('mahoqc-cc', '20261224-m009-dev', revision),
                             f'mahoqc-cc 20261224-m009-dev ({shown})\n')
        self.assertEqual(line('mahoqc-cc', 'unknown-m009-dev', 'unknown'), 'mahoqc-cc unknown-m009-dev (unknown)\n')

    def test_every_executable_is_here(self):
        defined = set()
        for path in APPS.rglob('CMakeLists.txt'):
            text = re.sub(r'#.*', '', path.read_text(encoding='utf-8'))
            defined |= set(re.findall(r'add_executable\s*\(\s*(mahoqc[\w.-]*)', text))
        self.assertGreaterEqual(len(defined), 11)
        self.assertEqual(defined, {p.name for p in PROGRAMS})

    def test_programs(self):
        for program in PROGRAMS:
            with self.subTest(program=program.name), tempfile.TemporaryDirectory() as name:
                folder = Path(name)
                # The error document without an argument states the version of this build.
                usage = run(program)
                record = json.loads(usage.stdout)
                self.assertEqual((usage.returncode, record['status']), (1, 'error'))
                provenance = record['provenance']
                self.assertEqual(provenance['program'], program.name)
                expected = line(program.name, provenance['version'], provenance['source_revision'])

                def answered(**options):
                    done = run(program, '--version', **options)
                    self.assertEqual((done.returncode, done.stdout, done.stderr), (0, expected, ''))
                answered()
                # No input is read: a pipe of this name, or an open standard input, would block.
                os.mkfifo(folder / '--version')
                reader, writer = os.pipe()
                bad = os.environ | {'MAHOQC_BASIS_DATA_DIR': 'relative/and/missing'}
                answered(cwd=folder, stdin=reader, env=bad)
                os.close(reader)
                os.close(writer)
                # Neither is the directory: unreadable, and removed.
                closed = folder / 'closed'
                closed.mkdir()
                answered(cwd=closed, preexec_fn=lambda: closed.chmod(0))
                closed.chmod(0o700)
                answered(cwd=closed, preexec_fn=closed.rmdir)
                self.assertEqual([p.name for p in folder.iterdir()], ['--version'])

                # Only alone and only in this spelling.
                for arguments in (('--version', '-'), ('-', '--version'), ('--version', '--version')):
                    done = run(program, *arguments)
                    error = json.loads(done.stdout)
                    self.assertEqual(done.returncode, 1)
                    self.assertEqual(error['error'], record['error'], arguments)
                for argument in ('--Version', '-version', '--version=1', 'version'):
                    done = run(program, argument)
                    self.assertEqual((done.returncode, json.loads(done.stdout)['status']), (1, 'error'), argument)
                with open('/dev/full', 'w') as full:
                    done = run(program, '--version', stdout=full)
                self.assertEqual((done.returncode, done.stderr), (1, f'{program.name}: cannot write the version\n'))


if __name__ == '__main__':
    unittest.main(argv=sys.argv[:1])
