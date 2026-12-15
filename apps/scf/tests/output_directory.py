"""Check output.directory for inline results and side-car writes."""

import os
from pathlib import Path
import sys
import tempfile

from test_mahoqc_scf import document, run


def check(directory, destination):
    system, integrals, symmetry, scf, gradient, optimize = sys.argv[1:]
    request = document("binary64", 53)
    request["output"] = {"directory": destination}
    error = ("io_failure", "output.directory")
    path = directory / "input.json"
    for program in (scf, gradient, optimize):
        run(program, path, request, error)
    del request["method"], request["symmetry"]
    for limit in (0, 1024):
        request["output"]["inline_limit"] = limit
        for program in (integrals, symmetry):
            run(program, path, request, error)
    del request["basis"]
    run(system, path, request, error)


with tempfile.TemporaryDirectory() as temporary:
    root = Path(temporary)
    check(root, "missing")
    readonly = root / "readonly"
    readonly.mkdir()
    readonly.chmod(0o555)
    try:
        if not os.access(readonly, os.W_OK):  # Privileged users can still write.
            check(root, readonly.name)
    finally:
        readonly.chmod(0o700)
