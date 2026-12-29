"""What a validator of this directory may say when something fails.

The other program is a black box, and the text of an exception that it raises can show its inside. Only errors whose
text was written in this repository, the classes below, are printed with it; every other one shows its type. This
holds for output, logs and result files. Imported before NumPy and the other program, so that it holds for a failed
import too. tests/test_blackbox_validators.py tests it for every validator.
"""
import os
import sys
import warnings

sys.tracebacklimit = 0


class Stated(Exception):
    """An error with a text of this repository."""


class Refusal(Stated, ValueError):
    """A missed limit, an unmatched state or a result that is not complete: exit status 1."""


class NotConverged(Refusal):
    """The SCF of the other program has not converged."""


def reason(error):
    return str(error) if isinstance(error, Stated) else type(error).__name__


def uncaught(kind, error, trace):
    print(reason(error), file=sys.stderr, flush=True)
    if isinstance(error, Exception):  # a failed import: a tool error and not a mismatch, whose status is 1
        sys.stdout.flush()
        os._exit(2)


sys.excepthook = uncaught
# The default form shows the text and a line of the source.
warnings.formatwarning = lambda message, category, *place, **more: category.__name__ + '\n'


def finish(name, main):
    """The end of every validator: its exit status, 2 for an error that nothing else has caught."""
    try:
        status = main()
    except Exception as error:
        print(f'{name}: {reason(error)}', file=sys.stderr)
        status = 2
    sys.exit(status)
