"""The compiled C code that iadpython can use."""

import pathlib

_HERE = pathlib.Path(__file__).resolve().parent


def _find(*names):
    """Return the path to the first file that exists, or None."""
    return next((str(_HERE / name) for name in names if (_HERE / name).is_file()), None)


def libiad():
    """Return the path to the libiad library."""
    return _find("libiad.dylib", "libiad.so", "libiad.dll")


def mc_lost():
    """Return the path to the mc_lost program."""
    return _find("mc_lost", "mc_lost.exe")
