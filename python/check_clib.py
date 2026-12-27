"""Check an installed iadpython-clib package, see `make clib`."""

import ctypes
import subprocess
from importlib.metadata import version

import iadpython_clib

library = ctypes.CDLL(iadpython_clib.libiad())
short = ctypes.c_char_p.in_dll(library, "VersionShort").value.decode()
assert short.replace("-", ".") == version("iadpython-clib"), f"library is version {short}"
assert all((ctypes.c_int * 4).in_dll(library, "Struct_Sizes")), "structure sizes are missing"

# R and T for a=0.9, b=2, g=0.8, n=1.4 with slides that have an index of 1.5
library.ez_RT.argtypes = [ctypes.c_int] + [ctypes.c_double] * 6 + [ctypes.POINTER(ctypes.c_double)] * 4
library.ez_RT.restype = None
found = [ctypes.c_double() for _ in range(4)]
library.ez_RT(16, 1.4, 1.5, 1.5, 0.9, 2, 0.8, *found)
for value, expected in zip(found, (0.116733, 0.548845, 0.183270, 0.433343)):
    assert abs(value.value - expected) < 2e-6, f"{value.value} should be {expected}"

command = [iadpython_clib.mc_lost(), "-L", "-p", "10000", "-s", "1", "-a", "0.9", "-b", "2", "-g", "0.5"]
done = subprocess.run(command, capture_output=True, text=True, timeout=60, check=True)
assert done.stdout.strip(), "mc_lost printed nothing"
print(f"iadpython-clib {version('iadpython-clib')} works")
