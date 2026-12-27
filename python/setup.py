"""Compile libiad and mc_lost.

These do not depend on the version of Python, so the wheel works with all of them.
`make clib` copies the C files into the directory `csrc`.
"""

import os
import re
import subprocess
import sys
from pathlib import Path

from setuptools import Distribution, setup
from setuptools.command.bdist_wheel import bdist_wheel
from setuptools.command.build_py import build_py

LIBRARY = {"darwin": "libiad.dylib", "win32": "libiad.dll"}.get(sys.platform, "libiad.so")
PROGRAM = "mc_lost.exe" if sys.platform == "win32" else "mc_lost"


def version():
    """Return the version of the C code, 4-0-0 becomes 4.0.0."""
    text = Path("csrc/version.c").read_text(encoding="utf-8")
    return re.search(r'VersionShort = "([^"]+)"', text)[1].replace("-", ".")


class Build(build_py):
    """Compile the C code into the package."""

    def run(self):
        """Create the library and the program."""
        super().run()
        out = Path(self.build_lib) / "iadpython_clib"
        out.mkdir(parents=True, exist_ok=True)

        compiler = os.environ.get("CC", "gcc" if sys.platform == "win32" else "cc").split()
        # the same as in src/Makefile, but optimized
        flags = ["-O2", "-DNDEBUG", "-fno-common", "-fsigned-char"]
        if sys.platform == "win32":
            flags.append("-static-libgcc")
        else:
            flags.append("-fPIC")

        main = Path("csrc/mc_lost_main.c")
        code = sorted(str(name) for name in Path("csrc").glob("*.c") if name != main)
        library = str(out / LIBRARY)
        program = str(out / PROGRAM)
        subprocess.check_call([*compiler, *flags, "-shared", "-o", library, *code, "-lm"])
        subprocess.check_call([*compiler, *flags, "-o", program, str(main), *code, "-lm"])


class Wheel(bdist_wheel):
    """Name a wheel that works with every version of Python on one type of computer."""

    def get_tag(self):
        """Return the tags for the name of the wheel."""
        return "py3", "none", super().get_tag()[2]


class CompiledDistribution(Distribution):
    """The wheel has compiled files even though setuptools does not know about them."""

    def has_ext_modules(self):
        """Return True so that the wheel is only for this type of computer."""
        return True


setup(version=version(), cmdclass={"build_py": Build, "bdist_wheel": Wheel}, distclass=CompiledDistribution)
