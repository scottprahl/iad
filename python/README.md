# iadpython-clib

The C library `libiad` and the program `mc_lost`, compiled so that
[iadpython](https://github.com/scottprahl/iadpython) can use them. `iadpython` finds this package when it is
installed. It needs `libiad` for `iadpython.iadc` and `mc_lost` to correct for light lost out the sides of a sample.

Neither one depends on the version of Python, so there is one wheel for each type of computer.

Use `make clib` in the [iad](https://github.com/scottprahl/iad) repository to build and check the wheel. This needs
`uv` and a C compiler. `make` copies the C files into `csrc` first, so do not edit those.
