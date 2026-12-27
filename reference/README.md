# Fortran reference

Builds the original XFOIL as a double-precision and a single-precision shared library, so Julia
can call the Fortran and compare results (`validation/`). The Fortran is not modified; `stubs.f`
replaces the X11 plot library with empty routines.

```sh
git clone https://github.com/RobotLocomotion/xfoil source/xfoil   # commit d11a154
julia reference/build.jl                                          # needs LLVM flang
```

On Windows the checkout stops at two files named `con.*`, which are not needed. See
`docs/DESIGN.md` for how Fortran and Julia names correspond.
