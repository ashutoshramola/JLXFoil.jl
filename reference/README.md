# Fortran reference

Builds the original XFOIL as a double-precision and a single-precision shared library, so Julia
can call each Fortran routine and compare it with the port. The Fortran is not modified; `stubs.f`
replaces the X11 plot library with empty routines.

```sh
git clone https://github.com/RobotLocomotion/xfoil source/xfoil   # commit d11a154
julia reference/build.jl                                          # needs LLVM flang
```

On Windows the checkout stops at two files named `con.*`, which the port does not need. See
`docs/PORTING.md` for how Fortran and Julia names correspond.
