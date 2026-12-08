## Submission

This is a new submission of 'simplexgame' 0.1.0.

## R CMD check results

0 errors | 0 warnings | 1 note

* checking CRAN incoming feasibility ... NOTE
  Maintainer: 'Bryan Gibson <bgibson12@student.gsu.edu>'
  New submission

On Linux the check reports the installed size (about 13 Mb, of which 12.5 Mb is
`libs`). The package is compiled C++ (game solvers, linear programming, exact
integer arithmetic and ODE kernels); the size is debugging information emitted
by the default `-g` flag, and the shared library stripped of debugging information is 0.8 Mb.

## Test environments

* local: macOS 27 (aarch64), R 4.6.2, Apple clang 21 -- `R CMD check --as-cran`
  with the remote incoming checks enabled
* local: Ubuntu 24.04 (x86_64), R 4.3.3, gcc 13.3
* GitHub Actions:
  * windows-latest: R release, R devel
  * macos-latest (aarch64): R release
  * ubuntu-latest (x86_64): R devel, R release, R oldrel-1
  * ubuntu-24.04-arm (aarch64): R release

All checks: 0 errors, 0 warnings.

## Notes for reviewers

* All examples together run in under 1 second; no example is wrapped in
  `\dontrun{}` or `\donttest{}`.
* No function writes to the user's file space, the global environment or the
  random number generator state; the tests write only to `tempdir()`.
* The optional run-time library named by the environment variable
  `SIMPLEXGAME_PAPER5_DYLIB` is never loaded unless the user sets that variable;
  every function has a built-in C++ implementation and is fully tested without it.
