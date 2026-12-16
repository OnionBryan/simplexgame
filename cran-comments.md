## Submission

This is a new submission of 'simplexgame' 0.1.0.

## R CMD check results

0 errors | 0 warnings | 1 note

* checking CRAN incoming feasibility ... NOTE
  Maintainer: 'Bryan Gibson <bgibson12@student.gsu.edu>'
  New submission

Words in DESCRIPTION that a spell check may flag are surnames (Aitchison, Banzhaf,
Cash, Hofbauer, Jonker, Karp, Kutta, Owen, Runge, Schmeidler, Shapley, Sigmund,
Friedman) or standard terms of the field (bimatrix, nucleolus, replicator, mutator).

## Test environments

* local: macOS 27 (aarch64), R 4.6.2, Apple clang 21: `R CMD check --as-cran`
  with the remote incoming checks and the PDF manual, and again with
  `_R_CHECK_DEPENDS_ONLY_=true`
* address and undefined-behaviour sanitizers over all tests and all examples,
  with Apple clang 21 (macOS) and GCC 13.3 (Ubuntu 24.04, x86_64): no reports
* GitHub Actions:
  * windows-latest: R release, R devel
  * macos-latest (aarch64): R release
  * ubuntu-latest (x86_64): R devel, R release, R oldrel-1
  * ubuntu-24.04-arm (aarch64): R release

All checks: 0 errors, 0 warnings, and no compiler warnings from the package's
code.

## Notes for reviewers

* Every exported function has an executable example. All examples together run
  in under a second; none is wrapped in `\dontrun{}` or `\donttest{}`.
* No function writes to the user's file space or the global environment, and
  none sets a seed. The functions that sample (`game_shapley_mc()`, the numerical
  search of `find_simplex_equilibria()`, and several node orders in
  `graph_communities()` and `graph_modularity_exact()`) draw from R's random
  number generator in the usual way. The tests write only to `tempdir()`.
* The package has no configure script and no system requirements beyond a
  C++17 compiler. Its functions load no external code and read no environment
  variables. One test uses a local data directory when `SIMPLEXGAME_SYNDICATE_DIR`
  names one, and a generated panel otherwise.
