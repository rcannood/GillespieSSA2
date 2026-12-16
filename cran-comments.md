# GillespieSSA2 0.4.0

## Resubmission

The first submission of 0.4.0 was rejected by the incoming checks because the
overall check time on r-devel-windows-x86_64 was 11 min. The tests compile
C++ code for the propensity functions, which takes several seconds per
compilation on Windows. Tests that compile code and that are covered by other
tests are now skipped on CRAN (they still run on GitHub Actions). This reduces
the time of the tests from 106 s to 42 s on my machine.

## Changes

This release fixes several bugs in the simulation methods (see NEWS.md). One of
them made R fail with "maximal number of DLLs reached" when `ssa()` was called
several hundred times in one session; the propensity functions are now compiled
into one shared library and reused within a session.

It also removes the dependency on RcppXPtrUtils, and uses `bibentry()` instead of
`citEntry()` in CITATION, which fixes the NOTE on the current CRAN check results.

## Test environments

* local Fedora Linux 45, R 4.6.2
* GitHub Actions: ubuntu-latest (R-devel, R-release, R-oldrel-1),
  macos-latest (R-release), windows-latest (R-release)
* win-builder (R-devel)

## R CMD check results

0 errors | 0 warnings | 0 notes

## Reverse dependencies

We checked the 1 reverse dependency, comparing R CMD check results across the CRAN
and dev versions of this package (summary in revdep/README.md). No new problems
were found.

```
── CHECK ───────────────────────────────── 1 packages ──
✔ dyngen 1.1.1          ── E: 0     | W: 0     | N: 0
OK: 1
BROKEN: 0
```
