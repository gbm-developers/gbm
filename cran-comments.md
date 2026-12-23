# gbm 2.3.1

## Submission note

This is a maintenance release addressing a memory-safety issue flagged by
CRAN's valgrind checks against the currently published gbm 2.3.0
(https://www.stats.ox.ac.uk/pub/bdr/memtests/valgrind/gbm/):

```
==948249== Conditional jump or move depends on uninitialised value(s)
==948249==    at CQuantile::FitBestConstant (quantile.cpp:193)
==948249==    by CGBM::iterate (gbm_engine.cpp:411)
==948249== Uninitialised value was created by a heap allocation
==948249==    at CGBM::Initialize (gbm_engine.cpp:135)
```

`CNode`'s `cN` field (the number of training observations assigned to a
node) was never explicitly set on a tree's root node. This was harmless
whenever a tree split at least once, since the root is then discarded as a
terminal node. But on the rare tree that finds no improving split at all
(root remains the sole terminal node), several distributions'
`FitBestConstant()`/`Adjust()` methods read `cN` (via a
`>= cMinObsInNode` comparison) before it had ever been written for that
node, which is exactly what valgrind's instrumentation caught. This affected
`distribution = "quantile"` in the reported trace, but the same
uninitialized read was reachable from `coxph`, `laplace`, `multinomial`, and
`tdist`, which all check `cN` in the same way.

We fixed this in three places, each independently sufficient to satisfy
valgrind but serving a distinct purpose: the root node's `cN` is now set
explicitly at creation to the correct observation count (`src/tree.cpp`);
`CNode`'s constructor now initializes `cN` (protects first use of any node);
and the node factory's node-recycling pool now resets `cN` on every reuse
(`src/node_factory.cpp`), which is the one that actually prevents a stale
count left over from a node's previous use from silently persisting into
its next one — a correctness concern independent of what valgrind can detect.

We verified the fix using R-hub's valgrind container
(`ghcr.io/r-hub/containers/valgrind`), driven via this package's own
`.github/workflows/rhub.yaml` (`gh workflow run rhub.yaml -f config=valgrind`):
the same test suite that previously produced the trace above now completes
with `ERROR SUMMARY: 0 errors from 0 contexts` throughout.

## Test environments

* Windows (win-builder, R-devel)
* Debian Linux x86_64 (R-devel)
* Ubuntu 24.04 Linux aarch64 (GitHub Actions, R release)
* macOS arm64 (GitHub Actions, R release)
* R-hub valgrind container (Linux x86_64, R-devel)

## R CMD check results

0 errors | 0 warnings | 0 notes
