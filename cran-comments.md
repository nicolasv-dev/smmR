## Submission of smmR 1.0.6

This is an update of smmR 1.0.5. Main changes (see NEWS.md):

* bug fixes: `logLik()`, `AIC()` and `BIC()` methods (they always failed),
  limit distribution of a semi-Markov chain, asymptotic variance of the
  RG-failure rate, sequences with only one state or with sojourn times all
  equal to 1, length of the simulated sequences with censoring;
* `getKernel()` and `getProcesses()` are renamed `get.kernel()` and
  `get.processes()` (the old names are deprecated, not removed);
* new documentation (description of the models and of the notation, formulas,
  references, examples for all the exported functions) and non-regression
  tests.

## R CMD check results

0 errors | 0 warnings | 0 notes

(R CMD check --as-cran, with the CRAN incoming checks.)

## Test environments

* local: Ubuntu 22.04, R 4.6.2
* GitLab CI (plmlab): rocker devcontainer tidyverse, R 4.5
* win-builder: R-devel (Windows)

## Reverse dependencies

There are no reverse dependencies on CRAN.
