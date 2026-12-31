## Release summary

smmR 1.1.0 is a minor release (see NEWS.md):

* the S3 classes now go from the most specific to the most general class
  (e.g. `c("smmfit", "smmparametric", "smm")`), and the package's own `AIC()`
  and `BIC()` methods are removed: `logLik()` returns an object of class
  "logLik", to which `stats::AIC()` and `stats::BIC()` apply;
* new accessors (`get.states()`, `get.init()`, `get.ptrans()`,
  `get.type.sojourn()`, `get.distr()`, `get.param()`), `anova()` methods and
  `smmDistribution()`, which declares new sojourn time distributions;
* the log-likelihood of the censored models is corrected (and checked against
  an independent computation), as well as several reliability indicators;
* `fitmm()` gave a wrong transition matrix when the states were not given in
  alphabetical order: this bug, also present in the version on CRAN, is fixed;
* the number of parameters used by the AIC and the BIC of the semi-Markov models
  now includes the transition probabilities;
* non-parametric estimation with censoring at the beginning;
* smmR and drimmR (same maintainer) have generic functions with the same names:
  the methods are now declared to both generic functions (delayed S3
  registration), hence drimmR in Suggests; `simulate()` has a new argument
  `sequence_size`.

## R CMD check results

0 errors | 0 warnings | 0 notes

The note on the Fedora machines for version 1.0.7 ("Please ensure
forceSymbols = TRUE in 'smmR.so'") is addressed: `R_forceSymbols()` is now
called when the package is loaded.

## Test environments

* local: Ubuntu 22.04, R 4.6.2 (R CMD check --as-cran, with the remote checks)
* GitLab CI (plmlab): rocker devcontainer tidyverse
* win-builder: R-devel (Windows), to be run before the submission

## Reverse dependencies

There are no reverse dependencies on CRAN.
