## Resubmission

This is a resubmission. In this version we have:

* replaced the relative link to CONTRIBUTING.md (a file excluded from the
  package build) in README.md by its full URL.

## Release summary

smmR 1.0.7 comes only a few days after 1.0.6 (2026-11-28). We apologize for
the short interval: the new standard S3 methods are required for the
submission of an article describing the package to the Journal of Statistical
Software, whose editors ask for classed objects with print(), summary(),
coef(), vcov(), logLik() and nobs() methods, and whose reviewers use the CRAN
version.

Changes (see NEWS.md):

* new S3 methods `print()`, `summary()`, `coef()`, `vcov()` and `nobs()` for
  the Markov and semi-Markov models; `logLik()` returns an object of class
  "logLik";
* sequences can be given as factors;
* stricter checks of the arguments (the sum of the initial distribution was
  not checked);
* new data set `rouenRain` (Meteo-France open data, Licence Ouverte 2.0) and
  log-likelihood of the non-parametric models censored at the end.

## R CMD check results

0 errors | 0 warnings | 1 note

* "Days since last update": see the release summary above.

## Test environments

* local: Ubuntu 22.04, R 4.6.2
* GitLab CI (plmlab): rocker devcontainer tidyverse
* win-builder: R-devel (Windows)

## Reverse dependencies

There are no reverse dependencies on CRAN.
