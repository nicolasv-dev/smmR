# smmR: Simulation, Estimation and Reliability of Semi-Markov Models

[![PLMLab build status](https://plmlab.math.cnrs.fr/lmrs/statistique/smmR/badges/master/pipeline.svg)](https://plmlab.math.cnrs.fr/lmrs/statistique/smmR/-/pipelines) [![CRAN versions](https://www.r-pkg.org/badges/version/smmR)](https://CRAN.R-project.org/package=smmR) [![CRAN logs](https://cranlogs.r-pkg.org/badges/smmR)](https://CRAN.R-project.org/package=smmR) [![Website](https://img.shields.io/badge/website-pkgdown-blue)](https://lmrs.pages.math.cnrs.fr/statistique/smmR/)

**smmR** performs the simulation, the parametric and non-parametric estimation
and the reliability analysis of multi-state discrete-time semi-Markov models,
and the simulation and estimation of Markov chains of order *k*.

* **Models**: the sojourn time distributions depend on the current and next
  states (`"fij"`), on the current state only (`"fi"`), on the next state only
  (`"fj"`) or on none of them (`"f"`). They are either non-parametric, or chosen
  among the uniform, geometric, Poisson, discrete Weibull and negative binomial
  distributions, or declared by the user with `smmDistribution()`.
* **Estimation** by maximum likelihood, from one or several sequences, with or
  without censoring at the beginning and/or at the end of the sequences.
* **Objects and methods**: a model is specified by `smmparametric()`,
  `smmnonparametric()` or `mm()` and fitted by `fitsmm()` or `fitmm()`; the
  specified and fitted models share the methods `print()`, `simulate()`,
  `coef()` and `logLik()`, and `plot()` for the semi-Markov models. The fitted
  models also have `summary()`, `vcov()`, `confint()`, `nobs()` and `anova()`
  (likelihood ratio tests), and `AIC()` and `BIC()` apply to them. The components
  of a model are given by `get.states()`, `get.init()`, `get.ptrans()`,
  `get.type.sojourn()`, `get.distr()` and `get.param()`.
* **Reliability**: reliability, availability, maintainability, BMP- and
  RG-failure rates, mean times to failure and to repair, with asymptotic
  confidence intervals for the fitted models.
* **Basic quantities** of semi-Markov chains: semi-Markov kernel, Markov renewal
  function, transition function, limit distribution, mean sojourn and recurrence
  times.
* **Data**: the data set `rouenRain` (daily precipitation at Rouen-Boos, France,
  1995-2024).

The documentation is on the [website of the package](https://lmrs.pages.math.cnrs.fr/statistique/smmR/),
with the help pages and the vignettes ([introduction](https://lmrs.pages.math.cnrs.fr/statistique/smmR/articles/smmR.html)
and [reliability of a textile factory](https://lmrs.pages.math.cnrs.fr/statistique/smmR/articles/Textile-Factory.html)).

## Install

From CRAN:

```r
install.packages("smmR")
```

Development version, from PLMLab:

```r
# install.packages("remotes")
remotes::install_git("https://plmlab.math.cnrs.fr/lmrs/statistique/smmR")
```

## Quickstart

A semi-Markov model with three states, whose sojourn times depend on the
current state: geometric in `a`, Poisson in `b`, discrete Weibull in `c`.

```r
library(smmR)

states <- c("a", "b", "c")
ptrans <- matrix(c(0,   0.6, 0.4,
                   0.5, 0,   0.5,
                   0.7, 0.3, 0), nrow = 3, byrow = TRUE)
x <- smmparametric(states = states, init = c(1/3, 1/3, 1/3), ptrans = ptrans,
                   type.sojourn = "fi", distr = c("geom", "pois", "dweibull"),
                   param = matrix(c(0.3, 2, 0.6, NA, NA, 0.8), nrow = 3))
x
```

Simulation of two sequences, and estimation of the model, knowing the families
of the distributions (`distr`) or not (non-parametric estimation):

```r
seqs <- simulate(x, nsim = 2, sequence_size = c(2000, 5000), seed = 1)

est <- fitsmm(seqs, states, type.sojourn = "fi",
              distr = c("geom", "pois", "dweibull"))
summary(est)   # estimates, standard errors, log-likelihood, AIC, BIC

estnp <- fitsmm(seqs, states, type.sojourn = "fi")
c(parametric = AIC(est), nonparametric = AIC(estnp))
```

Reliability of the system whose working states are `a` and `b`, with
asymptotic confidence intervals:

```r
head(reliability(est, k = 30, upstates = c("a", "b")))
mttf(est, upstates = c("a", "b"))
```

## References

The implemented methods are described in:

* V. S. Barbu and N. Limnios (2008). *Semi-Markov Chains and Hidden Semi-Markov
  Models toward Applications: Their Use in Reliability and DNA Analysis*.
  Lecture Notes in Statistics, vol. 191, Springer.
  [doi:10.1007/978-0-387-73173-5](https://doi.org/10.1007/978-0-387-73173-5)
* V. S. Barbu and N. Limnios (2006). Empirical estimation for discrete-time
  semi-Markov processes with applications in reliability. *Journal of
  Nonparametric Statistics*, 18(7-8), 483-498.
  [doi:10.1080/10485250701261913](https://doi.org/10.1080/10485250701261913)
* S. Trevezas and N. Limnios (2011). Exact MLE and asymptotic properties for
  nonparametric semi-Markov models. *Journal of Nonparametric Statistics*,
  23(3), 719-739.
  [doi:10.1080/10485252.2011.555543](https://doi.org/10.1080/10485252.2011.555543)
* I. Votsi and A. Brouste (2019). Confidence interval for the mean time to
  failure in semi-Markov models: an application to wind energy production.
  *Journal of Applied Statistics*, 46(10), 1756-1773.
  [doi:10.1080/02664763.2019.1566449](https://doi.org/10.1080/02664763.2019.1566449)

smmR replaces the package [SMM](https://CRAN.R-project.org/package=SMM)
(V. S. Barbu, C. Bérard, D. Cellier, M. Sautreuil and N. Vergne (2018). SMM: An
R Package for Estimation and Simulation of Discrete-time Semi-Markov Models.
*The R Journal*, 10(2), 226-247,
[doi:10.32614/RJ-2018-050](https://doi.org/10.32614/RJ-2018-050)).

## Contributing

Contributions to this package are warmly welcome. Do not hesitate to open an issue to discuss new features.

The reference repository is at [PLMLab](https://plmlab.math.cnrs.fr/lmrs/statistique/smmR/). It is mirrored on [GitHub](https://github.com/nicolasv-dev/smmR), where anyone can [open an issue](https://github.com/nicolasv-dev/smmR/issues) to report a problem, ask a question or propose a change. Bug reports and questions can also be sent to the maintainer (see the `DESCRIPTION` file).

If you want to contribute to the code, you can fork the repository, make some changes and create a pull request to have them integrated into the package. You can use the `devtools::check()` function in order to verify that tests are still passing. See also the [contributing guidelines](https://github.com/nicolasv-dev/smmR/blob/master/CONTRIBUTING.md).

If you encounter a problem, open a new issue. Try to be concise and explain what the problem is. If you have an example code that shows the error, it can be helpful.

## Acknowledgements

We acknowledge the project AStERiCs _Apprentissage Statistique à l'Echelle pour la Représentation et la Classification non-supervisées_ (RIN project funded by the Normandy Region), DAISI on Biomedical Data Classification (co-financed by the European Union with the European Regional Development Fund (ERDF) and by the Normandy Region).
