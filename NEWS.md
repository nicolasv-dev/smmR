# smmR 1.1.0

## Breaking changes

* The S3 classes now go from the most specific to the most general class: a
  model specified by `smmparametric()` has the class
  `c("smmparametric", "smm")` (instead of `c("smm", "smmparametric")`), and a
  fitted model the class `c("smmfit", "smmparametric", "smm")` (same for the
  non-parametric models). Code that tests the classes with `inherits()` or
  the `is.*()` functions is not affected.

* The methods `AIC()` and `BIC()` of the package are removed: `logLik()`
  returns an object of class `"logLik"` (attributes `df` and `nobs`), so
  that the functions `AIC()` and `BIC()` of the package stats apply to it.
  `AIC(fit)` and `BIC(fit)` are unchanged for a fitted model. For a model
  specified by the user, or for other sequences than those of the
  estimation, write `AIC(logLik(x, sequences = seqs))` instead of
  `AIC(x, sequences = seqs)`. The log-likelihood can still be computed on any
  sequences, for any model, with `logLik(x, sequences = seqs)`.

* `get.Kpar()`, and so `AIC()`, `BIC()`, `summary()` and the column `Df` of
  `anova()`: the free transition probabilities of the embedded Markov chain,
  s (s - 2), are now counted in the number of parameters of the semi-Markov
  models (for the parametric type `"fij"`, only the transitions declared
  possible). The AIC and the BIC of a semi-Markov model can now be compared
  with those of a Markov chain: a Markov chain of order 1 and the same model
  written as a semi-Markov model with geometric sojourn times have the same
  AIC. The order of the parametric semi-Markov models of the same type is
  unchanged, and so are the likelihood ratio tests between them.

* `get.Kpar()` of a non-parametric model of type `"fij"`: there are s (s - 1)
  sojourn time distributions, and not s (s - 2). With two states, the number
  of parameters was 0.

## New functions

* Accessors to the components of the models: `get.states()`, `get.init()`,
  `get.ptrans()`, `get.type.sojourn()`, `get.distr()` and `get.param()`
  (help page `?accessors`), so that the internal structure of the objects
  (`x$...`) no longer needs to be used.

* Sojourn time distributions declared by the user: `smmDistribution()`
  declares a distribution on {1, 2, ...} by its probability mass function,
  the number (1 or 2), names and bounds of its parameters. It is then used by
  name in `smmparametric()` and `fitsmm()`, like the built-in distributions:
  checks of the parameters, simulation (discretized distribution), numerical
  maximum likelihood estimation (with censoring, joint maximization for the
  types `"fij"` and `"fj"` censored at the end), `coef()`, `vcov()`,
  `summary()`. `smmDistribution()` without argument lists the available
  distributions. Internally, the five built-in distributions are now
  described in the same registry, which is used by all the functions of the
  package (the results for the built-in distributions only change through the
  bug fixes below).

* `anova()` methods for the fitted models (`smmfit`, `mmfit`): likelihood
  ratio tests between nested models fitted on the same sequences, with their
  AIC and BIC (for instance geometric against discrete Weibull sojourn times,
  or Markov chains of orders 1 and 2).

## New features

* `simulate()` has a new argument `sequence_size`: `simulate(x, nsim = 3,
  sequence_size = 1000)` simulates 3 sequences of length 1000, as in drimmR.
  Without it, `nsim` still gives the lengths of the sequences. An unknown
  argument is now an error.

* A single sequence can be given as a vector to `fitmm()`, `fitsmm()`,
  `logLik()`, `get.processes()` and `get.Niuj()`, instead of a list of one
  vector. The sequences read by seqinr (class `SeqFastadna`) are accepted.

* smmR and drimmR can be attached together, in any order: the methods of
  `reliability()`, `availability()`, `maintainability()` and `failureRate()`
  are declared to the generic functions of both packages, which have the same
  names (with drimmR 1.2.1 or later). R (>= 3.6.0) is required.

* Non-parametric estimation censored at the beginning (`cens.beg = TRUE`):
  Kaplan-Meier estimators for the four types of sojourn times, and for the
  types `"fi"` and `"f"` also with `cens.end = TRUE`. The types `"fij"` and
  `"fj"` censored at the beginning and at the end remain not implemented in
  the non-parametric case.

## Bug fixes

* `fitmm()`: **wrong transition matrix** when the states were not given in
  alphabetical order (for example `states = c("up", "down")`), or when they
  mix upper and lower case letters, depending on the language of the system:
  the rows and the columns were in the alphabetical order, with the names in
  the order of `states`. The log-likelihood of a Markov model on given
  sequences (`logLik()` of a model specified by `mm()`), and the initial
  distributions `"freq"` and `"prod"`, were wrong in the same case. The
  results for states in alphabetical order are unchanged. The semi-Markov
  models (`fitsmm()`) are not concerned.

* `fitmm(init.estim = "freq")` with k > 1 and several sequences: the words
  are counted in each sequence (words across two successive sequences were
  also counted).

* `fitsmm()` with two states and censoring at the end failed for a geometric
  or Poisson distribution with the type `"fij"`, and with the type `"fj"` when
  the other distribution is uniform.

* Discrete Weibull distribution (`distr = "dweibull"`): the estimation failed
  ("non-numeric argument to binary operator") when a state had no censored
  sojourn, because `DiscreteWeibull::pdweibull()` and `ddweibull()` return
  `list()` instead of `numeric(0)` for an empty argument. The package now uses
  internal wrappers that return `numeric(0)`.

* Type `"fj"` with censoring at the end (`cens.end = TRUE`, s > 2): the joint
  maximization over the transition matrix and the sojourn time parameters
  (Nelder-Mead in dimension s (s - 2) + number of parameters) could stop far
  from the maximum, so that the log-likelihood of `"fj"` could be lower than
  the one of the nested model `"f"`. The transition probabilities now start
  from their observed frequencies (instead of the uniform distribution), and
  the Nelder-Mead solution is refined by BFGS on an unconstrained
  parametrization (softmax of the rows of the transition matrix, log and logit
  of the parameters).

* Log-likelihood of the censored semi-Markov models (`logLik()`, `AIC()`,
  `BIC()`, `anova()`, `summary()`, `vcov()` and the estimation), rewritten
  in one function shared by the parametric and the non-parametric models,
  and checked against an independent computation for the four types of
  sojourn times and the four combinations of censoring:
  - a censored sojourn time observed on `L` time points contributed
    `P(X > L)` instead of `P(X >= L)` (parametric models);
  - with `cens.beg = TRUE`, the first sojourn of each sequence was counted
    twice, as a complete sojourn (`f(L)`) and as a censored one (parametric
    models);
  - types `"fij"` and `"fj"` censored at the end: the contribution of the
    last sojourn was wrong in the value returned by `logLik()` (and in the
    numerical estimation of the distributions declared by
    `smmDistribution()`).

  The parametric estimates with censoring change accordingly (for instance
  on the summers of `rouenRain`, the likelihood ratio statistic of the
  discrete Weibull against the geometric distribution is 31.84 instead of
  32.36); they are now maximum likelihood estimators.

* Uniform distribution: the estimation now takes the censored sojourn times
  into account, and without censoring the estimator of the type `"f"` is the
  longest complete sojourn time (it was the longest sojourn time, the
  unused last sojourn included).

* Non-parametric estimation (`fitsmm(distr = "nonparametric")`):
  - several sequences without censoring: the estimation was based on the
    couple Markov chain, which treats the last sojourn of each sequence as
    censored, whereas `logLik()` computes the likelihood without censoring.
    The direct (empirical) estimation is now used whatever the number of
    sequences: it is the maximum likelihood estimator, as for one sequence;
  - types `"fi"` and `"f"` censored at the end: Kaplan-Meier estimators of
    the sojourn time distributions and `N_ij / N_i` for the transition
    matrix, the maximum likelihood estimators (the couple Markov chain did
    not give them for these types).

* `availability()`: the sum over the initial states was restricted to the
  up states, so that the availability was wrong when the initial
  distribution gives a positive probability to a down state. It is now
  `A(k) = sum_{i in E} alpha_i sum_{j in U} P_ij(k)` (Barbu and Limnios,
  2008); the variance already used this formula.

* `simulate()` of a Markov chain (`mm`, `mmfit`): for the orders `k >= 3`,
  the row of the transition matrix was taken for a wrong word (the weights of
  the states of the past were permuted). The states may now have names of
  several characters, and `nsim <= k` gives sequences of length `nsim`.

* `failureRate()`: the threshold `epsilon` was also applied to `R(k)`, so
  that the BMP-failure rate was 1 (and the RG-failure rate `Inf`) when
  `R(k) < epsilon <= R(k - 1)`. As documented, the rate is now 0 only when
  `R(k - 1) < epsilon`.

* `mttf()`: the names of the values followed the order of `upstates` instead
  of the order of the states (the values were right).

* `reliability()`, `availability()`, `maintainability()` and `failureRate()`
  with `k = 0` failed; `mttf()`, `mttr()` and `maintainability()` now give a
  clear error when the subset of down states is empty (by default,
  `upstates` is the whole state space).

* `fitsmm()` with `init.estim = "limit"` (parametric models): the limit
  distribution was computed with the kernel truncated at the longest observed
  sojourn time; it is now `get.limitDistribution()` of the fitted model.

* Random numbers of `simulate()`: without `seed`, the seed was taken from the
  clock, so that `set.seed()` had no effect (and two calls within the same
  second gave the same sequences); it is now drawn from the random number
  generator of the session, so that `set.seed()` makes the simulation
  reproducible. With `seed`, the state of the random number generator of the
  session is now restored after the simulation (as `stats::simulate()`). The
  sequences simulated with a given `seed` are unchanged.

* Clearer errors: state never left in the sequences (`fitsmm()`, `fitmm()`,
  which failed with "'ptrans' is not a matrix with numeric values"), empty
  sequences, duplicated states, `cens.beg` or `cens.end` not logical,
  parameters `NA` in `smmparametric()`, `klim = NULL`.

* Documentation: the Poisson and negative binomial distributions are shifted
  by 1 (on {1, 2, ...}; the mean of a shifted Poisson sojourn time is
  `lambda + 1`); `init.estim = "freq"` gives the proportions of the sojourns
  spent in each state; `maintainability()` uses the initial distribution of
  the model as it is; the curves of the estimated indicators were shifted by
  one time unit in the vignette `Textile-Factory`.

* Non-parametric estimation censored at the end (`fitsmm()` with
  `distr = "nonparametric"`, estimation based on the couple Markov chain):
  when the longest sojourn observed in a state is censored and longer than
  all the complete sojourns in this state, the Kaplan-Meier estimator leaves
  a mass in the tail. This mass was spread over the observed lengths of the
  complete sojourns, so that the fitted model gave a probability 0 to the
  censored sojourn (log-likelihood `-Inf`) and was not a maximum likelihood
  estimator. The mass is now put at the length of the longest censored
  sojourn (Efron's convention), split between the next states as the
  complete transitions: this is a maximum likelihood estimator, and the
  log-likelihood is finite. The estimates are unchanged when no mass is lost.

* `logLik()` of a non-parametric model (`smmnonparametric` or fitted by
  `fitsmm(distr = "nonparametric")`) no longer requires that the longest
  sojourn time of the sequences be equal to the `kmax` of the model, which
  made the computation on new sequences fail most of the time. A sojourn time
  longer than the `kmax` of the model has probability 0: the log-likelihood
  is then `-Inf`, with a warning. Without censoring, an observed event of
  probability 0 under the model (initial state, transition or sojourn time)
  was ignored, so that the log-likelihood was too large; it now gives `-Inf`,
  as in the model censored at the end.

* `logLik()` of a parametric semi-Markov model or of a Markov chain, computed
  on sequences (`logLik(x, sequences = seqs)`): an observed event of
  probability 0 under the model (initial state, transition, sojourn time,
  censored sojourn time) was ignored; the log-likelihood is now `-Inf`. The
  estimation is unchanged.

## Other changes

* The native routines are only accessible by their registered symbols
  (`R_forceSymbols()`), as asked by the checks of CRAN.

* New directory `data-raw/` with the script that builds the data set
  `rouenRain` from the Météo-France file.

* README: complete title, list of the features (methods, reliability,
  `rouenRain`), links to the website and the vignettes, quickstart with
  `summary()` and `reliability()`, references with DOI.

* The website (GitLab Pages) is only published from the branch `master`.

# smmR 1.0.7

## New methods

* `print()` methods for the specified and fitted models (classes `smm`,
  `smmfit`, `mm`, `mmfit`): state space, initial distribution, transition
  matrix, sojourn time distributions and, for a fitted model, the
  log-likelihood and the number of sequences and of observations. The
  components of a model are still obtained by `x$...` (or `str(unclass(x))`).

* `summary()` methods for the fitted models (`smmfit`, `mmfit`): table of the
  estimated coefficients with their standard errors, log-likelihood, AIC and
  BIC.

* `coef()`, `vcov()` and `nobs()` methods. `coef()` returns the transition
  probabilities and the parameters of the sojourn time distributions;
  `vcov()` returns the asymptotic variance-covariance matrix of the estimators:
  multinomial for the transition probabilities of a Markov chain, inverse of
  the observed Fisher information (numerical Hessian of the log-likelihood,
  censored sojourn times included) for a parametric semi-Markov model. For a
  non-parametric semi-Markov model, the asymptotic variances remain given by
  `get.kernel(var = TRUE)` and the reliability functions.

* `logLik()` now returns an object of class `"logLik"`, with the attributes
  `df` (number of parameters, `get.Kpar()`) and `nobs` (total length of the
  sequences), so that `stats::AIC()` and `stats::BIC()` also apply to it; the
  methods `AIC()` and `BIC()` of the package are computed from it.
  Use `as.numeric(logLik(x))` to get the value alone.

## Other changes

* The sequences can be given as factors (in a list), as well as character or
  numeric vectors.

* Checks of the arguments: the conditions use `&&` and `||`, so that the
  dimensions of an argument are only checked when its type is correct. The
  check that the initial distribution (`init`, `init.estim`) sums to one
  always succeeded, as well as the check of the rows of `ptrans` in `mm()`;
  they now give an error when the sum is not one.

* The package is mirrored on GitHub (<https://github.com/nicolasv-dev/smmR>),
  where issues can be reported: the field `BugReports` points to its issues
  page, and `CONTRIBUTING.md` explains how to report a problem or propose a
  change. The former mirror (`corentin-dev/smmR`, version 1.0.4) is no longer
  updated.

* New data set `rouenRain`: daily precipitation at the station Rouen-Boos
  (Météo-France, Normandy, France) from 1995 to 2024, with an example on the
  lengths of the summer dry spells.

* `logLik()`, `AIC()` and `BIC()` of a non-parametric model censored at the end
  (`cens.end = TRUE`): the log-likelihood was `NaN` (or only the contribution
  of the initial distribution); it is now the log-likelihood of the couple
  Markov chain (state, backward recurrence time), computed from the kernel of
  the model. It is `-Inf` when the model gives a probability 0 to an observed
  sojourn time: this happens for a fitted non-parametric model when the last
  (censored) sojourn time of a sequence is longer than all the complete ones,
  since the estimated sojourn time distributions are then normalized on the
  complete sojourn times.

* Vignette `Textile-Factory`: the package is called smmR (it was still called
  SMM, the name of the previous package), and the simulated sequence is
  reproducible (`seed = 1`).

# smmR 1.0.6

## Breaking changes

* `getKernel()` and `getProcesses()` are renamed `get.kernel()` and
`get.processes()`, as the other `get.*()` functions. The old names still work
but are deprecated (see `?smmR-deprecated`).

* In the output of `get.processes()`, the list of the sojourn times is now
named `Xm` (it was `Lm`), as the sojourn times $X_n$ of the semi-Markov
theory.

* The columns of the confidence limits returned by `reliability()`,
`availability()`, `maintainability()`, `failureRate()`, `mttf()` and `mttr()`
for fitted models are now named `lwr` and `upr` (it was `lwr` and `upper`).

## Bug fixes

* The vectors computed in C++ (counting processes) were returned as one-column
matrices when the package was loaded with `devtools::load_all()` (error
"non-conformable arrays" in `fitsmm()`, issue #18): the option
`RCPP_ARMADILLO_RETURN_COLVEC_AS_VECTOR` is now set for all the source files
in `src/Makevars`.

* `simulate()`: with censoring at the beginning and at the end, the simulated
sequences could be one element longer than requested.

* `logLik()`, `AIC()` and `BIC()` failed for all the models (error "The
parameter 'sequences' should be a list of vectors"): the argument `sequences`
was not correctly extracted from `...`. It can now be given as
`sequences = ` or as the first unnamed argument; for fitted models it is
optional.

* `get.limitDistribution()` returned $\nu_j (m_j + 1) / \sum_l \nu_l (m_l + 1)$
instead of $\nu_j m_j / \sum_l \nu_l m_l$: the mean sojourn times were
shifted by 1 (the kernel is given at times $0, 1, \dots$).

* `get.processes()`, `get.Niuj()`, `fitsmm()` and `fitmm()` failed when a
sequence contained only one state (no change of state), and did not accept
sequences of class `integer`.

* `meanSojournTimes()` returns again a vector named with the states.

* `failureRate(failure.rate = "RG")`: the asymptotic variance (and so the
confidence intervals) of the RG-failure rate was the one of the BMP-failure
rate; it is now sigma_lambda^2(k) / (1 - lambda(k))^2 (delta method,
Barbu and Limnios, 2008, Corollary 5.1).

* The counting processes (used by `fitsmm()` and returned by
`get.processes()`) failed when all the observed sojourn times were equal to 1
("incompatible matrix dimensions").

## Minor improvements

* `?simulate.smm`, `?simulate.smmfit`: the length of the simulated sequences
is explained (without censoring, the last sojourn time is entirely simulated,
so that the sequences can be longer than requested; issue #17).

* Examples for `reliability()`, `availability()`, `maintainability()`,
`failureRate()`, `mttf()`, `mttr()`, `meanSojournTimes()`,
`meanRecurrenceTimes()`, `get.kernel()`, `simulate()`, `plot.smm()` and the
`is.*()` functions; non-regression tests for the bugs fixed in this version.

* Description of the models and of the notation in `?smmR-package`, recalled
at the beginning of each help page.

* The internal function `.failureRateBMP()` has no more a help page (its
content is in `?failureRate`); better description of `epsilon` and of the
confidence intervals in `?failureRate`; the system is denoted
S (calligraphic) in the help pages and the vignettes.

* The field `BugReports` is removed from DESCRIPTION (the GitHub mirror is no
longer maintained): bugs can be reported to the maintainer.

* `convolution()` returns a vector (it returned a one-column matrix).

* `get.f()` returns a vector for `type.sojourn = "f"` for parametric models,
as for nonparametric models.

* `get.Niuj()` returns an array with named dimensions.

* `get.qy()`, `get.P()` and `get.Py()` were defined twice (as generic
functions and as functions); only the functions are kept.

* New documentation of `convolution()`, `matrixConvolution()`, `get.H()`,
`get.psi()`, `get.P()`, `get.qy()`, `get.Py()`, `get.f()`,
`get.limitDistribution()`, `get.stationaryDistribution()`, `get.Kpar()`,
`get.processes()` and `get.Niuj()` (formulas, references to Barbu and
Limnios (2008), examples), and of the methods `logLik()`, `AIC()` and `BIC()`
(`?logLik.smm`).

# smmR 1.0.2.9000

## Bug fixes

* Increase the tolerance level used when checking the arguments/parameters so
that no issues are generated by the CRAN Package Check Issue Kinds "noLD".
Previously, the epsilon/tolerance was `.Machine$double.eps`, now it is 
`sqrt(.Machine$double.eps)`.

# smmR 1.0.2

## Bug fixes

* Remove a bad argument check of the transition matrix `ptrans` in the S3 
class `mm`: when the order of the Markov model is `k = 1`, we checked if all 
diagonal elements of the transition matrix `ptrans` was 0 (transition to the 
same states were impossible).

## Minor Improvements

* Add more examples in the documentation.

# smmR 1.0.1

## Minor Improvements

* Added a `NEWS.md` file to track changes to the package.

* Remove `Depends` field in DESCRIPTION file.

## Bug fixes

* For initial distribution, transition matrices and conditional sojourn time 
distributions, we allow the fact that the sum of the probabilities may not be 
equal to 1 exactly due to round-off errors (we introduce `.Machine$double.eps`).