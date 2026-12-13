#' Log-likelihood of a Markov or semi-Markov model
#'
#' @description Methods of the generic function [stats::logLik] for the
#'   Markov and semi-Markov models of the package: models specified by the
#'   user ([mm], [smmparametric], [smmnonparametric]) and fitted models
#'   ([fitmm], [fitsmm]). The value is an object of class `"logLik"`, so that
#'   the functions [stats::AIC] and [stats::BIC] apply to it.
#'
#' @details Notation (see [smmR-package] for the complete description of the models):
#'   \eqn{\mathcal{L}}{L} is the likelihood, \eqn{K} the number of parameters of
#'   the model (see [get.Kpar]), \eqn{n} the total length of the sequences and
#'   \eqn{s = \textrm{card}(E)}{s = card(E)}.
#'
#'   The log-likelihood \eqn{\log \mathcal{L}}{log L} is computed on
#'   the sequences given in the argument `sequences`, which can be any
#'   sequences on the state space of the model (for instance new sequences,
#'   to validate a model). For a fitted model (class `mmfit` or `smmfit`),
#'   this argument is optional: by default, the value computed at the
#'   estimation, on the sequences used for the estimation, is returned.
#'
#'   The value is an object of class `"logLik"` with the attributes `df`
#'   (the number \eqn{K} of parameters) and `nobs` (the total length
#'   \eqn{n} of the sequences). The functions [stats::AIC] and [stats::BIC]
#'   therefore apply directly to a fitted model, `AIC(fit)` and `BIC(fit)`,
#'   and to any log-likelihood, `AIC(logLik(x, sequences = seqs))`. Note
#'   that `AIC(x, sequences = seqs)` is not possible: [stats::AIC] takes its
#'   further arguments as other fitted models, so that `seqs` would be taken
#'   for a model (error "no applicable method for 'logLik' applied to an
#'   object of class "list""). The
#'   information criteria are
#'   \deqn{AIC = -2 \log \mathcal{L} + 2 K, \qquad BIC = -2 \log \mathcal{L} + \log(n)\, K,}{AIC = -2 log L + 2 K,  BIC = -2 log L + log(n) K,}
#'   where \eqn{K} is the number of parameters of the model (see [get.Kpar])
#'   and \eqn{n} the total length of the sequences.
#'
#'   For the censored models (`cens.beg = TRUE` and/or `cens.end = TRUE`),
#'   the contributions of the censored sojourns are given in the Details of
#'   [fitsmm]. With censoring at the end, the log-likelihood is also the one
#'   of the Markov chain (state, backward recurrence time) (Barbu and Limnios,
#'   2008, Proposition 6.1, p. 137). For a non-parametric model censored at
#'   the end, it is `-Inf` if
#'   the model gives a probability 0 to an observed sojourn time. This cannot
#'   happen for a model fitted by [fitsmm] on the same sequences: when the
#'   longest sojourn observed in a state is censored, the estimator puts the
#'   mass left by the Kaplan-Meier estimator at its length (see [fitsmm]).
#'
#'   For a non-parametric model (censored or not), the sojourn time
#'   distributions are given on \eqn{\{1, \dots, k_{max}\}}{{1, ..., kmax}}
#'   and have the probability 0 after \eqn{k_{max}}{kmax}. The sequences may
#'   have a longest sojourn time different from the \eqn{k_{max}}{kmax} of the
#'   model. When an observed sojourn time is longer than the
#'   \eqn{k_{max}}{kmax} of the model, the likelihood is 0: the log-likelihood
#'   is `-Inf`, with a warning.
#'
#'   More generally, for all the models, the log-likelihood is `-Inf` as soon
#'   as an observed event (initial state, transition, sojourn time, censored
#'   sojourn time) has the probability 0 under the model. For a
#'   non-parametric model fitted on few sequences and evaluated on new ones,
#'   this is frequent.
#'
#' @param object An object of S3 class `mm`, `mmfit`, `smm`
#'   ([smmparametric] or [smmnonparametric]) or `smmfit`.
#' @param ... The argument `sequences`: a list of vectors representing the
#'   sequences for which the log-likelihood is computed (named
#'   `sequences = ` or given as the first unnamed argument). Required for the
#'   models specified by the user, optional for the fitted models.
#'
#' @return An object of class `"logLik"`: the value of the log-likelihood,
#'   with the attributes `df` (number of parameters) and `nobs` (total length
#'   of the sequences).
#'
#' @references
#' V. S. Barbu, N. Limnios. (2008). Semi-Markov Chains and Hidden Semi-Markov
#' Models Toward Applications - Their Use in Reliability and DNA Analysis.
#' New York: Lecture Notes in Statistics, vol. 191, Springer.
#'
#' @seealso [get.Kpar], [fitsmm], [fitmm]
#'
#' @usage
#' \method{logLik}{smmparametric}(object, ...)
#' \method{logLik}{smmnonparametric}(object, ...)
#' \method{logLik}{smmfit}(object, ...)
#' \method{logLik}{mm}(object, ...)
#' \method{logLik}{mmfit}(object, ...)
#'
#' @aliases logLik.smmfit logLik.smmparametric logLik.smmnonparametric logLik.mm logLik.mmfit
#'
#' @examples
#' states <- c("a", "c", "g", "t")
#' pij <- matrix(c(0, 0.2, 0.5, 0.3,
#'                 0.2, 0, 0.3, 0.5,
#'                 0.3, 0.5, 0, 0.2,
#'                 0.4, 0.2, 0.4, 0), ncol = 4, byrow = TRUE)
#' x <- smmparametric(states = states, init = rep(1/4, 4), ptrans = pij,
#'                    type.sojourn = "f", distr = "pois", param = c(2, NA))
#' seqs <- simulate(x, nsim = 5000, seed = 150)
#' est <- fitsmm(sequences = seqs, states = states, type.sojourn = "f",
#'               distr = "pois")
#'
#' # Fitted model: value at the estimation, and information criteria
#' logLik(est)
#' AIC(est)
#' BIC(est)
#'
#' # Model specified by the user: the sequences must be given
#' ll <- logLik(x, sequences = seqs)
#' ll
#' AIC(ll)
#'
#' # Fitted model evaluated on new sequences (validation)
#' newseqs <- simulate(x, nsim = 2000, seed = 151)
#' logLik(est, sequences = newseqs)
#'
#' @name logLik.smm
NULL
