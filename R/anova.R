#' Likelihood ratio tests between nested fitted models
#'
#' @description Method of the generic function [stats::anova] for the fitted
#'   semi-Markov models ([fitsmm]) and Markov chains ([fitmm]): likelihood
#'   ratio tests between nested models fitted on the same sequences.
#'
#' @details The models are sorted by increasing number of parameters \eqn{K}
#'   (see [get.Kpar]). Each model is compared with the previous one: the
#'   likelihood ratio statistic is
#'   \deqn{LR = 2 (\log \mathcal{L}_2 - \log \mathcal{L}_1),}{LR = 2 (log L2 - log L1),}
#'   where \eqn{\mathcal{L}_1}{L1} and \eqn{\mathcal{L}_2}{L2} are the maximized
#'   likelihoods of the smaller and of the larger model, and its p-value is
#'   computed from the \eqn{\chi^2}{chi-squared} distribution with
#'   \eqn{K_2 - K_1}{K2 - K1} degrees of freedom.
#'
#'   This asymptotic test is only valid when the smaller model is nested in the
#'   larger one, with the parameters of the smaller model not on the boundary of
#'   the parameter space of the larger one: for instance a geometric sojourn
#'   time distribution, which is the discrete Weibull distribution with
#'   \eqn{\beta = 1}{beta = 1}, against a discrete Weibull distribution. The
#'   function checks that the models are of the same kind and were fitted on
#'   the same sequences, but it cannot check that they are nested: this is the
#'   responsibility of the user. The AIC and the BIC are also given, and can be
#'   used to compare models that are not nested.
#'
#' @param object An object of S3 class `smmfit` or `mmfit`.
#' @param ... Other fitted models of the same class as `object`, fitted on the
#'   same sequences.
#'
#' @return An object of class `"anova"` (a data frame) with, for each model,
#'   the number of parameters (`Df`), the log-likelihood (`logLik`), the AIC,
#'   the BIC and, from the second model on, the likelihood ratio statistic
#'   (`Chisq`), its number of degrees of freedom (`Df diff`) and its p-value
#'   (`Pr(>Chisq)`).
#'
#' @seealso [logLik.smm], [fitsmm], [fitmm], [stats::anova]
#'
#' @examples
#' # Summer dry spells in Rouen: geometric (Markov) against discrete Weibull
#' # lengths of the dry spells
#' state <- cut(rouenRain$rr, breaks = c(-Inf, 1, 10, Inf), right = FALSE,
#'              labels = c("D", "W", "H"))
#' summer <- format(rouenRain$date, "%m") %in% c("06", "07", "08")
#' seqrain <- split(as.character(state[summer]),
#'                  format(rouenRain$date[summer], "%Y"))
#' states <- c("D", "W", "H")
#' geometric <- fitsmm(seqrain, states, type.sojourn = "fi",
#'                     distr = c("geom", "geom", "geom"),
#'                     cens.beg = TRUE, cens.end = TRUE)
#' weibull <- fitsmm(seqrain, states, type.sojourn = "fi",
#'                   distr = c("dweibull", "geom", "geom"),
#'                   cens.beg = TRUE, cens.end = TRUE)
#' anova(geometric, weibull)
#'
#' @name anova.smmfit
#' @aliases anova.mmfit
#' @export
anova.smmfit <- function(object, ...) {
  nms <- c(deparse(substitute(object))[1],
           vapply(as.list(substitute(list(...)))[-1], function(e) deparse(e)[1], character(1)))
  .anovaFit(object, ..., cls = "smmfit", nms = nms)
}


#' @rdname anova.smmfit
#' @export
anova.mmfit <- function(object, ...) {
  nms <- c(deparse(substitute(object))[1],
           vapply(as.list(substitute(list(...)))[-1], function(e) deparse(e)[1], character(1)))
  .anovaFit(object, ..., cls = "mmfit", nms = nms)
}


.anovaFit <- function(object, ..., cls, nms) {

  models <- c(list(object), list(...))
  if (length(models) < 2) {
    stop("At least two fitted models must be given", call. = FALSE)
  }
  if (!all(vapply(models, inherits, logical(1), what = cls))) {
    stop("All the models must be fitted models of class '", cls, "'", call. = FALSE)
  }

  # Same sequences (the likelihoods are only comparable on the same data)
  sameSeq <- vapply(models[-1], function(m)
    identical(lapply(m$sequences, as.character),
              lapply(object$sequences, as.character)), logical(1))
  if (!all(sameSeq)) {
    stop("All the models must be fitted on the same sequences", call. = FALSE)
  }

  # Same censoring for the semi-Markov models
  if (cls == "smmfit") {
    cens <- vapply(models, function(m) paste(m$cens.beg, m$cens.end), character(1))
    if (length(unique(cens)) > 1) {
      stop("All the models must have the same censoring ('cens.beg' and 'cens.end')", call. = FALSE)
    }
  }

  # Names of the models, as given in the call
  if (length(nms) != length(models) || anyDuplicated(nms)) {
    nms <- paste("Model", seq_along(models))
  }

  ll <- lapply(models, logLik)
  K <- vapply(ll, function(l) attr(l, "df"), numeric(1))
  o <- order(K)
  ll <- ll[o]; K <- K[o]; nms <- nms[o]
  value <- vapply(ll, as.numeric, numeric(1))

  chisq <- c(NA, 2 * diff(value))
  dfdiff <- c(NA, diff(K))
  p <- ifelse(is.na(dfdiff) | dfdiff <= 0, NA,
              stats::pchisq(chisq, df = dfdiff, lower.tail = FALSE))

  tab <- data.frame(Df = K, logLik = value,
                    AIC = vapply(ll, stats::AIC, numeric(1)),
                    BIC = vapply(ll, stats::BIC, numeric(1)),
                    Chisq = chisq, `Df diff` = dfdiff, `Pr(>Chisq)` = p,
                    row.names = nms, check.names = FALSE)

  structure(tab,
            heading = c("Likelihood ratio tests of nested models\n",
                        paste0("Models sorted by number of parameters; ",
                               "each model is compared with the previous one\n")),
            class = c("anova", "data.frame"))
}
