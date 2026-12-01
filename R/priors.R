#' Priors for JARA2
#'
#' Weak priors that keep the posterior proper (needed for NUTS) and stop the variance terms collapsing to zero at the
#' posterior mode. Lognormal priors are given as `c(median, log.sd)`.
#' @param mu.sd SD of the normal prior (mean 0) on the mean annual rate of change (log scale); JARA used 31.6
#' @param sigma lognormal prior on the process SD (JARA: gamma(0.001, 0.001) on the precision)
#' @param tau lognormal prior on the additional observation SD, where it is estimated
#' @param q.sd SD of the normal prior (mean 0) on log q of non-anchor indices
#' @param rho normal prior c(mean, sd) on the AR(1) coefficient on the logit scale of (rho + 1)/2, if it is estimated
#' @return list of class `jr2priors`
#' @examples
#' jr2_priors(sigma = c(0.1, 2))
#' @export
jr2_priors <- function(mu.sd = 10, sigma = c(0.1, 1.5), tau = c(0.1, 1.5), q.sd = 10, rho = c(0, 1), beta.sd = 1){
  structure(list(mu.sd = mu.sd, sigma = sigma, tau = tau, q.sd = q.sd, rho = rho, beta.sd = beta.sd), class = "jr2priors")
}
