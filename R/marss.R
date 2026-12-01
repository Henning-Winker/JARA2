#' Compare the JARA2 core with MARSS
#'
#' Fits the core of a JARA2 model (one latent trend, several relative indices) in the configuration that equals the
#' univariate random walk with drift of MARSS (Holmes et al. 2012), and fits that MARSS model to the same data:
#' \deqn{x_t = x_{t-1} + u + w_t,\ w_t \sim N(0, Q);\quad y_{it} = x_t + a_i + v_{it},\ v_{it} \sim N(0, R_i),\ a_1 = 0.}
#' The JARA2 run uses flat priors, no bias correction (so \eqn{u = \mu}), no sampling SEs (`fixed.obsE = 0`) and one
#' observation SD per index (`variance.weighting = "model"`). Both start from the same diffuse prior on the first
#' state, \eqn{N(x_1, 5^2)}, so both maximise the same marginal likelihood (the Laplace approximation of RTMB is exact
#' for this linear Gaussian model) and the estimates, log-likelihood and smoothed states should agree to numerical
#' precision. Use it to show that the state-space core is standard; what JARA2 adds is the observation model with
#' known SEs, census and multistock totals, time blocks and covariates, and the Red List decision layer.
#' @param fit a [jara2()] fit of model type `"relative"` with one component (its data are reused), or the data
#'   `I` as for [jara2()]
#' @param GL generation length for the Red List output of the JARA2 run (taken from `fit` if it is a fit)
#' @param ... further arguments to [jara2()] for the JARA2 run (e.g. `GL.cv`, `proj.r`, `ndraws`); arguments that
#'   define the MARSS configuration are fixed
#' @param maxit maximum iterations for MARSS
#' @param silent suppress messages
#' @return list of class `jr2marss`: `table` (parameter, JARA2, MARSS), `logLik` (MARSS log-likelihood at its own
#'   estimates and at the JARA2 estimates), `states` (year, JARA2, MARSS smoothed log states, centred), `max.diff`,
#'   `jara2` (the JARA2 fit in MARSS configuration, a full fit with Red List output: `plot()`, `jrplot_iucn()`, ...)
#'   and `marss` (the MARSS fit)
#' @references Holmes, E.E., Ward, E.J. and Wills, K. (2012). MARSS: multivariate autoregressive state-space models
#'   for analyzing time-series data. The R Journal 4, 11-19. doi:10.32614/RJ-2012-002
#' @examples
#' \donttest{
#' if (requireNamespace("MARSS", quietly = TRUE)) {
#'   bm <- jr2_marss(jrdat$StripedMarlin_IO_CPUE$I, GL = 4.2)
#'   bm
#'   jrplot_marss(bm)
#' }
#' }
#' @export
jr2_marss <- function(fit, GL = NULL, ..., maxit = 5000, silent = TRUE){
  if(!requireNamespace("MARSS", quietly = TRUE)) stop("jr2_marss() needs the MARSS package", call. = FALSE)
  I <- if(inherits(fit, "jara2")){
    if(fit$model.type != "relative" || length(fit$components) > 1)
      stop("jr2_marss() needs a relative model with one component", call. = FALSE)
    lg <- fit$data$long; out <- data.frame(year = fit$yr)
    for(k in seq_along(fit$indices)){ v <- rep(NA_real_, length(fit$yr)); w <- lg$i == k; v[lg$t[w]] <- lg$obs[w]
      out[[fit$indices[k]]] <- v }
    out <- out[rowSums(!is.na(out[, -1, drop = FALSE])) > 0, , drop = FALSE]
  } else fit
  flat <- jr2_priors(mu.sd = 100, sigma = c(0.1, 100), tau = c(0.1, 100), q.sd = 100)
  if(is.null(GL)) GL <- if(inherits(fit, "jara2")) fit$GL else stop("give GL (generation length)", call. = FALSE)
  f <- jara2(I, GL = GL, fixed.obsE = 0, variance.weighting = "model", priors = flat, bias.correct = FALSE,
             silent = TRUE, osa = FALSE, ...)
  P <- f$pars; nI <- length(f$indices)
  Y <- t(as.matrix(log(I[, f$indices])))
  mod <- list(B = matrix(1), U = matrix("u"), Q = matrix("q"), Z = matrix(1, nI, 1), A = "scaling",
              R = if(nI > 1) "diagonal and unequal" else matrix("r"), x0 = matrix(f$dat$x1pr[1]), V0 = matrix(25), tinitx = 1)
  m <- MARSS::MARSS(Y, model = mod, method = "BFGS", silent = silent, control = list(maxit = maxit))
  m2 <- tryCatch(MARSS::MARSS(Y, model = mod, silent = TRUE, control = list(maxit = 4*maxit)), error = function(e) NULL)
  if(!is.null(m2) && all(diag(as.matrix(stats::coef(m2, type = "matrix")$R)) >= 0) && m2$logLik > m$logLik) m <- m2
  cf <- stats::coef(m, type = "matrix")
  mode <- function(p) P$mode[grepl(p, P$parameter)]
  tab <- data.frame(parameter = c("drift u", "process SD", paste0("obs SD ", f$indices), paste0("log q ", f$indices[-1])),
                    JARA2 = c(mode("^mu"), mode("^sigma.proc"), mode("^tau"), log(mode("^q\\."))),
                    MARSS = c(cf$U[1], sqrt(cf$Q[1]), sqrt(diag(as.matrix(cf$R))), cf$A[-1, 1]))
  tab$difference <- tab$JARA2 - tab$MARSS
  modj <- mod; modj$U <- matrix(mode("^mu")); modj$Q <- matrix(mode("^sigma.proc")^2)
  modj$A <- matrix(c(0, log(mode("^q\\."))), nI, 1); modj$R <- diag(mode("^tau")^2, nI)
  mj <- MARSS::MARSS(Y, model = modj, silent = TRUE)
  lp <- f$obj$env$last.par.best; xj <- lp[names(lp) == "x"][seq_len(nrow(I))]; xm <- as.numeric(m$states)
  st <- data.frame(year = I[, 1], JARA2 = xj - mean(xj), MARSS = xm - mean(xm))
  structure(list(table = tab, logLik = c(MARSS = m$logLik, at.JARA2 = mj$logLik), states = st,
                 max.diff = c(parameters = max(abs(tab$difference)), states = max(abs(st$JARA2 - st$MARSS))),
                 jara2 = f, marss = m), class = "jr2marss")
}

#' @export
print.jr2marss <- function(x, ...){
  cat("JARA2 core vs MARSS (random walk with drift, one observation SD per index)\n")
  print(x$table, row.names = FALSE, digits = 4)
  cat(sprintf("log-likelihood: MARSS %.4f | at JARA2 estimates %.4f\n", x$logLik[1], x$logLik[2]))
  cat(sprintf("max abs. difference: parameters %.2g | smoothed log states %.2g\n", x$max.diff[1], x$max.diff[2]))
  invisible(x)
}

#' @rdname jr2_marss
#' @param x a [jr2_marss()] object
#' @export
jrplot_marss <- function(x){
  s <- x$states
  d <- rbind(data.frame(year = s$year, y = s$JARA2, model = "JARA2"), data.frame(year = s$year, y = s$MARSS, model = "MARSS"))
  ggplot2::ggplot(d, ggplot2::aes(.data$year, .data$y, colour = .data$model, linetype = .data$model)) +
    ggplot2::geom_line(linewidth = 0.9) + ggplot2::scale_colour_manual(values = c(JARA2 = "dodgerblue3", MARSS = "black"), name = NULL) +
    ggplot2::scale_linetype_manual(values = c(JARA2 = 1, MARSS = 2), name = NULL) + .sx() +
    ggplot2::labs(x = NULL, y = "Smoothed log state (centred)",
                  subtitle = sprintf("max abs. difference %.1g; log-likelihood %.3f vs %.3f", x$max.diff[2], x$logLik[2], x$logLik[1])) +
    .th() + ggplot2::theme(legend.position = c(0.15, 0.15))
}
