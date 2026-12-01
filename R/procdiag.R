#' Is the process error endogenous or exogenous?
#'
#' Diagnostics of the fitted process deviations of a one-component model, meant as a first check before trends or
#' reference points are used for advice. Process error from outside the population (exogenous, e.g. environmental
#' regimes) appears as shifts in the mean or variance of the deviations: productivity, and hence any reference point,
#' changes over time. Process error from the population's own dynamics (endogenous, e.g. density dependence that the
#' random walk ignores) depends on the state and is autocorrelated: treating it as noise overstates recovery rates and
#' understates risk. The diagnostics are computed per posterior draw:
#' \itemize{
#'   \item regimes in the mean (STARS, [jr2_stars()]), drawn as boxes of mean +- 2 SD per regime;
#'   \item lag-1 autocorrelation of the deviations, before and after removing the regime means: autocorrelation that
#'     disappears once the regimes are removed points to exogenous step changes;
#'   \item slope of the deviation on the (centred) log state of the previous year, minus the mean slope of a pure
#'     random walk of the same length (a random walk regressed on its own level gives a negative slope, the
#'     Dickey-Fuller bias): a corrected slope below zero points to compensation (endogenous). In simulations
#'     (50 years) P(< 0) exceeded 0.95 for 85% of Gompertz series (compensation 0.3) and for 20% of random walks, so
#'     treat it as a screen and confirm with a model that includes density dependence;
#'   \item ratio of the SD of the deviations in the last and first regime (a change in variability);
#'   \item correlation with each covariate in `env` (e.g. environmental indices), at lag `env.lag`.
#' }
#' The smoothed deviations of a state-space model are themselves slightly autocorrelated, and the two explanations
#' are not exclusive, so read the results as a screen, not a test.
#' @param fit a [jara2()] fit with one component
#' @param env optional data.frame(year, covariate1, ...) of covariates
#' @param env.lag lag (years) of the covariates relative to the deviations (default 0)
#' @param L,p passed to [jr2_stars()]
#' @param seed random seed for the random-walk reference of the slope
#' @return list of class `jr2procdiag`: `summary` (median, interval and probability per diagnostic), `series` (year,
#'   deviation quantiles, lagged state, regime), `regimes`, `acf` (autocorrelation by lag across draws), `stars`, `env` and the draws of each statistic
#' @examples
#' data(jrdat)
#' s <- jrdat$SmoothhoundShark
#' fit <- jara2(s$I, s$SE, GL = 13.7, silent = TRUE)
#' pd <- jr2_procdiag(fit, L = 6)
#' pd
#' jrplot_procdiag(pd)
#' @export
jr2_procdiag <- function(fit, env = NULL, env.lag = 0, L = 10, p = 0.1, seed = 1){
  .jr2_local_seed(seed)
  if(length(fit$components) > 1) stop("jr2_procdiag() needs a model with one component", call. = FALSE)
  n <- fit$n; yrs <- fit$yr[-1]; cr <- fit$settings$credibility
  dr <- fit$draws; dat <- fit$dat
  X <- matrix(dr$XA[, 1, seq_len(n)], nrow(dr$XA))
  m <- .jr2_mrate(fit, 1)
  E <- X[, 2:n, drop = FALSE] - X[, 1:(n - 1), drop = FALSE] - m
  Xl <- X[, 1:(n - 1), drop = FALSE]; Xl <- Xl - rowMeans(Xl)
  st <- jr2_stars(fit, L = L, p = p, ndraws = 0)
  reg <- findInterval(yrs, st$regimes$start)
  nr <- max(reg)
  ac1 <- function(e) { e <- e - mean(e); sum(e[-1]*e[-length(e)])/sum(e^2) }
  demean <- function(e) e - stats::ave(e, reg)
  acf.raw <- apply(E, 1, ac1)
  acf.reg <- if(nr > 1) apply(E, 1, function(e) ac1(demean(e))) else acf.raw
  slp <- function(x, e) { x <- x - mean(x); sum(x*e)/sum(x^2) }
  slope.raw <- vapply(seq_len(nrow(E)), function(i) slp(Xl[i, ], E[i, ]), 0)
  null <- vapply(seq_len(2000), function(i) {                     # Dickey-Fuller reference: depends on the length only
    e0 <- stats::rnorm(n - 1); x0 <- cumsum(c(0, e0))[seq_len(n - 1)]; slp(x0, e0) }, 0)
  slope0 <- mean(null)
  slope <- slope.raw - slope0
  P.slope <- mean(slope < 0)
  sdr <- if(nr > 1) apply(E, 1, function(e) stats::sd(e[reg == nr])/stats::sd(e[reg == 1])) else rep(NA_real_, nrow(E))
  K <- min(10, length(yrs) - 2)
  acfk <- t(apply(E, 1, function(e) { e <- e - mean(e); d <- sum(e^2)
    vapply(seq_len(K), function(k) sum(e[-(1:k)]*e[seq_len(length(e) - k)])/d, 0) }))
  qa <- apply(acfk, 2, .qs, cr = cr)
  acftab <- data.frame(lag = seq_len(K), median = qa[2, ], lci = qa[1, ], uci = qa[3, ])
  stats_l <- list(acf.raw = acf.raw, acf.regimes = acf.reg, slope.state = slope, sd.ratio = sdr)
  envtab <- NULL
  if(!is.null(env)){
    env <- as.data.frame(env); ey <- env[[1]] + env.lag
    for(v in names(env)[-1]){
      z <- env[[v]][match(yrs, ey)]; ok <- !is.na(z)
      if(sum(ok) < 5) { warning("covariate '", v, "' overlaps fewer than 5 years; skipped", call. = FALSE); next }
      stats_l[[paste0("cor.", v)]] <- apply(E[, ok, drop = FALSE], 1, function(e) stats::cor(e, z[ok]))
    }
    envtab <- env
  }
  P <- function(nm, x) switch(nm, acf.raw = , acf.regimes = mean(x > 0), slope.state = P.slope,
                               sd.ratio = mean(x > 1), mean(x > 0))
  lab <- c(acf.raw = "P(> 0)", acf.regimes = "P(> 0)", slope.state = "P(< 0)", sd.ratio = "P(> 1)")
  summ <- do.call(rbind, lapply(names(stats_l), function(nm){ x <- stats_l[[nm]]
    if(all(is.na(x))) return(NULL)
    q <- .qs(x, cr)
    data.frame(statistic = nm, median = q[2], lci = q[1], uci = q[3], P = P(nm, x),
               P.label = if(nm %in% names(lab)) lab[[nm]] else "P(> 0)") }))
  rownames(summ) <- NULL
  qe <- apply(E, 2, .qs, cr = cr)
  series <- data.frame(year = yrs, median = qe[2, ], lci = qe[1, ], uci = qe[3, ],
                       state = apply(Xl, 2, stats::median), regime = reg)
  rg <- st$regimes
  rg$sd <- vapply(seq_len(nrow(rg)), function(k) stats::sd(series$median[reg == k]), 0)
  structure(list(summary = summ, series = series, regimes = rg, acf = acftab, slope.raw = stats::median(slope.raw), slope.rw = slope0, stars = st, env = envtab, env.lag = env.lag,
                 draws = stats_l), class = "jr2procdiag")
}

#' @export
print.jr2procdiag <- function(x, ...){
  cat("Process deviation diagnostics |", nrow(x$regimes), "regime(s) in the mean (STARS)\n")
  print(x$summary, row.names = FALSE, digits = 3)
  s <- x$summary; g <- function(nm) s$P[s$statistic == nm]
  msg <- character(0)
  if(length(g("acf.raw")) && g("acf.raw") > 0.95){
    msg <- c(msg, if(nrow(x$regimes) > 1 && g("acf.regimes") < 0.95)
      "autocorrelation is explained by the regimes: points to exogenous shifts in productivity" else
      "autocorrelation remains: points to endogenous dynamics or unmodelled smooth change")
  }
  if(length(g("slope.state")) && g("slope.state") > 0.95) msg <- c(msg, "deviations decrease with state: points to compensation (endogenous)")
  if(length(g("sd.ratio")) && !is.na(g("sd.ratio")) && (g("sd.ratio") > 0.95 || g("sd.ratio") < 0.05))
    msg <- c(msg, "variability differs between the first and last regime")
  for(nm in s$statistic[grepl("^cor\\.", s$statistic)]) if(g(nm) > 0.95 || g(nm) < 0.05)
    msg <- c(msg, paste0("deviations correlate with ", sub("^cor\\.", "", nm), ": points to an exogenous driver"))
  if(length(msg)) cat(paste0("- ", msg, collapse = "\n"), "\n") else cat("No clear sign of endogenous or regime-driven process error.\n")
  invisible(x)
}

#' @rdname jr2_procdiag
#' @param x a [jr2_procdiag()] object (or a [jara2()] fit, passed to `jr2_procdiag()`)
#' @param ... passed to [jr2_procdiag()] when `x` is a fit
#' @export
jrplot_procdiag <- function(x, ...){
  if(inherits(x, "jara2")) x <- jr2_procdiag(x, ...)
  s <- x$series; rg <- x$regimes; sm <- x$summary
  lb <- function(nm, txt) { r <- sm[sm$statistic == nm, ]
    if(!nrow(r)) return(NULL); sprintf("%s %.2f (%s %.2f)", txt, r$median, r$P.label, r$P) }
  p1 <- ggplot2::ggplot(s, ggplot2::aes(.data$year, .data$median)) +
    ggplot2::geom_rect(data = rg, ggplot2::aes(xmin = .data$start - 0.5, xmax = .data$end + 0.5,
      ymin = .data$mean - 2*.data$sd, ymax = .data$mean + 2*.data$sd), inherit.aes = FALSE,
      fill = "cyan", colour = "blue", linewidth = 0.25, alpha = 0.25) +
    ggplot2::geom_segment(data = rg, ggplot2::aes(x = .data$start - 0.5, xend = .data$end + 0.5, y = .data$mean,
      yend = .data$mean), inherit.aes = FALSE, colour = "blue", linewidth = 0.8) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lci, ymax = .data$uci), fill = "grey45", alpha = 0.25) +
    ggplot2::geom_hline(yintercept = 0, linetype = 2) + ggplot2::geom_line(linewidth = 0.5) +
    ggplot2::geom_point(shape = 21, fill = "white", size = 1.5) + .sx() +
    ggplot2::labs(x = NULL, y = "Process deviation", subtitle = paste(c(lb("acf.raw", "lag-1 acf"),
      lb("acf.regimes", "after regimes"), lb("sd.ratio", "SD last/first")), collapse = " | ")) + .th()
  ci <- 1.96/sqrt(nrow(s))
  p2 <- ggplot2::ggplot(x$acf, ggplot2::aes(.data$lag, .data$median)) +
    ggplot2::geom_hline(yintercept = c(-ci, ci), linetype = 2, colour = "grey50") + ggplot2::geom_hline(yintercept = 0) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = .data$lci, ymax = .data$uci), colour = "grey55", linewidth = 2.5, alpha = 0.6) +
    ggplot2::geom_point(size = 2) + ggplot2::scale_x_continuous(breaks = x$acf$lag) +
    ggplot2::labs(x = "Lag (years)", y = "ACF of deviations") + .th()
  b <- x$slope.raw
  p3 <- ggplot2::ggplot(s, ggplot2::aes(.data$state, .data$median)) +
    ggplot2::geom_hline(yintercept = 0, linetype = 2) +
    ggplot2::geom_abline(intercept = 0, slope = b, colour = "darkred", linewidth = 0.7) +
    ggplot2::geom_point(ggplot2::aes(fill = factor(.data$regime)), shape = 21, size = 2) +
    ggplot2::scale_fill_manual(values = grDevices::hcl.colors(max(3, max(s$regime)), "Blues 3")[seq_len(max(s$regime))],
                               name = "Regime") +
    ggplot2::labs(x = "Log state, previous year (centred)", y = "Process deviation",
                  subtitle = lb("slope.state", "slope vs random walk")) + .th() + ggplot2::theme(legend.position = "none")
  pl <- list(p1, p2, p3)
  if(!is.null(x$env)){
    cs <- sm[grepl("^cor\\.", sm$statistic), ]
    if(nrow(cs)){
      cs$var <- sub("^cor\\.", "", cs$statistic)
      pl[[4]] <- ggplot2::ggplot(cs, ggplot2::aes(.data$median, .data$var)) +
        ggplot2::geom_vline(xintercept = 0, linetype = 2) +
        ggplot2::geom_errorbar(ggplot2::aes(xmin = .data$lci, xmax = .data$uci), width = 0.2, orientation = "y") +
        ggplot2::geom_point(size = 2) + ggplot2::xlim(-1, 1) +
        ggplot2::labs(x = paste0("Correlation with deviations (lag ", x$env.lag, ")"), y = NULL) + .th()
    }
  }
  if(length(pl) == 3) patchwork::wrap_plots(p1, patchwork::wrap_plots(p2, p3, ncol = 2), ncol = 1, heights = c(1.3, 1))
  else patchwork::wrap_plots(p1, patchwork::wrap_plots(pl[2:4], ncol = 3), ncol = 1, heights = c(1.3, 1))
}
