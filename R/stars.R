# STARS regime shift detection (Rodionov 2004) as modified by Szuwalski (ROregimeSHFT): after a confirmed shift the
# search restarts one regime length later; no Huber weights.

# first shift after index 'start' (1-based; 0 = none); returns i such that the new regime starts at i + L
.stars_first <- function(x, L, sig, start = 1){
  n <- length(x)
  if(start > n - L) return(0)
  for(i in seq(start, n - L)){
    w <- x[i:(i + L - 1)]; m <- mean(w); v <- stats::var(w)
    if(!is.finite(v) || v <= 0) next
    d <- sig*sqrt(2*v/L); xi <- x[i + L]
    if(xi > m + d || xi < m - d){
      up <- xi > m + d; lev <- if(up) m + d else m - d
      cnt <- min(L - 1, n - (L + i - 1)); rsi <- 0; ok <- FALSE
      for(j in seq_len(cnt)){
        z <- x[i + L + j - 1]
        rsi <- rsi + (if(up) z - lev else lev - z)/(L*sqrt(v))
        if(rsi < 0 || !is.finite(rsi)) break
        if(j == cnt) ok <- TRUE
      }
      if(ok) return(i)
    }
  }
  0
}

# all shifts: start indices of the new regimes
.stars_all <- function(x, L, sig){
  st <- integer(0); s <- .stars_first(x, L, sig, 1)
  while(s > 0){
    st <- c(st, s + L)
    nxt <- s + L - 1 + 1                                   # resume one regime length after the shift
    if(nxt + 2*L - 1 > length(x)) break
    s <- .stars_first(x, L, sig, nxt)
  }
  st
}

#' Regime shifts in the process deviations (STARS)
#'
#' Sequential t-test analysis of regime shifts (STARS; Rodionov 2004), in the version of Szuwalski et al. (search
#' resumes one regime length after a confirmed shift, no Huber weights), applied to the fitted process deviations (for
#' models with one component; the deviations of the annual rate of change from its mean) or to the annual rate of
#' change of the population total (census and mixed models). A shift in the mean of these series is a change in the
#' rate of change, so the detected shift years suggest where to set `timeblock` in [jara2()].
#'
#' STARS is run on the posterior median series, and on `ndraws` posterior draws to give the probability of a shift
#' starting in each year (`P.shift`, and within +-1 year of each detected shift, `P.shift.pm1`), which shows how firm
#' each change point is. The posterior median is smoother than the data, so the t-test on it finds shifts easily: treat
#' the suggested years as exploratory, weigh them by their support across draws and by prior knowledge (e.g. the year of
#' a management measure), and note that effects estimated for breaks chosen from the same data are overstated.
#' @param fit a [jara2()] fit (typically without `timeblock`)
#' @param L minimum regime length (cut-off length, years; default 10, at most a third of the series)
#' @param p significance level of the t-test (two-sided); ignored if `sig` is given
#' @param sig critical t value (default `qt(1 - p/2, 2L - 2)`; Szuwalski used 1.68)
#' @param ndraws number of posterior draws for `P.shift` (0 for none)
#' @param on `"procdev"` (process deviations; one-component models) or `"rate"` (annual rate of change of the total)
#' @return list of class `jr2stars`: `shifts` (start year of each new regime, suggested `timeblock` year = start - 1,
#'   P.shift of that year and P.shift.pm1 within +-1 year), `regimes` (start, end, mean, sd), `series` (year, median, lci, uci, P.shift),
#'   `timeblock` (suggested years) and the settings
#' @references Rodionov, S.N. (2004). A sequential algorithm for testing climate regime shifts. Geophysical Research
#'   Letters 31, L09204. doi:10.1029/2004GL019448
#' @examples
#' data(jrdat)
#' s <- jrdat$SmoothhoundShark
#' fit <- jara2(s$I, s$SE, GL = 13.7, silent = TRUE)
#' st <- jr2_stars(fit, L = 6)
#' st$shifts
#' jrplot_stars(st)
#' @export
jr2_stars <- function(fit, L = 10, p = 0.1, sig = NULL, ndraws = 500, on = NULL){
  if(is.null(on)) on <- if(length(fit$components) == 1) "procdev" else "rate"
  on <- match.arg(on, c("procdev", "rate"))
  n <- fit$n; yrs <- fit$yr[-1]; cr <- fit$settings$credibility
  if(on == "procdev"){
    if(length(fit$components) > 1) stop("on = 'procdev' needs a model with one component; use on = 'rate'", call. = FALSE)
    dr <- fit$draws; dat <- fit$dat
    X <- matrix(dr$XA[, 1, seq_len(n)], nrow(dr$XA)); s <- dr$sdp[, dat$sk[1]]
    m <- dr$mu[, dat$rb[2:n], drop = FALSE] - dat$bc*0.5*s^2
    E <- X[, 2:n, drop = FALSE] - X[, 1:(n - 1), drop = FALSE] - m
  } else {
    Lg <- fit$draws$logN[, seq_len(n), drop = FALSE]
    E <- Lg[, -1, drop = FALSE] - Lg[, -n, drop = FALSE]
  }
  L <- max(3, min(L, floor(length(yrs)/3)))
  if(is.null(sig)) sig <- stats::qt(1 - p/2, 2*L - 2)
  med <- apply(E, 2, stats::median)
  st <- .stars_all(med, L, sig)
  bnd <- c(1, st, length(med) + 1)
  regimes <- do.call(rbind, lapply(seq_len(length(bnd) - 1), function(k){ w <- bnd[k]:(bnd[k + 1] - 1)
    data.frame(regime = k, start = yrs[w[1]], end = yrs[max(w)], mean = mean(med[w]), sd = stats::sd(med[w])) }))
  ps <- rep(NA_real_, length(yrs))
  if(ndraws > 0){
    j <- unique(round(seq(1, nrow(E), length.out = min(ndraws, nrow(E)))))
    cnt <- numeric(length(yrs))
    for(r in j){ sr <- .stars_all(E[r, ], L, sig); if(length(sr)) cnt[sr] <- cnt[sr] + 1 }
    ps <- cnt/length(j)
  }
  q <- apply(E, 2, .qs, cr = cr)
  series <- data.frame(year = yrs, median = med, lci = q[1, ], uci = q[3, ], P.shift = ps)
  pm1 <- vapply(st, function(k) sum(ps[max(1, k - 1):min(length(ps), k + 1)]), 0)
  shifts <- data.frame(start = yrs[st], timeblock = yrs[st] - 1, P.shift = ps[st], P.shift.pm1 = pmin(pm1, 1))
  structure(list(shifts = shifts, regimes = regimes, series = series, timeblock = shifts$timeblock, L = L, sig = sig,
                 on = on, fit.timeblock = fit$settings$timeblock), class = "jr2stars")
}

#' @export
print.jr2stars <- function(x, ...){
  cat("STARS on the", if(x$on == "procdev") "process deviations" else "annual rate of change", "| minimum regime length",
      x$L, "| critical t", round(x$sig, 2), "\n")
  if(!nrow(x$shifts)) cat("No regime shift detected.\n") else {
    cat("Regimes:\n"); print(x$regimes, row.names = FALSE, digits = 3)
    cat("Suggested timeblock:", paste(x$timeblock, collapse = ", "), "\n")
    if(!all(is.na(x$shifts$P.shift))){
      cat("Support across posterior draws (P of a shift within +-1 year):",
          paste0(x$shifts$start, ": ", sprintf("%.2f", x$shifts$P.shift.pm1), collapse = "; "), "\n")
    }
    cat("Note: change points are exploratory. STARS on the posterior median (a smoothed series) finds shifts easily;\n",
        "use the support across draws and prior knowledge (e.g. management dates), and do not test the effects of\n",
        "data-selected breaks on the same data as if they had been set beforehand.\n")
  }
  invisible(x)
}

#' @rdname jr2_stars
#' @param x a [jr2_stars()] object (or a [jara2()] fit, passed to `jr2_stars()`)
#' @param ... passed to [jr2_stars()] when `x` is a fit
#' @export
jrplot_stars <- function(x, ...){
  if(inherits(x, "jara2")) x <- jr2_stars(x, ...)
  s <- x$series; rg <- x$regimes
  ylab <- if(x$on == "procdev") "Process deviation (log scale)" else "Annual rate of change (log scale)"
  p1 <- ggplot2::ggplot(s, ggplot2::aes(.data$year, .data$median)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lci, ymax = .data$uci), fill = "grey45", alpha = 0.3) +
    ggplot2::geom_hline(yintercept = 0, linetype = 2) +
    ggplot2::geom_rect(data = rg, ggplot2::aes(xmin = .data$start - 0.5, xmax = .data$end + 0.5, ymin = .data$mean - .data$sd,
                                               ymax = .data$mean + .data$sd), inherit.aes = FALSE, fill = "#0000ff", alpha = 0.15) +
    ggplot2::geom_segment(data = rg, ggplot2::aes(x = .data$start - 0.5, xend = .data$end + 0.5, y = .data$mean, yend = .data$mean),
                          inherit.aes = FALSE, colour = "blue", linewidth = 1) +
    ggplot2::geom_line(linewidth = 0.5) + ggplot2::geom_point(shape = 21, fill = "white", size = 1.5) +
    (if(nrow(x$shifts)) ggplot2::geom_vline(xintercept = x$shifts$timeblock + 0.5, colour = "darkred", linetype = 4)) +
    .sx() + ggplot2::labs(x = NULL, y = ylab, subtitle = if(nrow(x$shifts)) paste0("Suggested timeblock: ",
      paste0(x$timeblock, if(!all(is.na(x$shifts$P.shift.pm1))) sprintf(" (support %.2f)", x$shifts$P.shift.pm1) else "",
             collapse = ", ")) else "No regime shift detected") + .th()
  if(all(is.na(s$P.shift))) return(p1)
  p2 <- ggplot2::ggplot(s, ggplot2::aes(.data$year, .data$P.shift)) +
    ggplot2::geom_col(fill = "darkred", alpha = 0.7, width = 0.8) +
    ggplot2::scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) + .sx() +
    ggplot2::labs(x = "Year", y = "P(shift)") + .th()
  patchwork::wrap_plots(p1, p2, ncol = 1, heights = c(3, 1.2))
}
