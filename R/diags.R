#' Runs test and 3-sigma limits for residuals
#'
#' As JARA's `jr_runs()` (Carvalho et al. 2021): a runs test for non-random residual patterns (by default one-sided,
#' testing for positive autocorrelation), and 3-sigma control limits from the average moving range.
#' @param x residuals
#' @param mixing `"less"` (positive autocorrelation, default) or `"two.sided"`
#' @return list: `sig3lim` (lower and upper limits) and `p.runs`
#' @export
jr_runs <- function(x, mixing = c("less", "two.sided")){
  mixing <- match.arg(mixing)
  x <- x[is.finite(x)]
  mr <- abs(diff(x)); amr <- mean(mr)
  mr <- mr[mr < 3.267*amr]; amr <- mean(mr)
  sd3 <- 3*amr/1.128
  p <- 0.001
  if(length(unique(sign(x))) > 1 && length(x) > 2){
    s <- sign(x[x != 0]); n1 <- sum(s > 0); n2 <- sum(s < 0); n <- n1 + n2
    runs <- 1 + sum(s[-1] != s[-length(s)])
    mu <- 2*n1*n2/n + 1; v <- 2*n1*n2*(2*n1*n2 - n)/(n^2*(n - 1))
    z <- (runs - mu)/sqrt(v)
    p <- if(mixing == "less") stats::pnorm(z) else 2*stats::pnorm(-abs(z))
    if(!is.finite(p)) p <- 0.001
  }
  list(sig3lim = c(-sd3, sd3), p.runs = round(p, 3))
}

#' Residual diagnostics table
#'
#' Runs test p-value, 3-sigma limits and RMSE for each index.
#' @param fit a [jara2()] fit
#' @param type `"osa"` (one-step-ahead, default) or `"ordinary"` (log residuals, JARA)
#' @param mixing see [jr_runs()]
#' @return data.frame
#' @export
jr2_diags <- function(fit, type = c("osa", "ordinary"), mixing = "less"){
  type <- match.arg(type)
  f <- fit$fits; r <- if(type == "osa" && any(is.finite(f$osa))) f$osa else f$residual
  do.call(rbind, lapply(fit$indices, function(nm){
    x <- r[f$name == nm]; rt <- jr_runs(x, mixing)
    data.frame(name = nm, n = sum(is.finite(x)), runs.p = rt$p.runs, test = ifelse(rt$p.runs < 0.05, "Failed", "Passed"),
               sig3.lo = rt$sig3lim[1], sig3.hi = rt$sig3lim[2], outside = sum(abs(x) > rt$sig3lim[2], na.rm = TRUE),
               RMSE = 100*sqrt(mean(x^2, na.rm = TRUE)))
  }))
}

#' Joint index
#'
#' A joint index from a relative model, as in JARA: the state-space trend plus, for each year, the mean residual of
#' the indices observed in that year (log scale), applied to every posterior draw of the trend, so the joint index
#' carries the uncertainty of the trend. With `weights = "precision"` (default) the residuals are weighted by
#' 1/observation variance, which equals the precision-weighted mean of the q-scaled observations and reproduces the
#' hierarchical index of Conn (2010); `weights = "equal"` gives the unweighted mean residual of JARA 1.x.
#' Relative models only.
#' @param fit a [jara2()] fit
#' @param scale `"mean"` (trend and joint index scaled to the mean of the trend) or `"none"`
#' @param weights `"precision"` or `"equal"` (JARA 1.x)
#' @return data.frame(year, trend, lci, uci, index, index.lci, index.uci, log.se, n)
#' @references Conn, P.B. (2010). Hierarchical analysis of multiple noisy abundance indices. Canadian Journal of
#'   Fisheries and Aquatic Sciences 67: 108-120.
#' @export
jr2_jointindex <- function(fit, scale = c("mean", "none"), weights = c("precision", "equal")){
  scale <- match.arg(scale); weights <- match.arg(weights)
  if(fit$model.type != "relative") stop("the joint index is defined for relative models", call. = FALSE)
  f <- fit$fits; long <- fit$data$long; cr <- fit$settings$credibility
  res <- log(f$obs) - log(f$hat); w <- if(weights == "precision") 1/f$obs.err^2 else rep(1, nrow(f))
  yrs <- fit$yr; n <- length(yrs)
  mres <- rep(NA_real_, n); nobs <- integer(n); lse <- rep(NA_real_, n)
  for(t in seq_len(n)){ j <- which(f$year == yrs[t]); nobs[t] <- length(j)
    if(length(j)){ mres[t] <- sum(w[j]*res[j])/sum(w[j]); lse[t] <- sqrt(1/sum(1/f$obs.err[j]^2)) } }
  L <- fit$draws$logN[, seq_len(n), drop = FALSE]
  J <- sweep(L, 2, ifelse(is.na(mres), NA, mres), "+")
  qt <- apply(L, 2, .qs, cr = cr); qj <- apply(J, 2, .qs, cr = cr)
  out <- data.frame(year = yrs, trend = exp(qt[2, ]), lci = exp(qt[1, ]), uci = exp(qt[3, ]),
                    index = exp(qj[2, ]), index.lci = exp(qj[1, ]), index.uci = exp(qj[3, ]), log.se = lse, n = nobs)
  if(scale == "mean"){ s <- mean(out$trend); k <- c("trend", "lci", "uci", "index", "index.lci", "index.uci"); out[, k] <- out[, k]/s }
  out
}
