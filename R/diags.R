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
#' As JARA's joint index: for each year the precision-weighted mean of the q-scaled observations
#' (\eqn{\log I_{it} - \log q_i}, weights 1/observation variance), with its log-scale SE, next to the state-space
#' trend. Relative models only.
#' @param fit a [jara2()] fit
#' @param scale `"mean"` (joint index scaled to a mean of 1) or `"none"`
#' @return data.frame(year, trend, lci, uci, index, log.se, n)
#' @export
jr2_jointindex <- function(fit, scale = c("mean", "none")){
  scale <- match.arg(scale)
  if(fit$model.type != "relative") stop("the joint index is defined for relative models", call. = FALSE)
  f <- fit$fits; d <- fit$data; long <- d$long
  lq <- apply(fit$draws$logq, 2, stats::median)
  z <- log(long$obs) - lq[long$i]; w <- 1/f$obs.err^2
  ji <- do.call(rbind, lapply(split(seq_along(z), long$year), function(j)
    data.frame(year = long$year[j[1]], index = exp(sum(w[j]*z[j])/sum(w[j])), log.se = sqrt(1/sum(w[j])), n = length(j))))
  tr <- fit$trj[fit$trj$name == "total" & fit$trj$estimation == "fit", ]
  out <- data.frame(year = tr$year, trend = tr$mu, lci = tr$lci, uci = tr$uci)
  out <- merge(out, ji, all.x = TRUE)
  if(scale == "mean"){ s <- mean(out$trend); out[, c("trend", "lci", "uci", "index")] <- out[, c("trend", "lci", "uci", "index")]/s }
  out
}
