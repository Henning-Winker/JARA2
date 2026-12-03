#' Generation length and maximum rate of increase from life history
#'
#' Support tool for setting `GL` and `GL.cv` in [jara2()] and `rmax` in [jr2_plausibility()]. It wraps
#' `JABBA3::jb3_leslie()`: the generation length is the mean age of spawners in the unfished population (the IUCN
#' definition of generation length), and the maximum intrinsic rate of increase is \eqn{r = \log\lambda}, the dominant
#' eigenvalue of the Leslie matrix with recruitment at the slope at the origin of the Beverton-Holt
#' stock-recruitment relationship. Reproductive output at age is either spawning biomass per recruit (weight x
#' maturity, from `lhpar` or a `wt` column) or a fecundity schedule (a `fec` column, e.g. pups per female for
#' elasmobranchs). Uncertainty in natural mortality and steepness is propagated by Monte Carlo, which gives `GL.cv`.
#' The persistence of process error expected from the generation time, \eqn{\rho = \exp(-2.2/GT)}
#' (`JABBA3::jb3_rho_gt()`), is returned for [jr2_plausibility()].
#' @param x life-history parameters as for `JABBA3::jb3_leslie()` (named vector, list or `FLPar` with `linf`, `k`,
#'   `M`, `L50`, `a`, `b`, optional `t0`, `s`, `amax`), an `FLStock`, or a data.frame with `age`, `M`, `mat` and
#'   `wt` (weight at age) or `fec` (fecundity at age)
#' @param h steepness (default from `x$s`, else 0.7)
#' @param M.cv,h.sd lognormal CV of natural mortality and SD of steepness for the Monte Carlo (0: point estimate)
#' @param nsim number of Monte Carlo draws (used when `M.cv` or `h.sd` > 0)
#' @param seed random seed
#' @param ... passed to `JABBA3::jb3_leslie()` (e.g. `sex`, `amax`, `plus_group`)
#' @return list of class `jr2lh`: `GL` (median generation length), `GL.cv` (CV of log GL), `rmax`, `rho`,
#'   `summary` (median and 95% interval of r, GL, lambda, spr0) and `draws`
#' @examples
#' lh <- c(linf = 55.7, k = 0.08, M = 0.162, L50 = 31.2, a = 0.0047, b = 3.15, s = 0.75)
#' jr2_lifehistory(lh, M.cv = 0.2, h.sd = 0.1, nsim = 200)
#' # elasmobranch with a fecundity schedule (pups per female at age)
#' bio <- data.frame(age = 0:30, M = 0.12, mat = plogis((0:30 - 12)/1.5), fec = c(0, rep(8, 30)))
#' jr2_lifehistory(bio, h = 0.4)
#' @export
jr2_lifehistory <- function(x, h = NULL, M.cv = 0, h.sd = 0, nsim = 500, seed = 1, ...){
  .jr2_local_seed(seed)
  if(is.data.frame(x) && "fec" %in% names(x)){ x$wt <- x$fec; x$fec <- NULL }
  one <- function(xx, hh) { r <- JABBA3::jb3_leslie(xx, h = hh, ...); r[c("r", "gt", "lambda", "spr0")] }
  h0 <- h %||% (if(!is.data.frame(x) && !is.null(x[["s"]])) as.numeric(x[["s"]]) else 0.7)
  if(M.cv > 0 || h.sd > 0){
    dr <- t(vapply(seq_len(nsim), function(i){
      xx <- x; m <- exp(stats::rnorm(1, -M.cv^2/2, M.cv))
      if(is.data.frame(xx)) xx$M <- xx$M*m else xx[["M"]] <- as.numeric(xx[["M"]])*m
      hh <- min(max(stats::rnorm(1, h0, h.sd), 0.21), 0.99)
      tryCatch(one(xx, hh), error = function(e) rep(NA_real_, 4))
    }, numeric(4)))
    colnames(dr) <- c("r", "gt", "lambda", "spr0"); dr <- dr[stats::complete.cases(dr), , drop = FALSE]
  } else dr <- matrix(one(x, h0), 1, dimnames = list(NULL, c("r", "gt", "lambda", "spr0")))
  q <- apply(dr, 2, stats::quantile, c(0.5, 0.025, 0.975))
  gl <- stats::median(dr[, "gt"])
  structure(list(GL = gl, GL.cv = if(nrow(dr) > 1) stats::sd(log(dr[, "gt"])) else 0, rmax = stats::median(dr[, "r"]),
                 rho = exp(-2.2/gl),
                 summary = data.frame(quantity = c("r", "GL", "lambda", "spr0"), median = q[1, ], lci = q[2, ], uci = q[3, ],
                                      row.names = NULL),
                 draws = dr), class = "jr2lh")
}

#' @export
print.jr2lh <- function(x, ...){
  cat(sprintf("Generation length %.1f years (CV %.2f); rmax %.3f per year; process-error persistence rho %.2f\n",
              x$GL, x$GL.cv, x$rmax, x$rho))
  print(x$summary, row.names = FALSE, digits = 3)
  invisible(x)
}

