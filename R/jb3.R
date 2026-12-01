# Link to JABBA3: a jara2 fit seen as a JABBA3 trend fit (jb3trend), so that the JABBA3 trend and index tools apply

#' A JARA2 fit as a JABBA3 trend fit
#'
#' Returns the [jara2()] fit as a `jb3trend` object (the class of `JABBA3::jb3_trend()`), so that the JABBA3 trend and
#' index tools apply directly: `jbplot_trend()`, `jbplot_fits()`, `jbplot_residuals()`, `jbplot_runs()`,
#' `jbplot_ppc()`, `jbplot_jointindex()`, `jbplot_q()`, `jbplot_indexcor()`, `jbplot_noise()`, `jb3_qtable()`,
#' `jb3_noise()` and `jb3_jointindex()`. The JARA2 aliases (`jrplot_fits()` etc.) call them through this function.
#' Intervals and the posterior predictive check use the JARA2 draws (MVN or NUTS).
#' @param fit a [jara2()] fit
#' @return object of class `jb3trend`
#' @examples
#' data(jrdat)
#' fit <- jara2(jrdat$Yellowspot_skate$I, jrdat$Yellowspot_skate$SE, GL = 12, silent = TRUE)
#' tr <- jr2_as_jb3trend(fit)
#' JABBA3::jb3_qtable(tr)
#' @export
jr2_as_jb3trend <- function(fit){
  stopifnot(inherits(fit, "jara2"))
  dr <- fit$draws; d <- fit$data; n <- fit$n; cr <- fit$settings$credibility; z <- stats::qnorm(1 - (1 - cr)/2)
  yrs <- fit$yr
  rel <- fit$model.type == "relative"
  st <- if(rel){
    L <- dr$logN[, seq_len(n), drop = FALSE]
    data.frame(area = "trend", year = yrs, est = exp(apply(L, 2, stats::median)), se.log = apply(L, 2, stats::sd))
  } else do.call(rbind, lapply(seq_along(fit$components), function(k){
    L <- matrix(dr$XA[, k, seq_len(n)], nrow(dr$XA))
    data.frame(area = fit$components[k], year = yrs, est = exp(apply(L, 2, stats::median)), se.log = apply(L, 2, stats::sd))
  }))
  st$lci <- st$est*exp(-z*st$se.log); st$uci <- st$est*exp(z*st$se.log)
  total <- NULL
  if(!rel){
    L <- dr$logN[, seq_len(n), drop = FALSE]
    total <- data.frame(year = yrs, est = exp(apply(L, 2, stats::median)), se.log = apply(L, 2, stats::sd))
    total$lci <- total$est*exp(-z*total$se.log); total$uci <- total$est*exp(z*total$se.log)
  }
  vw <- !identical(fit$settings$variance.weighting, "fixed")
  sdi <- if(vw) apply(dr$sdi, 2, stats::median)[fit$settings$vset] else rep(0, length(fit$indices))
  nb <- length(fit$settings$timeblock) + 1
  rmat <- matrix(apply(dr$mu, 2, stats::median), nb, length(fit$components),
                 dimnames = list(.tb_lab(yrs, fit$settings$timeblock), if(rel) "trend" else fit$components))
  structure(list(type = if(rel) "relative" else "census", run = fit$assessment, years = yrs, indices = fit$indices,
                 index = fit$index, states = st, total = total, q = exp(apply(dr$logq, 2, stats::median)),
                 sdp = stats::median(dr$sdp[, 1]), sdi = sdi, r = rmat, timeblock = fit$settings$timeblock,
                 pars = fit$pars, convergence = list(tier = if(fit$convergence$ok) "converged" else "check",
                                                     maxgrad = fit$convergence$max.grad),
                 obj = fit$obj, opt = fit$opt, sdr = fit$sdr, nuts = fit$nuts,
                 data = list(I = d$I, SE = d$se, long = d$long),
                 settings = list(fixed.obsE = fit$settings$fixed.obsE, variance.weighting = fit$settings$variance.weighting,
                                 drift = TRUE, timeblock = fit$settings$timeblock, state = "rw"),
                 draws = list(Ihat = dr$muo, sdI = dr$sdo, x = dr$logN[, seq_len(n), drop = FALSE], type = dr$type),
                 engine = fit$engine), class = "jb3trend")
}

.jb3 <- function(fit) if(inherits(fit, "jara2")) jr2_as_jb3trend(fit) else fit

#' JARA plots from JABBA3
#'
#' The index and trend plots of JARA, drawn by the JABBA3 functions on a [jara2()] fit (through [jr2_as_jb3trend()]),
#' so JARA2 and JABBA3 graphics are the same. Names follow JARA 1.x:
#' \tabular{ll}{
#'   `jrplot_trjfit()` \tab `JABBA3::jbplot_trend()`: q-scaled indices with the trend (relative); component states and total (census)\cr
#'   `jrplot_fits()` \tab `JABBA3::jbplot_fits()`: fits to each index with credible and predictive intervals\cr
#'   `jrplot_logfits()` \tab `jbplot_fits(log = TRUE)`\cr
#'   `jrplot_residuals()` \tab `JABBA3::jbplot_residuals()`: residuals by year, OSA by default\cr
#'   `jrplot_runstest()` \tab `JABBA3::jbplot_runs()`: runs tests with 3-sigma limits\cr
#'   `jrplot_PPC()` \tab `JABBA3::jbplot_ppc()`: posterior predictive check\cr
#'   `jrplot_jointindex()` \tab `JABBA3::jbplot_jointindex()`: joint index\cr
#'   `jrplot_q()` \tab `JABBA3::jbplot_q()`: catchability relative to the reference index\cr
#'   `jrplot_indexcor()` \tab `JABBA3::jbplot_indexcor()`: correlation of the log indices\cr
#'   `jrplot_noise()` \tab `JABBA3::jbplot_noise()`: observation and process noise by index\cr
#'   `jr_qtable()`, `jr_noise()` \tab `JABBA3::jb3_qtable()`, `JABBA3::jb3_noise()`
#' }
#' @param fit a [jara2()] fit
#' @param type residual type: `"osa"` (default) or `"ordinary"` (JARA's log residuals)
#' @param log plot on log scale
#' @param years `jrplot_fits()`, `jrplot_logfits()`: `"observed"` (default; years with observations) or `"all"`
#'   (the expected index with credible and predictive intervals in every model year, also before the first and after
#'   the last observation of an index)
#' @param ... passed to the JABBA3 function
#' @return a ggplot (tables for `jr_qtable()`, `jr_noise()`)
#' @name jrplots_jb3
#' @examples
#' data(jrdat)
#' fit <- jara2(jrdat$Yellowspot_skate$I, jrdat$Yellowspot_skate$SE, GL = 12, silent = TRUE)
#' jrplot_fits(fit)
#' jrplot_fits(fit, years = "all")
#' jrplot_runstest(fit)
NULL

#' @rdname jrplots_jb3
#' @export
jrplot_trjfit <- function(fit, ...){
  if(fit$model.type != "relative" && length(fit$components) != length(fit$indices)) return(jrplot_components(fit))
  JABBA3::jbplot_trend(.jb3(fit), ...)
}
#' @rdname jrplots_jb3
#' @export
jrplot_fits <- function(fit, log = FALSE, years = c("observed", "all"), ...){
  years <- match.arg(years); tr <- .jb3(fit)
  if(years == "all" && inherits(fit, "jara2")) tr$index <- .jr2_index_all(fit)
  JABBA3::jbplot_fits(tr, log = log, ...)
}

# expected index in every model year for each index, with credible and predictive intervals; observations where present
.jr2_index_all <- function(fit){
  dr <- fit$draws; d <- fit$dat; cr <- fit$settings$credibility; n <- fit$n; yrs <- fit$yr; obs <- fit$index
  a <- (1 - cr)/2
  do.call(rbind, lapply(seq_along(fit$indices), function(i){
    nm <- fit$indices[i]
    L <- matrix(dr$XA[, d$comp[i], seq_len(n)], nrow(dr$XA)) + dr$logq[, i]
    oi <- obs[obs$index == nm, ]
    s <- stats::median(oi$sd, na.rm = TRUE)                     # typical total observation SD of this index
    P <- L + matrix(stats::rnorm(length(L), 0, s), nrow(L))
    q <- apply(L, 2, stats::quantile, c(a, 0.5, 1 - a)); pp <- apply(P, 2, stats::quantile, c(a, 1 - a))
    out <- data.frame(index = nm, year = yrs, obs = NA_real_, hat = exp(q[2, ]), lci = exp(q[1, ]), uci = exp(q[3, ]),
                      sd = s, ppd_lci = exp(pp[1, ]), ppd_uci = exp(pp[2, ]), residual = NA_real_, std.residual = NA_real_,
                      osa = NA_real_, se = NA_real_)
    m <- match(oi$year, out$year); out[m, names(oi)] <- oi
    out
  }))
}
#' @rdname jrplots_jb3
#' @export
jrplot_logfits <- function(fit, years = c("observed", "all"), ...) jrplot_fits(fit, log = TRUE, years = years, ...)
#' @rdname jrplots_jb3
#' @export
jrplot_residuals <- function(fit, type = c("osa", "ordinary"), ...) JABBA3::jbplot_residuals(.jb3(fit), type = match.arg(type))
#' @rdname jrplots_jb3
#' @export
jrplot_runstest <- function(fit, type = c("osa", "ordinary"), ...) JABBA3::jbplot_runs(.jb3(fit), type = match.arg(type), ...)
#' @rdname jrplots_jb3
#' @export
jrplot_PPC <- function(fit, ...) JABBA3::jbplot_ppc(.jb3(fit), ...)
#' @rdname jrplots_jb3
#' @export
jrplot_jointindex <- function(fit, ...){
  if(fit$model.type != "relative") stop("the joint index is defined for relative models", call. = FALSE)
  JABBA3::jbplot_jointindex(.jb3(fit), ...)
}
#' @rdname jrplots_jb3
#' @export
jrplot_q <- function(fit, ...) JABBA3::jbplot_q(.jb3(fit), ...)
#' @rdname jrplots_jb3
#' @export
jrplot_indexcor <- function(fit, ...) JABBA3::jbplot_indexcor(.jb3(fit), ...)
#' @rdname jrplots_jb3
#' @export
jrplot_noise <- function(fit, ...) JABBA3::jbplot_noise(.jb3(fit), ...)
#' @rdname jrplots_jb3
#' @export
jr_qtable <- function(fit, ...) JABBA3::jb3_qtable(.jb3(fit), ...)
#' @rdname jrplots_jb3
#' @export
jr_noise <- function(fit, ...) JABBA3::jb3_noise(.jb3(fit), ...)
