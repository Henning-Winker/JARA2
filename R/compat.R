# JARA 1.x helper names on jara2 fits, so that existing analysis scripts run unchanged

#' JARA 1.x helpers for JARA2 fits
#'
#' Functions of JARA 1.x used in analysis scripts, working on [jara2()] fits:
#' - `mixed.trend()`: joint indicator of a mixed-trend fit by year, in JARA's layout (`Year`, `Obs`, `n`, `5%`, `25%`,
#'   `50%`, `75%`, `95%`, `run`); `type = "pr"` gives the proportion of components above `threshold`. Computed by
#'   [jr2_mixed()] (geometric mean, bootstrap across components). JARA 1.x labelled its outer quantiles 5% and 95% but
#'   computed 2.5% and 97.5%; here the columns are the quantiles they are named after.
#' - `dfidx()`: fitted trajectories (`$i`: `name`, `yr`, `mu`, `lci`, `uci`) and observations with their fits (`$o`)
#'   of each series, with `backcast.na` as in JARA.
#' - `jrplot_retrobias()` = [jrplot_retro()]; `jrplot_r()` = `jrplot_changes()`.
#' @param jara a [jara2()] fit
#' @param run label in the `run` column
#' @param refyr scale to the first year's median
#' @param type `"mu"` (joint indicator) or `"pr"` (proportion above `threshold`)
#' @param threshold threshold for `type = "pr"`
#' @param backcast.na optional year: before it a series enters only from its first observation (as JARA)
#' @param ... passed to [jr2_mixed()] (`mixed.trend`) or unused
#' @return data.frame (`mixed.trend`), list (`dfidx`), ggplot (plots)
#' @name jara1_compat
#' @examples
#' \donttest{
#' data(jrdat)
#' f <- jara2(jrdat$Cape_gannet$I, model.type = "mixed.trends", GL = 18.3, fixed.obsE = 0.1, silent = TRUE)
#' head(mixed.trend(f, run = "gannet"))
#' str(dfidx(f), max.level = 1)
#' }
NULL

#' @rdname jara1_compat
#' @export
mixed.trend <- function(jara, run = "joint", refyr = FALSE, type = c("mu", "pr"), threshold = 1, backcast.na = NULL, ...){
  type <- match.arg(type)
  mx <- jr2_mixed(jara, threshold = if(type == "pr") threshold else NULL, backcast.na = backcast.na, ...)
  D <- if(type == "pr") mx$prop.draws[, , 1] else mx$draws
  q <- t(apply(D, 2, stats::quantile, c(0.05, 0.25, 0.5, 0.75, 0.95), na.rm = TRUE))
  obs <- if(type == "pr") mx$prop$obs else mx$trj$obs
  out <- data.frame(Year = mx$trj$year, Obs = obs, n = mx$trj$n, q, check.names = FALSE)
  colnames(out)[4:8] <- c("5%", "25%", "50%", "75%", "95%")
  out <- out[is.finite(out$Obs), ]
  if(refyr && type == "mu"){ s <- out$`50%`[1]; out[, c("Obs", "5%", "25%", "50%", "75%", "95%")] <- out[, c("Obs", "5%", "25%", "50%", "75%", "95%")]/s }
  out$run <- run
  rownames(out) <- NULL
  out
}

#' @rdname jara1_compat
#' @export
dfidx <- function(jara, run = "obs", backcast.na = NULL, ...){
  ix <- jara$idx                                           # expected index of each series over its range
  i <- data.frame(name = ix$name, yr = ix$year, mu = ix$hat, lci = ix$lci, uci = ix$uci, run = run)
  if(jara$model.type != "relative"){                       # census / mixed: component states over all years
    tr <- jara$trj[jara$trj$name != "total" & jara$trj$estimation == "fit", ]
    i <- data.frame(name = tr$name, yr = tr$year, mu = tr$mu, lci = tr$lci, uci = tr$uci, run = run)
  }
  f <- jara$fits
  o <- data.frame(name = f$name, year = f$year, obs = f$obs, hat = f$hat, lci = f$lci, uci = f$uci, lpp = f$lpp, upp = f$upp,
                  run = run)
  if(!is.null(backcast.na)){
    first <- tapply(o$year, o$name, min)
    drop <- i$yr < backcast.na & i$yr < first[as.character(i$name)]
    i[drop, c("mu", "lci", "uci")] <- NA
  }
  list(i = i, o = o)
}

#' @rdname jara1_compat
#' @param rt a [jr2_retro()] object
#' @export
jrplot_retrobias <- function(rt, ...) jrplot_retro(rt, ...)

#' @rdname jara1_compat
#' @export
jrplot_r <- function(jara, ...) jrplot_changes(jara, ...)

#' Hindcast cross-validation plot
#'
#' Drawn by `JABBA3::jbplot_hcxval()`: for each index, the observations (open circles), the reference fit (black), and
#' the fit of each retrospective peel up to the first year it did not see, with that one-step-ahead prediction marked,
#' and the mean absolute scaled error (MASE; Kell et al. 2021) in the panel label. MASE < 1: the model predicts the
#' next year of the index better than the naive prediction (the last observed value).
#' @param rt a [jr2_retro()] object
#' @param nyears years before the hindcast horizon to show
#' @param indices optional subset of indices
#' @param ncol facet columns
#' @return a ggplot (MASE table in attribute "mase")
#' @examples
#' \donttest{
#' data(jrdat)
#' fit <- jara2(jrdat$Yellowspot_skate$I, jrdat$Yellowspot_skate$SE, GL = 12, silent = TRUE)
#' rt <- jr2_retro(fit, 1:5)
#' jrplot_hcxval(rt)
#' }
#' @export
jrplot_hcxval <- function(rt, nyears = 5, indices = NULL, ncol = NULL){
  last <- rt$last; np <- max(rt$peels); ref <- rt$fits[["0"]]
  pred <- do.call(rbind, lapply(names(rt$fits), function(pn){
    fp <- rt$fits[[pn]]; p <- as.numeric(pn); lq <- fp$draws$logq
    do.call(rbind, lapply(seq_along(fp$indices), function(i){
      yy <- seq(min(fp$yr), min(max(fp$pyr), last - p + 1)); tt <- match(yy, fp$pyr)
      Z <- fp$draws$XA[, fp$data$comp[i], tt, drop = FALSE][, 1, , drop = TRUE] + lq[, i]
      Z <- matrix(Z, nrow(lq))
      ob <- ref$data$long[ref$data$long$index == fp$indices[i], ]
      data.frame(index = fp$indices[i], year = yy, peel = p, hat = exp(apply(Z, 2, stats::median)),
                 obs = if(p == 0) ob$obs[match(yy, ob$year)] else NA_real_)
    }))
  }))
  ms <- rt$mase
  mase <- data.frame(index = ref$indices, n.eval = 0, MASE = NA_real_, MASE.adj = NA_real_)
  if(!is.null(ms)){ m <- match(ms$name, mase$index); mase$n.eval[m] <- ms$n; mase$MASE[m] <- ms$MASE; mase$MASE.adj[m] <- ms$MASE }
  hc <- list(pred = pred, terminal = last, n = np, mase = mase)
  JABBA3::jbplot_hcxval(hc, nyears = nyears, indices = indices, ncol = ncol)
}
