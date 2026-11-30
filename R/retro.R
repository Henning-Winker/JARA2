#' Retrospective analysis and hindcast cross-validation
#'
#' Refits the model with the last `peels` years removed (all settings unchanged, including GL), as JARA's
#' `jara_hindcast()`. Returns the population trajectories, the IUCN tables of each peel, Mohn's rho of the population
#' trajectory and the hindcast cross-validation of one-step-ahead index predictions (MASE; Kell et al. 2021). MASE < 1
#' means the model predicts the index better than a naive random walk (last observed value).
#' @param fit a [jara2()] fit
#' @param peels number of years removed, e.g. 1:5
#' @param ndraws draws per refit (fewer than the main fit is enough)
#' @return object of class `jr2retro`
#' @examples
#' \donttest{
#' data(jrdat)
#' fit <- jara2(jrdat$Yellowspot_skate$I, jrdat$Yellowspot_skate$SE, GL = 12, silent = TRUE)
#' rt <- jr2_retro(fit, 1:5)
#' rt$rho
#' jr2plot_retro(rt)
#' }
#' @export
jr2_retro <- function(fit, peels = 1:5, ndraws = 1000){
  a <- fit$args
  last <- max(fit$yr)
  fits <- list(`0` = fit)
  for(p in peels){
    ap <- a
    ap$I <- fit$data$I[fit$data$I$year <= last - p, , drop = FALSE]
    ap$se <- if(fit$data$SE.I) fit$data$se[fit$data$se$year <= last - p, , drop = FALSE] else NULL
    ap$model.type <- fit$model.type; ap$GL <- fit$GL; ap$silent <- TRUE; ap$ndraws <- ndraws
    ap$start.year <- NA; ap$end.year <- NA
    ap$components <- fit$data$components[fit$data$comp]
    if(!is.null(a$proj.yrs)) ap$proj.yrs <- a$proj.yrs + p else ap$proj.yrs <- fit$npy + p
    ap$osa <- FALSE
    fits[[as.character(p)]] <- tryCatch(suppressWarnings(do.call(jara2, ap)), error = function(e) NULL)
  }
  ok <- !vapply(fits, is.null, TRUE)
  if(any(!ok)) warning("peels ", paste(names(fits)[!ok], collapse = ", "), " failed", call. = FALSE)
  fits <- fits[ok]
  pl <- as.numeric(names(fits))
  trj <- do.call(rbind, lapply(seq_along(fits), function(j) data.frame(peel = pl[j], fits[[j]]$trj)))
  iucn <- do.call(rbind, lapply(seq_along(fits), function(j) data.frame(peel = pl[j], fits[[j]]$iucn$table)))
  change <- do.call(rbind, lapply(seq_along(fits), function(j) data.frame(peel = pl[j], end.year = last - pl[j],
                                                                           change = fits[[j]]$iucn$change[[1]])))
  # Mohn's rho on the total population (posterior medians)
  ref <- trj[trj$peel == 0 & trj$name == "total", ]
  rr <- vapply(setdiff(pl, 0), function(p){
    tp <- trj[trj$peel == p & trj$name == "total" & trj$year == last - p, "mu"]
    tr <- ref$mu[ref$year == last - p]
    tp/tr - 1 }, 0)
  rho <- c(rho = mean(rr), stats::setNames(rr, setdiff(pl, 0)))
  # hindcast cross-validation: predict the first peeled year of each index
  hc <- NULL
  for(p in setdiff(pl, 0)){
    fp <- fits[[as.character(p)]]; yp <- last - p + 1
    obs <- fit$data$long[fit$data$long$year == yp, ]
    if(!nrow(obs)) next
    t <- yp - min(fp$pyr) + 1
    lq <- apply(fp$draws$logq, 2, stats::median)
    xk <- apply(fp$draws$XA[, , t, drop = FALSE], 2, stats::median)
    pred <- exp(xk[fp$data$comp[obs$i]] + lq[obs$i])
    prev <- vapply(seq_len(nrow(obs)), function(r){
      li <- fit$data$long[fit$data$long$i == obs$i[r] & fit$data$long$year < yp, ]
      if(nrow(li)) li$obs[which.max(li$year)] else NA }, 0)
    hc <- rbind(hc, data.frame(peel = p, name = obs$index, year = yp, obs = obs$obs, pred = pred, naive = prev))
  }
  mase <- NULL
  if(!is.null(hc)){
    hc <- hc[is.finite(hc$naive), ]
    mase <- do.call(rbind, lapply(split(hc, hc$name), function(h)
      data.frame(name = h$name[1], n = nrow(h), MASE = mean(abs(log(h$pred/h$obs)))/mean(abs(log(h$naive/h$obs))))))
    rownames(mase) <- NULL
  }
  structure(list(trj = trj, iucn = iucn, change = change, rho = rho, hindcast = hc, mase = mase, peels = pl,
                 fits = fits, last = last), class = "jr2retro")
}

#' @export
print.jr2retro <- function(x, ...){
  cat("JARA2 retrospective, peels:", paste(setdiff(x$peels, 0), collapse = ", "), "\n")
  cat("Mohn's rho (total population):", round(x$rho[1], 3), "\n\n")
  tb <- x$iucn[x$iucn$criterion == x$iucn$criterion[1], c("peel", "criterion", "end", "change", "lci", "uci", "CR", "EN", "VU", "LC", "status")]
  num <- vapply(tb, is.numeric, TRUE); tb[num] <- lapply(tb[num], round, 1); print(tb, row.names = FALSE)
  if(!is.null(x$mase)){ cat("\nHindcast cross-validation (MASE < 1 beats a naive prediction):\n"); print(x$mase, row.names = FALSE, digits = 3) }
  invisible(x)
}
