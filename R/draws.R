# Posterior draws and summaries

# draws from the MVN approximation of the joint posterior (parameters and states) at the mode
.jr2_mvn <- function(fit, ndraws){
  mode <- fit$obj$env$last.par.best
  Q <- as.matrix(fit$sdr$jointPrecision)
  p <- length(mode)
  Z <- matrix(stats::rnorm(p*ndraws), p)
  R <- tryCatch(chol((Q + t(Q))/2), error = function(e) NULL)
  D <- if(!is.null(R)) backsolve(R, Z) else {
    S <- solve(Q); e <- eigen((S + t(S))/2, symmetric = TRUE)
    e$vectors %*% (sqrt(pmax(e$values, 0))*Z)
  }
  pm <- t(mode + D); colnames(pm) <- names(mode)
  pm
}

.jr2_nuts <- function(fit, nuts){
  if(!requireNamespace("tmbstan", quietly = TRUE)) stop("engine = 'nuts' needs the tmbstan package", call. = FALSE)
  st <- utils::modifyList(list(chains = 3, iter = 2000, seed = 1, cores = 1, control = list(adapt_delta = 0.95)), nuts)
  st$warmup <- if(is.null(st$warmup)) floor(st$iter/2) else st$warmup
  obj <- fit$obj; mode <- obj$env$last.par.best
  sf <- tmbstan::tmbstan(obj, chains = st$chains, iter = st$iter, warmup = st$warmup, seed = st$seed,
                         cores = st$cores, control = st$control, laplace = FALSE, silent = TRUE, refresh = 0,
                         init = lapply(seq_len(st$chains), function(i) mode))
  pm <- as.matrix(sf); pm <- pm[, colnames(pm) != "lp__", drop = FALSE]; colnames(pm) <- names(mode)
  sm <- rstan::summary(sf)$summary
  diags <- list(max.rhat = max(sm[, "Rhat"], na.rm = TRUE), min.ess = min(sm[, "n_eff"], na.rm = TRUE),
                divergent = sum(rstan::get_divergent_iterations(sf)))
  if(diags$max.rhat > 1.01 || diags$min.ess < 100*st$chains || diags$divergent > 0)
    warning("NUTS diagnostics: max R-hat ", round(diags$max.rhat, 3), ", min ESS ", round(diags$min.ess),
            ", divergent transitions ", diags$divergent, call. = FALSE)
  attr(pm, "nuts") <- list(stanfit = sf, settings = st, diags = diags)
  pm
}

# derived quantities for each draw
.jr2_derive <- function(fit, pm){
  obj <- fit$obj
  reps <- lapply(seq_len(nrow(pm)), function(i) obj$report(pm[i, ]))
  nd <- length(reps); nK <- length(fit$components); N <- length(fit$pyr)
  XA <- array(unlist(lapply(reps, `[[`, "XA")), c(nK, N, nd))
  XA <- aperm(XA, c(3, 1, 2))
  g <- function(nm) do.call(rbind, lapply(reps, function(r) as.numeric(r[[nm]])))
  list(XA = XA, logN = g("logN"), muo = g("muo"), sdo = g("sdo"), logq = g("logq"), sdp = g("sdp"), sdi = g("sdi"),
       rp = g("rp"), logK = g("logK"), rho = g("rho"), mu = pm[, colnames(pm) == "mu", drop = FALSE],
       beta = pm[, colnames(pm) == "beta", drop = FALSE], lsc = pm[, colnames(pm) == "lsc", drop = FALSE],
       ceff = g("ceff"),
       type = if(fit$engine == "nuts") "nuts" else "mvn")
}

.qs <- function(x, cr) stats::quantile(x, c((1 - cr)/2, 0.5, 1 - (1 - cr)/2), na.rm = TRUE, names = FALSE)

.jr2_summarise <- function(fit, osa = TRUE){
  dr <- fit$draws; cr <- fit$settings$credibility; d <- fit$data
  yrs <- fit$yr; pyr <- fit$pyr; n <- fit$n; GL <- fit$GL
  est <- ifelse(pyr %in% yrs, "fit", "prj")
  # population trajectory
  qN <- apply(exp(dr$logN), 2, .qs, cr = cr)
  trj <- data.frame(assessment = fit$assessment, scenario = fit$scenario, name = "total", year = pyr, estimation = est,
                    mu = qN[2, ], lci = qN[1, ], uci = qN[3, ])
  for(k in seq_along(fit$components)){
    qk <- apply(exp(dr$XA[, k, , drop = FALSE][, 1, ]), 2, .qs, cr = cr)
    trj <- rbind(trj, data.frame(assessment = fit$assessment, scenario = fit$scenario, name = fit$components[k],
                                 year = pyr, estimation = est, mu = qk[2, ], lci = qk[1, ], uci = qk[3, ]))
  }
  if(fit$model.type == "relative") trj <- trj[trj$name == "total", ]
  fit$trj <- trj
  # index fits, posterior predictive intervals, residuals
  long <- d$long
  Ihat <- exp(dr$muo)
  qI <- apply(Ihat, 2, .qs, cr = cr)
  ppd <- exp(dr$muo + dr$sdo*matrix(stats::rnorm(length(dr$muo)), nrow(dr$muo)))
  qP <- apply(ppd, 2, .qs, cr = cr)
  rep0 <- fit$obj$report(fit$obj$env$last.par.best)
  fits <- data.frame(assessment = fit$assessment, scenario = fit$scenario, name = long$index, year = long$year,
                     obs = long$obs, se = long$se, obs.err = rep0$sdo, hat = qI[2, ], lci = qI[1, ], uci = qI[3, ],
                     lpp = qP[1, ], upp = qP[3, ], residual = log(long$obs) - log(qI[2, ]))
  fits$std.residual <- fits$residual/fits$obs.err
  fits$osa <- NA_real_
  if(osa) fits$osa <- tryCatch(RTMB::oneStepPredict(fit$obj, method = "fullGaussian", discrete = FALSE,
                                                    trace = FALSE)$residual, error = function(e) NA_real_)
  # posterior predictive check (JARA: chi-square discrepancy of observed and replicated data)
  D.obs <- sweep(dr$muo, 2, log(long$obs))^2/dr$sdo^2
  D.rep <- (log(ppd) - dr$muo)^2/dr$sdo^2
  fit$ppc <- do.call(rbind, lapply(d$indices, function(nm){
    w <- long$index == nm
    data.frame(name = nm, Dx = rowSums(D.obs[, w, drop = FALSE]), Dy = rowSums(D.rep[, w, drop = FALSE]))
  }))
  fit$fits <- fits
  # expected index in every year of each index's range
  fit$idx <- do.call(rbind, lapply(seq_along(d$indices), function(i){
    w <- long$i == i; tt <- seq(min(long$t[w]), max(long$t[w]))
    Z <- exp(dr$XA[, d$comp[i], tt, drop = FALSE][, 1, , drop = TRUE] + dr$logq[, i])
    q <- apply(matrix(Z, nrow(dr$logq)), 2, .qs, cr = cr)
    data.frame(name = d$indices[i], year = yrs[tt], hat = q[2, ], lci = q[1, ], uci = q[3, ])
  }))
  # observation table in the JABBA3 format (used by the jbplot_* index plots through jr2_as_jb3trend())
  fit$index <- data.frame(index = fits$name, year = fits$year, obs = fits$obs, hat = fits$hat, lci = fits$lci, uci = fits$uci,
                          sd = fits$obs.err, ppd_lci = fits$lpp, ppd_uci = fits$upp, residual = fits$residual,
                          std.residual = fits$std.residual, osa = fits$osa, se = fits$se)
  nobs <- nrow(fits)
  fit$stats <- data.frame(statistic = c("Nobs", "RMSE", "nll"),
                          value = c(nobs, round(100*sqrt(sum(fits$residual^2)/max(nobs - 1, 1)), 1), round(fit$opt$objective, 2)))
  # parameters
  P <- NULL
  addp <- function(nm, x, mode) P <<- rbind(P, data.frame(parameter = nm, mode = mode, median = stats::median(x),
                                                            lci = .qs(x, cr)[1], uci = .qs(x, cr)[3]))
  pmode <- fit$obj$env$last.par.best
  nb <- length(fit$settings$timeblock) + 1
  blab <- if(nb > 1) paste0(".", .tb_lab(yrs, fit$settings$timeblock)) else ""
  for(k in seq_along(fit$components)) for(b in seq_len(nb)){
    j <- (k - 1)*nb + b
    addp(paste0("mu.", if(length(fit$components) > 1) paste0(fit$components[k], ".") else "", "r", blab[b]),
         dr$mu[, j], pmode[names(pmode) == "mu"][j])
  }
  if(fit$dat$ncov > 0){
    bl <- fit$settings$cov.labels
    for(j in seq_along(bl)) addp(bl[j], dr$beta[, j], pmode[names(pmode) == "beta"][j])
    lm <- pmode[names(pmode) == "lsc"]; li <- which(fit$dat$cform == 3)
    for(i in seq_along(li)) addp(paste0("scale.", colnames(fit$dat$Z)[li[i]]), exp(dr$lsc[, i]), exp(lm[i]))
  }
  sdp <- dr$sdp; for(j in seq_len(ncol(sdp))) addp(if(ncol(sdp) > 1) paste0("sigma.proc.", fit$components[j]) else "sigma.proc",
                                                   sdp[, j], rep0$sdp[j])
  if(fit$settings$vw_on <- !identical(fit$settings$variance.weighting, "fixed")){
    sdi <- dr$sdi; for(j in seq_len(ncol(sdi))) addp(paste0("tau", if(ncol(sdi) > 1) paste0(".", j) else ""), sdi[, j], rep0$sdi[j])
  }
  if(identical(fit$settings$rho, "est")) addp("rho", dr$rho[, 1], rep0$rho)
  for(i in which(!d$anchor)) addp(paste0("q.", d$indices[i]), exp(dr$logq[, i]), exp(rep0$logq[i]))
  rownames(P) <- NULL
  fit$pars <- P
  # projected rate of change
  fit$r.prj <- data.frame(component = fit$components, t(apply(dr$rp, 2, .qs, cr = cr)))
  names(fit$r.prj)[2:4] <- c("lci", "mu", "uci"); fit$r.prj <- fit$r.prj[, c(1, 3, 2, 4)]
  # annual rates of change over the data years (all years, last 1, 2, 3 GL), in log units per year
  L <- dr$logN
  rs <- data.frame(r.All.yrs = (L[, n] - L[, 1])/(n - 1))
  for(g in 1:3){ len <- round(g*GL); if(n > len) rs[[paste0("r.", g, "GL")]] <- (L[, n] - L[, n - len])/len }
  fit$rates <- rs
  fit
}

.tb_lab <- function(yrs, tb){ b <- c(min(yrs), tb, max(yrs)); paste0(c(b[1], tb + 1), "-", b[-1]) }
