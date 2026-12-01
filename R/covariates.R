# Covariates on the annual rate of change

.cov_forms <- c("linear", "quadratic", "asymptotic", "cyclic")

# recycle a per-covariate setting, or match it by name
.cov_per <- function(x, nms, default){
  if(is.null(x)) return(rep(default, length(nms)))
  if(!is.null(names(x))) { out <- rep(default, length(nms)); i <- match(names(x), nms)
    if(anyNA(i)) stop("unknown covariate name(s): ", paste(names(x)[is.na(i)], collapse = ", "), call. = FALSE)
    out[i] <- x; return(out) }
  rep_len(x, length(nms))
}

.jr2_covsetup <- function(covariates, cov.lag, cov.form, cov.period, yrs){
  n <- length(yrs); n1 <- max(n - 1, 1)
  none <- list(Z = matrix(0, n1, 1), Zraw = matrix(0, n1, 1), ncov = 0, cform = 1L, cper = 1, bst = 1L, nbeta = 0, info = NULL)
  if(is.null(covariates)) return(none)
  covariates <- as.data.frame(covariates)
  if(ncol(covariates) < 2) stop("covariates must be a data.frame(year, z1, ...)", call. = FALSE)
  cy <- covariates[[1]] + cov.lag; nms <- names(covariates)[-1]
  Zr <- vapply(nms, function(v){ z <- as.numeric(covariates[[v]])[match(yrs[-1], cy)]
    if(sum(!is.na(z)) < 3) stop("covariate '", v, "' has fewer than 3 years in the data period", call. = FALSE)
    if(anyNA(z)) warning("covariate '", v, "': ", sum(is.na(z)), " missing year(s) set to the mean", call. = FALSE)
    z }, numeric(n - 1))
  Zr <- matrix(Zr, n - 1)
  mu <- colMeans(Zr, na.rm = TRUE); sdv <- apply(Zr, 2, stats::sd, na.rm = TRUE)
  if(any(!(sdv > 0))) stop("a covariate is constant over the data years", call. = FALSE)
  for(j in seq_along(nms)) Zr[is.na(Zr[, j]), j] <- mu[j]
  Z <- sweep(sweep(Zr, 2, mu), 2, sdv, "/")
  form <- .cov_per(cov.form, nms, "linear")
  bad <- !(form %in% .cov_forms)
  if(any(bad)) stop("cov.form must be one of ", paste(.cov_forms, collapse = ", "), call. = FALSE)
  per <- .cov_per(cov.period, nms, NA_real_)
  if(any(form == "cyclic" & !(per > 0) %in% TRUE)) stop("cov.period is needed for each cyclic covariate", call. = FALSE)
  per[form != "cyclic"] <- 1
  nb <- ifelse(form %in% c("quadratic", "cyclic"), 2L, 1L)
  bst <- as.integer(cumsum(c(1, nb))[seq_along(nb)])
  lab <- unlist(lapply(seq_along(nms), function(j) switch(form[j],
    linear = , asymptotic = paste0("beta.", nms[j]), quadratic = paste0("beta.", nms[j], c("", ".sq")),
    cyclic = paste0("beta.", nms[j], c(".sin", ".cos")))))
  colnames(Z) <- colnames(Zr) <- nms
  info <- data.frame(covariate = nms, form = form, period = ifelse(form == "cyclic", per, NA), mean = mu, sd = sdv)
  list(Z = Z, Zraw = Zr, ncov = length(nms), cform = match(form, .cov_forms), cper = as.numeric(per), bst = bst,
       nbeta = sum(nb), info = info, labels = lab)
}

# effect of covariate j over a grid of raw values, per draw (draws x grid); centred as in the fit
.jr2_cov_curve <- function(fit, j, grid){
  dat <- fit$dat; dr <- fit$draws; inf <- fit$settings$covariates
  zs <- (grid - inf$mean[j])/inf$sd[j]; zd <- dat$Z[, j]; wd <- dat$Zraw[, j]
  b <- dat$bst[j]; B <- dr$beta
  f1 <- function(i, z, w) switch(dat$cform[j],
    B[i, b]*z,
    B[i, b]*z + B[i, b + 1]*(z^2 - mean(zd^2)),
    { s <- exp(dr$lsc[i, match(j, which(dat$cform == 3))]); B[i, b]*tanh(z*s) - mean(B[i, b]*tanh(zd*s)) },
    { ww <- 2*pi*w/dat$cper[j]; wd2 <- 2*pi*wd/dat$cper[j]
      B[i, b]*sin(ww) + B[i, b + 1]*cos(ww) - mean(B[i, b]*sin(wd2) + B[i, b + 1]*cos(wd2)) })
  t(vapply(seq_len(nrow(B)), function(i) f1(i, zs, grid), numeric(length(grid))))
}

#' Plot covariate effects
#'
#' Estimated effect of each covariate on the annual rate of change (log units per year), with credible bands, over
#' the observed range of the covariate (rug: observed values).
#' @param fit a [jara2()] fit with `covariates`
#' @param n.grid number of grid points
#' @return a ggplot object
#' @examples
#' set.seed(11); yr <- 1976:2020
#' env <- data.frame(year = yr, SST = as.numeric(arima.sim(list(ar = 0.6), 45)))
#' x <- cumsum(c(0, -0.02 + 0.1*tanh(2*env$SST[-1]) + rnorm(44, 0, 0.05)))
#' I <- data.frame(year = yr, cpue = exp(x + rnorm(45, 0, 0.1)))
#' fit <- jara2(I, GL = 6, covariates = env, cov.form = "asymptotic", silent = TRUE)
#' jrplot_covariates(fit)
#' @export
jrplot_covariates <- function(fit, n.grid = 60){
  inf <- fit$settings$covariates
  if(is.null(inf)) stop("the fit has no covariates", call. = FALSE)
  cr <- fit$settings$credibility; dat <- fit$dat
  cur <- do.call(rbind, lapply(seq_len(nrow(inf)), function(j){
    w <- dat$Zraw[, j]
    g <- seq(min(w), max(w), length.out = max(n.grid, if(inf$form[j] == "cyclic") ceiling(12*diff(range(w))/inf$period[j]) else 0))
    q <- apply(.jr2_cov_curve(fit, j, g), 2, .qs, cr = cr)
    data.frame(covariate = paste0(inf$covariate[j], " (", inf$form[j], ")"), x = g, med = q[2, ], lci = q[1, ], uci = q[3, ])
  }))
  rug <- do.call(rbind, lapply(seq_len(nrow(inf)), function(j)
    data.frame(covariate = paste0(inf$covariate[j], " (", inf$form[j], ")"), x = dat$Zraw[, j])))
  ggplot2::ggplot(cur, ggplot2::aes(.data$x, .data$med)) +
    ggplot2::geom_hline(yintercept = 0, linetype = 2) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lci, ymax = .data$uci), fill = "dodgerblue3", alpha = 0.25) +
    ggplot2::geom_line(colour = "dodgerblue4", linewidth = 0.8) +
    ggplot2::geom_rug(data = rug, ggplot2::aes(x = .data$x), inherit.aes = FALSE, sides = "b", alpha = 0.5) +
    ggplot2::facet_wrap(~covariate, scales = "free_x") +
    ggplot2::labs(x = "Covariate value", y = "Effect on annual rate of change") + .th()
}
