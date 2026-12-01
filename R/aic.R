# Marginal likelihood, AIC and model comparison

# log prior density of the fixed effects at the mode (as in .jr2_nll), and the number of free parameters that
# inform the data likelihood (logpk only enters projections and is excluded)
.jr2_prior_k <- function(fit){
  dat <- fit$dat; obj <- fit$obj
  p <- obj$env$parList(fit$opt$par)
  lp <- sum(stats::dnorm(p$mu, 0, dat$pr.mu, log = TRUE)) +
    sum(stats::dnorm(p$logsdp, log(dat$pr.sig[1]), dat$pr.sig[2], log = TRUE)) +
    sum(stats::dnorm(p$logq, 0, dat$pr.q, log = TRUE))
  if(dat$vw == 1) lp <- lp + sum(stats::dnorm(p$logsdi, log(dat$pr.tau[1]), dat$pr.tau[2], log = TRUE))
  if(dat$rho.est == 1) lp <- lp + stats::dnorm(p$logitrho, dat$pr.rho[1], dat$pr.rho[2], log = TRUE)
  if(dat$npy > 0 && dat$useK == 1) lp <- lp + sum(stats::dnorm(p$logpk, log(dat$pkmu), dat$pkcv, log = TRUE))
  if(isTRUE(dat$ncov > 0)){
    lp <- lp + sum(stats::dnorm(p$beta, 0, dat$pr.beta, log = TRUE))
    if(any(dat$cform == 3)) lp <- lp + sum(stats::dnorm(p$lsc[dat$cform == 3], 0, 1, log = TRUE))
  }
  nm <- names(fit$opt$par)
  list(logprior = lp, k = sum(nm != "logpk"))
}

#' Log-likelihood and AIC of a JARA2 fit
#'
#' The marginal log-likelihood of the index data, with the latent states integrated out (Laplace approximation; exact
#' for the Gaussian JARA2 model), evaluated at the mode and with the prior densities of the parameters removed. The
#' first state keeps its diffuse prior, as the initial-state variance `V0` in MARSS. `df` counts the estimated
#' parameters that enter the likelihood (drift per block, process and observation SDs, catchabilities, AR(1),
#' covariate effects). [stats::AIC()] and [stats::BIC()] then work on JARA2 fits; [jr2_aic()] compares several.
#' @param object a [jara2()] fit
#' @param ... unused
#' @return object of class `logLik`
#' @export
logLik.jara2 <- function(object, ...){
  pk <- .jr2_prior_k(object)
  structure(-(object$opt$objective + pk$logprior), df = pk$k, nobs = length(object$dat$y), class = "logLik")
}

#' Compare JARA2 fits by AIC
#'
#' AIC, AICc, Akaike weights and boundary checks for fits to the same index data, e.g. different
#' `variance.weighting`, time blocks, `rho` or covariates. Fits must use the same observations and the same
#' fixed parts of the observation variance (`se`, `fixed.obsE`); otherwise their likelihoods are not comparable and
#' the function stops. Variances estimated at (near) zero are flagged: AIC is unreliable at the boundary, and
#' differences below about 2 should not be read as support for one model (Auger-Methe et al. 2021).
#' @param ... [jara2()] fits, or one named list of fits
#' @param boundary SD below which an estimated process or observation SD is flagged as at the boundary
#' @return data.frame: model, logLik, df, AIC, AICc, dAIC, weight, A2 status and change, boundary flag
#' @examples
#' data(jrdat)
#' bm <- jrdat$Bluemarlin_Atl_CPUE
#' runs <- list(equal = jara2(bm$I, bm$SE, GL = 7.3, variance.weighting = "equal", silent = TRUE),
#'              model = jara2(bm$I, bm$SE, GL = 7.3, variance.weighting = "model", silent = TRUE))
#' jr2_aic(runs)
#' @export
jr2_aic <- function(..., boundary = 1e-3){
  fits <- list(...)
  if(length(fits) == 1 && is.list(fits[[1]]) && !inherits(fits[[1]], "jara2")) fits <- fits[[1]]
  if(is.null(names(fits)) || any(names(fits) == "")) names(fits) <- paste0("run", seq_along(fits))
  y1 <- fits[[1]]$dat$y; v1 <- fits[[1]]$dat$se2 + fits[[1]]$dat$fe2
  for(f in fits[-1]) if(length(f$dat$y) != length(y1) || max(abs(f$dat$y - y1)) > 1e-8 ||
                        max(abs(f$dat$se2 + f$dat$fe2 - v1)) > 1e-10)
    stop("fits differ in their data, se or fixed.obsE: AIC is not comparable", call. = FALSE)
  out <- do.call(rbind, lapply(names(fits), function(nm){ f <- fits[[nm]]; ll <- logLik(f); k <- attr(ll, "df")
    n <- attr(ll, "nobs"); P <- f$pars
    sds <- P$mode[grepl("^sigma.proc|^tau", P$parameter)]
    a2 <- f$iucn$table[f$iucn$table$criterion == "A2", ]
    data.frame(model = nm, logLik = as.numeric(ll), df = k, AIC = -2*as.numeric(ll) + 2*k,
               AICc = -2*as.numeric(ll) + 2*k + 2*k*(k + 1)/max(n - k - 1, 1),
               A2 = if(nrow(a2)) a2$status else NA, change = if(nrow(a2)) round(a2$change, 1) else NA,
               boundary = paste(P$parameter[grepl("^sigma.proc|^tau", P$parameter)][sds < boundary], collapse = ", ")) }))
  out$dAIC <- out$AICc - min(out$AICc)
  out$weight <- exp(-out$dAIC/2)/sum(exp(-out$dAIC/2))
  out <- out[order(out$dAIC), c("model", "logLik", "df", "AIC", "AICc", "dAIC", "weight", "A2", "change", "boundary")]
  rownames(out) <- NULL
  out
}
