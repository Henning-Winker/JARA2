#' Generation length and maximum rate of increase from life history
#'
#' Support tool for setting `GL` and `GL.cv` in [jara2()]. Both methods build a Leslie matrix by age with survival
#' \eqn{e^{-M_a}} and return the generation length as the mean age of spawners in the unfished population (the IUCN
#' definition), the maximum intrinsic rate of increase \eqn{r = \log\lambda} from the dominant eigenvalue
#' \eqn{\lambda}, and the persistence of process error \eqn{\rho = \exp(-2.2/GL)} (`JABBA3::jb3_rho_gt()`).
#'
#' `method = "steepness"` (bony fish; `JABBA3::jb3_leslie()`): reproduction is spawning biomass per recruit
#' (weight x maturity), and recruitment at low spawning biomass follows the slope at the origin of the
#' Beverton-Holt relationship, \eqn{4h/(\phi_0(1-h))}, with \eqn{\phi_0} the unfished spawning biomass per recruit
#' (SPR0). The absolute scale of weight or fecundity cancels, so steepness \eqn{h} sets \eqn{r}.
#'
#' `method = "fecundity"` (elasmobranchs and other species with known fecundity): the first row of the Leslie
#' matrix is the number of female offspring per female at age that survive their first year,
#' \eqn{S_0 \cdot s \cdot f_a m_a}, with fecundity \eqn{f_a} (e.g. pups per female per year, divided by the breeding
#' interval), maturity \eqn{m_a}, the share of females \eqn{s} and first-year survival \eqn{S_0}. No steepness is
#' needed. The implied steepness \eqn{h = \alpha\phi_0/(4 + \alpha\phi_0)}, with \eqn{\alpha = S_0 s} and
#' \eqn{\phi_0} the unfished offspring per recruit, is returned for comparison with steepness priors.
#'
#' Uncertainty in natural mortality (and steepness or first-year survival) is propagated by Monte Carlo, which gives
#' `GL.cv`.
#' @param x for `"steepness"`: life-history parameters as for `JABBA3::jb3_leslie()` (named vector, list or `FLPar`
#'   with `linf`, `k`, `M`, `L50`, `a`, `b`, optional `t0`, `s`, `amax`), an `FLStock`, or a data.frame with `age`,
#'   `M`, `mat` and `wt`; for `"fecundity"`: a data.frame with `age`, `M`, `mat` and `fec` (offspring per female per
#'   year at age)
#' @param method `"steepness"` or `"fecundity"` (default: `"fecundity"` if `x` has a `fec` column)
#' @param h steepness for `"steepness"` (default from `x$s`, else 0.7)
#' @param S0 first-year survival for `"fecundity"` (default \eqn{e^{-M_0}}, the survival of the first age)
#' @param sex.ratio share of females among offspring for `"fecundity"`
#' @param M.cv lognormal CV of natural mortality for the Monte Carlo (0: point estimate)
#' @param h.sd SD of steepness (`"steepness"`), or lognormal CV of first-year survival (`"fecundity"`)
#' @param nsim number of Monte Carlo draws (used when `M.cv` or `h.sd` > 0)
#' @param seed random seed
#' @param ... passed to `JABBA3::jb3_leslie()` (e.g. `sex`, `amax`, `plus_group`)
#' @return list of class `jr2lh`: `GL` (median generation length), `GL.cv` (SD of log GL), `rmax`, `rho`, `method`,
#'   `summary` (median and 95% interval of r, GL, lambda, SPR0 or offspring per recruit, and the implied steepness
#'   for `"fecundity"`) and `draws`
#' @references Cortés, E. (2002). Incorporating uncertainty into demographic modeling: application to shark
#'   populations and their conservation. Conservation Biology 16: 1048-1062.
#' @examples
#' # bony fish: steepness and SPR0
#' lh <- c(linf = 55.7, k = 0.08, M = 0.162, L50 = 31.2, a = 0.0047, b = 3.15, s = 0.75)
#' jr2_lifehistory(lh, M.cv = 0.2, h.sd = 0.1, nsim = 200)
#' # shark: 8 pups every second year from age 12, first-year survival 0.6
#' bio <- data.frame(age = 0:30, M = 0.12, mat = plogis((0:30 - 12)/1.5), fec = c(0, rep(8/2, 30)))
#' jr2_lifehistory(bio, S0 = 0.6, M.cv = 0.2, nsim = 200)
#' @export
jr2_lifehistory <- function(x, method = NULL, h = NULL, S0 = NULL, sex.ratio = 0.5, M.cv = 0, h.sd = 0,
                            nsim = 500, seed = 1, ...){
  .jr2_local_seed(seed)
  method <- method %||% (if(is.data.frame(x) && "fec" %in% names(x)) "fecundity" else "steepness")
  method <- match.arg(method, c("steepness", "fecundity"))
  if(method == "fecundity"){
    if(!is.data.frame(x) || !all(c("age", "M", "mat", "fec") %in% names(x)))
      stop("method = 'fecundity' needs a data.frame with age, M, mat and fec", call. = FALSE)
    plus <- !isFALSE(list(...)$plus_group)
    one <- function(M, s0) .jr2_leslie_fec(x$age, M, x$mat, x$fec, s0, sex.ratio, plus)
    S00 <- S0 %||% exp(-x$M[1])
    draw <- function(){ m <- exp(stats::rnorm(1, -M.cv^2/2, M.cv)); s0 <- min(S00*exp(stats::rnorm(1, -h.sd^2/2, h.sd)), 1)
      one(x$M*m, if(is.null(S0)) exp(-x$M[1]*m) else s0) }
    nm <- c("r", "gt", "lambda", "phi0", "h")
    dr <- if(M.cv > 0 || h.sd > 0) t(vapply(seq_len(nsim), function(i) draw(), numeric(5))) else matrix(one(x$M, S00), 1)
  } else {
    if(is.data.frame(x) && "fec" %in% names(x)){ x$wt <- x$fec; x$fec <- NULL }
    one <- function(xx, hh) { r <- JABBA3::jb3_leslie(xx, h = hh, ...); r[c("r", "gt", "lambda", "spr0")] }
    h0 <- h %||% (if(!is.data.frame(x) && !is.null(x[["s"]])) as.numeric(x[["s"]]) else 0.7)
    nm <- c("r", "gt", "lambda", "spr0")
    dr <- if(M.cv > 0 || h.sd > 0) t(vapply(seq_len(nsim), function(i){
      xx <- x; m <- exp(stats::rnorm(1, -M.cv^2/2, M.cv))
      if(is.data.frame(xx)) xx$M <- xx$M*m else xx[["M"]] <- as.numeric(xx[["M"]])*m
      hh <- min(max(stats::rnorm(1, h0, h.sd), 0.21), 0.99)
      tryCatch(one(xx, hh), error = function(e) rep(NA_real_, 4)) }, numeric(4))) else matrix(one(x, h0), 1)
  }
  colnames(dr) <- nm; dr <- dr[stats::complete.cases(dr), , drop = FALSE]
  q <- apply(dr, 2, stats::quantile, c(0.5, 0.025, 0.975))
  lab <- c(r = "r", gt = "GL", lambda = "lambda", spr0 = "SPR0", phi0 = "offspring per recruit", h = "implied steepness")
  gl <- stats::median(dr[, "gt"])
  structure(list(GL = gl, GL.cv = if(nrow(dr) > 1) stats::sd(log(dr[, "gt"])) else 0, rmax = stats::median(dr[, "r"]),
                 rho = exp(-2.2/gl), method = method,
                 summary = data.frame(quantity = unname(lab[nm]), median = q[1, ], lci = q[2, ], uci = q[3, ], row.names = NULL),
                 draws = dr), class = "jr2lh")
}

# Leslie matrix from fecundity at age (female offspring surviving the first year)
.jr2_leslie_fec <- function(age, M, mat, fec, S0, sex.ratio, plus_group = TRUE){
  n <- length(age); M <- rep_len(M, n)
  lx <- cumprod(c(1, exp(-M[-n])))
  if(plus_group) lx[n] <- lx[n]/max(1e-12, 1 - exp(-M[n]))
  b <- sex.ratio*fec*mat; phi0 <- sum(lx*b)
  L <- matrix(0, n, n); L[1, ] <- S0*b
  if(n > 1) for(a in 2:n) L[a, a - 1] <- exp(-M[a - 1])
  if(plus_group) L[n, n] <- exp(-M[n])
  lambda <- max(Re(eigen(L, only.values = TRUE)$values))
  alpha <- S0
  c(r = log(lambda), gt = sum(age*lx*b)/phi0, lambda = lambda, phi0 = phi0, h = alpha*phi0/(4 + alpha*phi0))
}

#' @export
print.jr2lh <- function(x, ...){
  cat(sprintf("Leslie matrix (%s): generation length %.1f years (CV %.2f); rmax %.3f per year; rho %.2f\n",
              x$method, x$GL, x$GL.cv, x$rmax, x$rho))
  print(x$summary, row.names = FALSE, digits = 3)
  invisible(x)
}

