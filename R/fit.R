#' Fit JARA2: state-space trend model and Red List assessment
#'
#' Fits the JARA state-space model in RTMB and evaluates the change in abundance over three generation lengths (GL)
#' against the IUCN Red List criterion A thresholds. Arguments keep the names of JARA's `build_jara()` and
#' `fit_jara()`, so existing settings carry over; [jarainput2jara2()] converts a `build_jara()` object directly.
#'
#' **Model.** Log abundance of each component follows a random walk with drift,
#' \eqn{x_{k,t} = x_{k,t-1} + \mu_{k} - b\sigma^2/2 + \epsilon_{k,t}}, \eqn{\epsilon \sim N(0, \sigma^2)} (with
#' `rho`, AR(1) deviations), observed as \eqn{\log I_{it} \sim N(x_{k(i),t} + \log q_i, se_{it}^2 + fixed.obsE^2 +
#' \tau^2)}. `timeblock` gives the mean rate \eqn{\mu} a separate value after each block year. Beyond the data the
#' state is projected with the mean rate of change over the `proj.r` window, damped near a carrying capacity
#' \eqn{K = \max(N[pk.yr])/pk} with a theta-logistic term (`proj.mod`), as in JARA.
#'
#' **Estimation.** `engine = "rtmb"` finds the posterior mode (states integrated out by the Laplace approximation)
#' and draws from the multivariate normal approximation of the joint posterior of parameters and states (from the
#' joint precision matrix). `engine = "nuts"` samples the same posterior with NUTS (tmbstan). All derived quantities
#' (population trajectory, rates of change, change over 3 GL, IUCN probabilities) are computed per draw.
#'
#' **Generation length.** `GL.cv` > 0 gives the GL a lognormal distribution; each posterior draw gets its own GL, so
#' the uncertainty in GL is carried into the 3-GL window and the category probabilities. The window is at least
#' `min.yrs` (IUCN: 10 years) long.
#' @param I indices: a data.frame(year, index1, ...), `FLIndices`, a JABBA or JABBA3 input (see [jr2_data()]), a
#'   [jr2_data()] object, or a JARA `build_jara()` object
#' @param se optional data.frame of log-scale SEs (same layout as `I`)
#' @param model.type `"relative"`, `"census"` or `"mixed.trends"` (see [jr2_data()])
#' @param GL generation length (years). Default as JARA: floor((n.years - 3)/3), with a warning
#' @param GL.cv log-scale CV of the generation length (0: known)
#' @param components census only: component of each index (see [jr2_data()])
#' @param assessment,scenario labels
#' @param start.year,end.year optional subset of years
#' @param fixed.obsE fixed observation SD added to all indices (default as JABBA3: 0.1 without `se`, a floor of 0.001
#'   with `se`; JARA 1.x: 0.15 and 0.01, see `defaults`)
#' @param variance.weighting `"model"` (one additional observation SD per index; default, as JABBA3 and MARSS),
#'   `"equal"` (one for all indices; the JARA 1.x default), `"fixed"` (none: input SEs and `fixed.obsE` only), or an
#'   integer vector assigning indices to variance sets (as `sets.var` in JABBA3), e.g. `c(1, 1, 2)`
#' @param defaults `"jara2"`, or `"jara"` to use the JARA 1.x defaults for the arguments not given explicitly
#'   (`variance.weighting = "equal"`, `fixed.obsE` 0.15 without and 0.01 with `se`, `proj.r = "all"`,
#'   `window = "jara"`), to reproduce earlier JARA runs
#' @param sigma.proc.fixed `FALSE` (estimate the process SD) or a value to fix it at
#' @param sigma.proc `"shared"` process SD across components (JARA) or one per `"component"`
#' @param rho AR(1) coefficient of the process deviations: 0 (JARA), a fixed value, or `"est"`
#' @param bias.correct subtract \eqn{\sigma^2/2} from the drift so that `mu` is the rate of change of mean
#'   abundance (JARA)
#' @param timeblock optional year(s) after which the mean rate of change takes a new value
#' @param covariates optional data.frame(year, z1, ...) of covariates (e.g. environmental indices) acting on the
#'   annual rate of change: \eqn{x_t = x_{t-1} + \mu_b + \sum_j \beta_j z_{j,t-\mathrm{lag}} + e_t}. Each covariate is
#'   standardised over the data years (mean 0, SD 1), so \eqn{\mu_b} stays the mean rate and \eqn{\beta_j} is the change
#'   in the annual rate (log units) per SD of the covariate; missing years are set to the mean (0). Prior
#'   \eqn{\beta_j \sim N(0, \code{beta.sd})} ([jr2_priors()]). Projections carry no covariate effect (covariates at
#'   their mean). Forms other than linear: see `cov.form`.
#' @param cov.lag lag (years) between a covariate and the rate of change it acts on (default 0: the covariate of year t
#'   acts on the change from t-1 to t)
#' @param cov.form form of each covariate effect (recycled, or named by covariate): `"linear"` (\eqn{\beta z}),
#'   `"quadratic"` (\eqn{\beta_1 z + \beta_2 z^2}, a dome or U), `"asymptotic"` (\eqn{\beta \tanh(z e^{s})}: an effect
#'   that levels off at \eqn{\pm\beta}, with the scale \eqn{s \sim N(0, 1)} estimated) or `"cyclic"`
#'   (\eqn{\beta_1 \sin(2\pi w/P) + \beta_2 \cos(2\pi w/P)} on the raw covariate \eqn{w}, e.g. year for a cycle in time).
#'   Each effect is centred over the data years.
#' @param cov.period period \eqn{P} of each cyclic covariate (in the covariate's units; recycled or named)
#' @param proj.mod `"theta10"` (JARA default), `"logistic"`, a numeric theta, or `"none"` (no carrying capacity)
#' @param pk.prior lognormal prior c(median, log.sd) on the ratio of current (maximum) abundance to K
#' @param pk.yr years over which the maximum abundance for K is taken (default all years)
#' @param pk.i census only: median pk per component
#' @param proj.r rate of change used for projections: `"GL3"` (mean over the last 3 GL years, i.e. the years of the
#'   assessment window; default), `"all"` (mean over all years, the JARA 1.x default), `"GL1"` (last GL years), a
#'   number of recent years, or `"mean"` (the estimated mean rate of the last block). Series shorter than the window
#'   use all years.
#' @param proj.yrs number of projection years (default: 3 GL ahead, enough for the projected state and for criteria A3/A4)
#' @param proj.stoch projections with process error
#' @param priors [jr2_priors()]
#' @param engine `"rtmb"` or `"nuts"`
#' @param ndraws number of draws from the MVN approximation (`engine = "rtmb"`)
#' @param nuts list of tmbstan settings: chains, iter, warmup, seed, cores, control
#' @param credibility credible interval width
#' @param criteria IUCN criteria evaluated: `"A2"` and `"A1"` by default; `"A3"` (projected) and `"A4"` (window
#'   through the present) on request, see [jr2_iucn()]
#' @param min.yrs minimum length of the assessment window (IUCN: 10 years)
#' @param max.future maximum years into the future for A3 and A4 windows (IUCN: 100)
#' @param window length of the assessment window: `"iucn"`, exactly \eqn{\max(3 GL, min.yrs)} years, or `"jara"`,
#'   round(3 GL) - 1 years between the end points as in JARA 1.x (use it to reproduce JARA results)
#' @param smooth `"jara"`: abundance at the ends of a window is the median of the three years around it (JARA);
#'   `"none"`: the abundance of the year itself
#' @param osa compute one-step-ahead residuals
#' @param seed random seed for the draws
#' @param silent suppress messages
#' @return object of class `jara2`
#' @examples
#' data(jrdat)
#' fit <- jara2(jrdat$Yellowspot_skate$I, jrdat$Yellowspot_skate$SE, GL = 12)
#' fit
#' jrplot_iucn(fit)
#' @export
jara2 <- function(I, se = NULL, model.type = c("relative", "census", "mixed.trends"), GL = NULL, GL.cv = 0,
                  components = NULL, assessment = "Unnamed", scenario = "s1", start.year = NA, end.year = NA,
                  fixed.obsE = NULL, variance.weighting = "model", defaults = c("jara2", "jara"), sigma.proc.fixed = FALSE,
                  sigma.proc = c("shared", "component"), rho = 0, bias.correct = TRUE, timeblock = NULL,
                  covariates = NULL, cov.lag = 0, cov.form = "linear", cov.period = NULL, proj.mod = "theta10", pk.prior = c(0.25, 0.1), pk.yr = NULL, pk.i = NULL, proj.r = "GL3",
                  proj.yrs = NULL, proj.stoch = FALSE, priors = jr2_priors(), engine = c("rtmb", "nuts"),
                  ndraws = 2000, nuts = list(), credibility = 0.95, criteria = c("A2", "A1"),
                  min.yrs = 10, max.future = 100, window = c("iucn", "jara"), smooth = c("jara", "none"), osa = TRUE, seed = 1, silent = FALSE){
  defaults <- match.arg(defaults)
  if(defaults == "jara"){
    if(missing(variance.weighting)) variance.weighting <- "equal"
    if(missing(proj.r)) proj.r <- "all"
    if(missing(window)) window <- "jara"
  }
  args <- mget(names(formals(sys.function())), envir = environment())
  if(is.list(I) && !is.data.frame(I) && !is.null(I$jagsdata) && !is.null(I$data$I)){   # JARA build_jara() input
    given <- setdiff(names(match.call())[-1], "I")
    return(do.call(jara2, utils::modifyList(jarainput2jara2(I, run = FALSE), args[given])))
  }
  model.type <- match.arg(model.type); sigma.proc <- match.arg(sigma.proc); engine <- match.arg(engine)
  smooth <- match.arg(smooth); window <- match.arg(window)
  d <- if(inherits(I, "jr2data")) I else jr2_data(I, se, model.type, components, start.year = start.year, end.year = end.year)
  model.type <- d$model.type
  yrs <- d$years; n <- length(yrs); nI <- length(d$indices); nK <- length(d$components)
  if(is.null(GL)){
    GL <- floor((n - 3)/3)
    warning("GL not specified; using floor((n.years - 3)/3) = ", GL, call. = FALSE)
    if(GL < 1) stop("too few years for the default GL", call. = FALSE)
  }
  if(is.null(fixed.obsE)) fixed.obsE <- if(defaults == "jara") { if(d$SE.I) 0.01 else 0.15 } else { if(d$SE.I) 0.001 else 0.1 }
  long <- d$long
  # variance sets
  if(is.numeric(variance.weighting)){
    if(length(variance.weighting) != nI) stop("variance.weighting must have one entry per index", call. = FALSE)
    vset <- match(variance.weighting, unique(variance.weighting)); vw <- 1
  } else {
    variance.weighting <- match.arg(variance.weighting, c("equal", "model", "fixed"))
    vset <- if(variance.weighting == "model") seq_len(nI) else rep(1L, nI)
    vw <- as.numeric(variance.weighting != "fixed")
  }
  nvar <- max(vset)
  # time blocks
  tb <- sort(unique(timeblock[timeblock >= min(yrs) & timeblock < max(yrs)]))
  if(length(tb) && any(max(yrs) - tb < 3)) stop("less than 3 years after a timeblock year", call. = FALSE)
  nb <- length(tb) + 1
  rb <- as.integer(findInterval(yrs, tb, left.open = TRUE) + 1)
  # projections
  W.hi <- max(min.yrs, 3*GL*exp(3.5*GL.cv))
  npy <- if(is.null(proj.yrs)) ceiling(min(W.hi, max.future)) + 2 else max(as.integer(proj.yrs), 1)
  npy <- max(npy, ceiling(W.hi - (n - 1)) + 2)       # A2 window of a short series ends in the future (JARA)
  N <- n + npy; pyrs <- seq(min(yrs), length.out = N)
  prmode <- 0; pw1 <- 1; pw2 <- n
  if(identical(proj.r, "mean")) prmode <- 1
  else if(identical(proj.r, "all")) pw1 <- 1
  else if(identical(proj.r, "GL3")) pw1 <- max(1, n - round(3*GL))
  else if(identical(proj.r, "GL1")) pw1 <- max(1, n - round(GL))
  else pw1 <- max(1, n - round(as.numeric(proj.r)))
  if(length(tb)) pw1 <- max(pw1, match(max(tb), yrs))
  if(pw2 <= pw1) { pw1 <- 1; pw2 <- max(n, 2) }
  # covariates on the rate of change (transitions 2..n)
  cv <- .jr2_covsetup(covariates, cov.lag, cov.form, cov.period, yrs)
  ncov <- cv$ncov
  useK <- 1; theta <- 10
  if(identical(proj.mod, "none")) useK <- 0
  else if(identical(proj.mod, "theta10")) theta <- 10
  else if(identical(proj.mod, "logistic")) theta <- 1
  else theta <- as.numeric(proj.mod)
  pky <- if(is.null(pk.yr)) seq_len(n) else which(yrs %in% pk.yr)
  if(!length(pky)) stop("no pk.yr within the data years", call. = FALSE)
  pkmu <- if(!is.null(pk.i) && model.type != "relative") rep_len(pk.i, nK) else rep(pk.prior[1], nK)
  # initial values: states from the anchor-scaled observations
  lq0 <- numeric(nI)
  for(i in seq_len(nI)) if(!d$anchor[i]){
    a <- which(d$anchor & d$comp == d$comp[i])
    li <- long[long$i == i, ]; la <- long[long$i == a, ]
    ov <- intersect(li$t, la$t)
    lq0[i] <- if(length(ov)) mean(log(li$obs[match(ov, li$t)])) - mean(log(la$obs[match(ov, la$t)]))
              else mean(log(li$obs)) - mean(log(la$obs))
  }
  X0 <- t(vapply(seq_len(nK), function(k){
    w <- long$i %in% which(d$comp == k)
    z <- log(long$obs[w]) - lq0[long$i[w]]
    if(sum(w) == 1) rep(z, n) else stats::approx(long$t[w], z, xout = seq_len(n), rule = 2, ties = mean)$y
  }, numeric(n)))
  if(n == 1) X0 <- matrix(X0, nK, 1)
  sk <- if(sigma.proc == "component") seq_len(nK) else rep(1L, nK)
  rho.est <- as.numeric(identical(rho, "est"))
  rho.fix <- if(rho.est == 1) 0 else as.numeric(rho)
  dat <- list(y = log(long$obs), oi = long$i, ot = long$t, se2 = long$se^2, fe2 = fixed.obsE^2, n = n, N = N, nK = nK,
              npy = npy, comp = d$comp, vset = vset, vw = vw, bc = as.numeric(bias.correct), nb = nb, rb = rb, sk = sk,
              rho.est = rho.est, rho.fix = rho.fix, rho.on = as.numeric(rho.est == 1 || rho.fix != 0),
              x1pr = X0[, 1], prmode = prmode, pw1 = pw1, pw2 = pw2, useK = useK, theta = theta, pky = pky,
              lcst = max(log(long$obs)), pkmu = pkmu, pkcv = pk.prior[2], stoch = as.numeric(proj.stoch),
              agg = c(relative = 3, census = 1, mixed.trends = 2)[[model.type]],
              pr.mu = priors$mu.sd, pr.sig = priors$sigma, pr.tau = priors$tau, pr.q = priors$q.sd, pr.rho = priors$rho,
              Z = cv$Z, Zraw = cv$Zraw, ncov = ncov, cform = cv$cform, cper = cv$cper, bst = cv$bst,
              pr.beta = priors$beta.sd %||% 1)
  par <- list(x = as.vector(X0), mu = rep(0, nK*nb), logq = lq0, logsdp = rep(log(0.1), max(sk)),
              logsdi = rep(log(0.1), nvar), logitrho = 0, logpk = log(pkmu), u = rep(0, nK*npy),
              beta = rep(0, max(cv$nbeta, 1)), lsc = rep(0, max(ncov, 1)))
  if(!isFALSE(sigma.proc.fixed)) par$logsdp[] <- log(as.numeric(sigma.proc.fixed))
  map <- list(logq = factor(ifelse(d$anchor, NA, seq_len(nI))))
  if(!isFALSE(sigma.proc.fixed)) map$logsdp <- factor(rep(NA, max(sk)))
  if(vw == 0) map$logsdi <- factor(rep(NA, nvar))
  if(rho.est == 0) map$logitrho <- factor(NA)
  if(useK == 0) map$logpk <- factor(rep(NA, nK))
  if(!proj.stoch) map$u <- factor(rep(NA, nK*npy))
  if(ncov == 0) map$beta <- factor(NA)
  if(!any(cv$cform == 3)) map$lsc <- factor(rep(NA, max(ncov, 1)))
  else map$lsc <- factor(ifelse(cv$cform == 3, seq_len(ncov), NA))
  random <- c("x", if(proj.stoch) "u")
  f <- function(p) .jr2_nll(p, dat)
  if(!silent) message("JARA2: ", model.type, " model, ", nI, " series, ", min(yrs), "-", max(yrs), ", GL = ", round(GL, 2))
  t0 <- proc.time()[3]
  obj <- RTMB::MakeADFun(f, par, random = random, map = map, silent = TRUE)
  opt <- suppressWarnings(stats::nlminb(obj$par, obj$fn, obj$gr, control = list(iter.max = 2000, eval.max = 4000)))
  for(j in 1:3){                                   # Newton polish
    g <- as.numeric(obj$gr(opt$par)); if(max(abs(g)) < 1e-8) break
    h <- tryCatch(stats::optimHess(opt$par, obj$fn, obj$gr), error = function(e) NULL); if(is.null(h)) break
    st <- tryCatch(solve(h, g), error = function(e) NULL); if(is.null(st)) break
    np <- opt$par - st; fn <- obj$fn(np); if(is.finite(fn) && fn <= opt$objective) { opt$par <- np; opt$objective <- fn } else break
  }
  obj$fn(opt$par)
  sdr <- RTMB::sdreport(obj, opt$par, getJointPrecision = TRUE)
  conv <- list(code = opt$convergence, message = opt$message, max.grad = max(abs(obj$gr(opt$par))), pdHess = sdr$pdHess)
  conv$ok <- conv$max.grad < 1e-3 && isTRUE(conv$pdHess)   # nlminb's code 1 (false convergence) is common at a valid optimum
  if(!conv$ok) warning("convergence problem: code ", conv$code, ", max gradient ", signif(conv$max.grad, 3),
                       ", pdHess ", conv$pdHess, call. = FALSE)
  fit <- structure(list(assessment = assessment, scenario = scenario, model.type = model.type, data = d,
                        yr = yrs, pyr = pyrs, n = n, npy = npy, indices = d$indices, components = d$components,
                        GL = GL, GL.cv = GL.cv, dat = dat, obj = obj, opt = opt, sdr = sdr, convergence = conv, engine = engine,
                        settings = list(fixed.obsE = fixed.obsE, variance.weighting = variance.weighting, vset = vset,
                                        sigma.proc.fixed = sigma.proc.fixed, sigma.proc = sigma.proc, rho = rho,
                                        bias.correct = bias.correct, timeblock = tb, covariates = cv$info, cov.labels = cv$labels, cov.lag = cov.lag, proj.mod = proj.mod, theta = theta,
                                        useK = useK, pk.prior = pk.prior, pk.yr = yrs[pky], pk.i = pk.i, proj.r = proj.r,
                                        proj.window = yrs[c(pw1, pw2)], proj.stoch = proj.stoch, priors = priors,
                                        credibility = credibility, criteria = criteria, min.yrs = min.yrs,
                                        max.future = max.future, window = window, smooth = smooth),
                        args = args), class = "jara2")
  .jr2_local_seed(seed)
  pm <- if(engine == "nuts") .jr2_nuts(fit, nuts) else .jr2_mvn(fit, ndraws)
  fit$nuts <- attr(pm, "nuts")
  fit$draws <- .jr2_derive(fit, pm)
  fit$GLdraws <- if(GL.cv > 0) GL*exp(stats::rnorm(nrow(fit$draws$logN), 0, GL.cv)) else rep(GL, nrow(fit$draws$logN))
  fit <- .jr2_summarise(fit, osa = osa)
  fit$iucn <- jr2_iucn(fit, criteria = criteria)
  # JARA-style posterior summaries
  fit$posteriors <- data.frame(pop.change = fit$iucn$change[[1]], fit$rates)
  fit$pop.posterior <- stats::setNames(as.data.frame(exp(fit$draws$logN)), pyrs)
  fit$runtime <- proc.time()[3] - t0
  if(!silent) message("JARA2: done in ", round(fit$runtime, 1), " s")
  fit
}
