data(jrdat)

fit_skate <- function(...) jara2(jrdat$Yellowspot_skate$I, jrdat$Yellowspot_skate$SE, GL = 12, ndraws = 500,
                                 silent = TRUE, ...)

test_that("relative model fits and returns IUCN outputs", {
  f <- fit_skate()
  expect_s3_class(f, "jara2")
  expect_true(f$convergence$ok)
  expect_equal(f$iucn$table$criterion, c("A2", "A1"))
  expect_equal(jr2_iucn(f, c("A2", "A3", "A4"))$table$criterion, c("A2", "A3", "A4"))
  p <- f$iucn$table[1, c("CR", "EN", "VU", "LC")]
  expect_equal(sum(p), 100, tolerance = 1e-8)
  expect_equal(nrow(f$posteriors), 500)
  expect_true(all(c("pop.change", "r.All.yrs", "r.1GL", "r.2GL") %in% names(f$posteriors)))
  expect_equal(sum(!f$data$anchor), sum(grepl("^q\\.", f$pars$parameter)))
})

test_that("census model sums components", {
  d <- jrdat$Afr_penguin
  f <- jara2(d$I, model.type = "census", GL = 9.9, fixed.obsE = 0.1, ndraws = 300, silent = TRUE)
  expect_true(f$convergence$ok)
  tot <- f$trj[f$trj$name == "total", "mu"]
  expect_equal(length(tot), length(f$pyr))
  # the posterior median of the total equals the median of the summed draws
  expect_equal(tot[1], stats::median(rowSums(exp(f$draws$XA[, , 1]))))
})

test_that("assign_iucn and thresholds follow JARA", {
  expect_equal(assign_iucn(c(-95, -80, -79, -50, -30, -29, 10)), c("CR", "CR", "EN", "EN", "VU", "LC", "LC"))
  expect_equal(assign_iucn(c(-90, -70, -50, -49), "A1"), c("CR", "EN", "VU", "LC"))
  expect_equal(names(iucn_thresholds("A2", NT = TRUE)), c("CR", "EN", "VU", "NT"))
})

test_that("GL uncertainty widens the change distribution, not its centre", {
  f0 <- fit_skate(seed = 2)
  f1 <- fit_skate(seed = 2, GL.cv = 0.3)
  a0 <- f0$iucn$table[1, ]; a1 <- f1$iucn$table[1, ]
  expect_gt(a1$uci - a1$lci, a0$uci - a0$lci - 1)
  expect_equal(a1$GL, 12, tolerance = 0.1)
})

test_that("timeblock, AR(1) and options run", {
  f <- fit_skate(timeblock = 2005)
  expect_equal(sum(grepl("^mu", f$pars$parameter)), 2)
  f3b <- fit_skate(timeblock = c(2000, 2010))
  tb <- jr2_timeblock(f3b)
  expect_equal(nrow(tb), 3)
  expect_true(all(tb$P.increase >= 0 & tb$P.increase <= 1))
  expect_s3_class(jrplot_timeblock(f3b), "ggplot"); expect_s3_class(jrplot_rate(f3b), "ggplot")
  stz <- jr2_stars(fit_skate(), L = 5, ndraws = 50)
  expect_s3_class(stz, "jr2stars")
  expect_true(all(stz$series$P.shift >= 0 & stz$series$P.shift <= 1))
  expect_true(inherits(jrplot_stars(stz), "ggplot") || inherits(jrplot_stars(stz), "patchwork"))
  ef <- jr2_tbeffect(f3b)
  expect_equal(ef$break.year, c(2000, 2010))
  expect_s3_class(jrplot_tbeffect(f3b), "ggplot")
  f2 <- fit_skate(rho = "est", variance.weighting = "model", sigma.proc.fixed = FALSE)
  expect_true("rho" %in% f2$pars$parameter)
  f3 <- fit_skate(proj.mod = "none", proj.r = "GL1", proj.stoch = TRUE)
  expect_s3_class(f3, "jara2")
})

test_that("retrospective analysis and diagnostics", {
  f <- fit_skate()
  rt <- jr2_retro(f, 1:2, ndraws = 200)
  expect_length(rt$rho, 3)
  expect_true(all(rt$mase$MASE > 0))
  expect_s3_class(jrplot_hcxval(rt), "ggplot")
  expect_s3_class(jrplot_retrobias(rt), "ggplot")
  expect_s3_class(jrplot_retroiucn(rt), "ggplot"); expect_s3_class(jrplot_retroiucn(rt, style = "bars"), "ggplot")
  dg <- jr2_diags(f)
  expect_equal(nrow(dg), length(f$indices))
  expect_true(all(dg$runs.p >= 0 & dg$runs.p <= 1))
})

test_that("plots build", {
  f <- fit_skate()
  for(p in list(jrplot_indices(f), jrplot_poptrj(f), jrplot_iucn(f), jrplot_changes(f), jrplot_rate(f),
                jrplot_procdev(f), jrplot_criteria(f), jrplot_rolling(f), jrplot_state(f), jrplot_trjobs(f),
                # JABBA3 plots through the jb3trend view
                jrplot_fits(f), jrplot_logfits(f), jrplot_trjfit(f), jrplot_residuals(f), jrplot_runstest(f), jrplot_PPC(f),
                jrplot_jointindex(f), jrplot_q(f), jrplot_indexcor(f), jrplot_noise(f)))
    expect_s3_class(p, "ggplot")
  expect_s3_class(jaraplot2(f), "patchwork")
  expect_s3_class(jaraplot2(f, type = "simple", criterion = "A1"), "patchwork")
  st <- jr2_state(f)
  expect_equal(st$state$year[1], max(f$yr))
  expect_true(st$prob.extinct >= 0 && st$prob.extinct <= 1)
  expect_equal(nrow(jr_qtable(f)), length(f$indices))
  expect_s3_class(jr2_as_jb3trend(f), "jb3trend")
})

test_that("mixed-trend joint indicator", {
  f <- jara2(jrdat$Cape_gannet$I, model.type = "mixed.trends", GL = 18.3, fixed.obsE = 0.1, ndraws = 300, silent = TRUE)
  m0 <- jr2_mixed(f, bootstrap = FALSE)
  expect_equal(m0$trj$mu, f$trj$mu[f$trj$name == "total" & f$trj$estimation == "fit"], tolerance = 1e-6)
  m1 <- jr2_mixed(f, threshold = c(5, 10), coverage = "observed")
  expect_true(all(m1$prop$mu >= 0 & m1$prop$mu <= 1))
  expect_gt(mean(m1$trj$uci - m1$trj$lci), mean(m0$trj$uci - m0$trj$lci))
  expect_type(jrplot_mixed(m1, ref = 10), "list")
  mt <- mixed.trend(f, run = "x")
  expect_equal(names(mt), c("Year", "Obs", "n", "5%", "25%", "50%", "75%", "95%", "run"))
  expect_equal(names(dfidx(f)), c("i", "o"))
  m2 <- jr2_mixed(f, backcast.na = 1990, threshold = 10)
  expect_true(all(c("l50", "u50", "obs", "n") %in% names(m2$trj)))
  expect_s3_class(jrplot_mixed(list(a = m0, b = m2), type = "indicator"), "ggplot")
  ml <- jr2_mixed(list(up = f, down = f), threshold = 10, direction = c("above", "below"))
  expect_s3_class(ml, "jr2mixedlist")
  expect_equal(ml$up$prop$mu + ml$down$prop$mu, rep(1, nrow(ml$up$prop)), tolerance = 0.02)
  expect_s3_class(jrplot_mixed(ml, type = "prob"), "ggplot")
})

test_that("inputs: data.frame, JABBA data list, jb3_data, build_jabba-like, FLIndices", {
  s <- jrdat$Yellowspot_skate
  d0 <- jr2_data(s$I, s$SE)
  d1 <- jr2_data(list(cpue = s$I, se = s$SE))
  expect_equal(d0$long, d1$long)
  d2 <- jr2_data(list(data = list(cpue = s$I, se = s$SE), jagsdata = list()))
  expect_equal(d0$long, d2$long)
  catch <- data.frame(year = s$I[, 1], catch = 1)
  jd <- JABBA3::jb3_data(catch, s$I, s$SE)
  d3 <- jr2_data(jd)
  expect_equal(d0$long[, c("index", "year", "obs", "se")], d3$long[, c("index", "year", "obs", "se")])
  skip_if_not_installed("FLCore")
  fl <- FLCore::FLIndices(lapply(names(s$I)[-1], function(v){
    ok <- is.finite(s$I[[v]])
    x <- FLCore::FLIndexBiomass(index = FLCore::FLQuant(s$I[[v]][ok], dimnames = list(age = "all", year = s$I[ok, 1])))
    FLCore::index.var(x) <- FLCore::FLQuant(s$SE[[v]][ok], dimnames = list(age = "all", year = s$I[ok, 1])); x }))
  names(fl) <- names(s$I)[-1]
  d4 <- jr2_data(fl)
  expect_equal(d0$long[, c("index", "year", "obs", "se")], d4$long[, c("index", "year", "obs", "se")])
})

test_that("jrplot_priorpost returns a ggplot with the PPMR/PPVR table", {
  s <- jrdat$Yellowspot_skate
  f <- jara2(s$I, s$SE, GL = 12, ndraws = 300, osa = FALSE, silent = TRUE)
  p <- jrplot_priorpost(f)
  expect_s3_class(p, "ggplot")
  tb <- attr(p, "table")
  expect_true("sigma.proc" %in% tb[[1]] && any(grepl("^tau", tb[[1]])))
  expect_true(all(is.finite(unlist(tb[sapply(tb, is.numeric)]))))
})

test_that("jrplot_fits(years = 'all') covers every model year for each index", {
  s <- jrdat$Yellowspot_skate
  f <- jara2(s$I, s$SE, GL = 12, ndraws = 300, osa = FALSE, silent = TRUE)
  p <- jrplot_fits(f, years = "all")
  r <- tapply(p$data$year, p$data$index, range)
  expect_true(all(vapply(r, function(x) x[1] == min(f$yr) && x[2] == max(f$yr), TRUE)))
  expect_equal(sum(is.finite(p$data$obs)), sum(is.finite(f$index$obs)))
  expect_s3_class(jrplot_logfits(f, years = "all"), "ggplot")
})

test_that("proj.r = 'GL3' uses the 3 GL window and equals 'all' for short series", {
  set.seed(4); yr <- 1951:2020
  x <- cumsum(c(0, rep(-0.06, 39), rep(0.03, 30))) + rnorm(70, 0, 0.1)
  d <- data.frame(year = yr, idx = exp(x))
  f3 <- jara2(d, GL = 5, proj.r = "GL3", silent = TRUE, ndraws = 200)
  fa <- jara2(d, GL = 5, proj.r = "all", silent = TRUE, ndraws = 200)
  expect_gt(f3$r.prj$mu, fa$r.prj$mu)
  s3 <- fit_skate(proj.r = "GL3"); sa <- fit_skate(proj.r = "all")
  expect_equal(s3$r.prj$mu, sa$r.prj$mu, tolerance = 1e-6)
})

test_that("covariates on the rate of change are recovered and procdiag runs", {
  set.seed(11); n <- 45; yr <- 1976:2020
  env <- data.frame(year = 1970:2020, SST = as.numeric(stats::arima.sim(list(ar = 0.6), 51)))
  z <- env$SST[match(yr, env$year)]; zs <- (z[-1] - mean(z[-1]))/sd(z[-1])
  x <- cumsum(c(0, -0.02 + 0.08*zs + rnorm(n - 1, 0, 0.05)))
  I <- data.frame(year = yr, cpue = exp(x + rnorm(n, 0, 0.1)))
  f <- jara2(I, GL = 6, covariates = env, silent = TRUE, ndraws = 300)
  b <- f$pars[f$pars$parameter == "beta.SST", ]
  expect_true(b$lci < 0.08 && b$uci > 0.08 && b$lci > 0)
  pd <- jr2_procdiag(f, env = env, L = 8)
  expect_s3_class(pd, "jr2procdiag")
  expect_true(all(c("acf.raw", "slope.state", "cor.SST") %in% pd$summary$statistic))
  expect_s3_class(jrplot_procdiag(pd), "patchwork")
  expect_s3_class(jrplot_stars(f, L = 8, ndraws = 50), "patchwork")
})

test_that("non-linear covariate forms fit and plot", {
  set.seed(3); yr <- 1961:2020; n <- 60
  env <- data.frame(year = yr, SST = as.numeric(stats::arima.sim(list(ar = 0.5), n)), yr = yr)
  zs <- (env$SST[-1] - mean(env$SST[-1]))/sd(env$SST[-1])
  f <- 0.08*tanh(2*zs) + 0.06*sin(2*pi*yr[-1]/20)
  x <- cumsum(c(0, f - mean(f) + rnorm(n - 1, 0, 0.04)))
  I <- data.frame(year = yr, cpue = exp(x + rnorm(n, 0, 0.1)))
  ff <- jara2(I, GL = 6, covariates = env, cov.form = c(SST = "asymptotic", yr = "cyclic"), cov.period = c(yr = 20),
              silent = TRUE, ndraws = 300)
  expect_true(all(c("beta.SST", "scale.SST", "beta.yr.sin", "beta.yr.cos") %in% ff$pars$parameter))
  expect_gt(ff$pars$lci[ff$pars$parameter == "beta.SST"], 0)
  expect_s3_class(jrplot_covariates(ff), "ggplot")
  expect_error(jara2(I, GL = 6, covariates = env[, c("year", "yr")], cov.form = "cyclic", silent = TRUE), "cov.period")
})

test_that("jr2_marss reproduces MARSS", {
  skip_if_not_installed("MARSS")
  bm <- jr2_marss(jrdat$StripedMarlin_IO_CPUE$I, GL = 4.2)
  expect_lt(bm$max.diff[["parameters"]], 1e-3)
  expect_lt(bm$max.diff[["states"]], 1e-3)
  expect_equal(bm$logLik[[1]], bm$logLik[[2]], tolerance = 1e-3)
  expect_s3_class(jrplot_marss(bm), "ggplot")
})

test_that("logLik/AIC and jr2_aic work and match MARSS", {
  bm <- jrdat$Bluemarlin_Atl_CPUE
  r <- list(equal = jara2(bm$I, bm$SE, GL = 7.3, variance.weighting = "equal", silent = TRUE, ndraws = 200, osa = FALSE),
            model = jara2(bm$I, bm$SE, GL = 7.3, silent = TRUE, ndraws = 200, osa = FALSE))
  a <- jr2_aic(r)
  expect_equal(nrow(a), 2); expect_equal(sum(a$weight), 1)
  expect_true(is.finite(AIC(r$model)))
  expect_error(jr2_aic(r$model, jara2(bm$I, GL = 7.3, silent = TRUE, ndraws = 100, osa = FALSE)), "not comparable")
  skip_if_not_installed("MARSS")
  cmp <- jr2_marss(jrdat$StripedMarlin_IO_CPUE$I, GL = 4.2)
  expect_equal(as.numeric(logLik(cmp$jara2)), cmp$logLik[[1]], tolerance = 0.05)
})

test_that("jrplot_compare plots a list of runs", {
  s <- jrdat$Yellowspot_skate
  r <- list(a = jara2(s$I, s$SE, GL = 12, silent = TRUE, ndraws = 200, osa = FALSE),
            b = jara2(s$I, s$SE, GL = 12, variance.weighting = "equal", silent = TRUE, ndraws = 200, osa = FALSE))
  expect_s3_class(jrplot_compare(r, type = "trajectory", ci = "ribbon"), "ggplot")
  expect_s3_class(jrplot_compare(r, type = "change"), "ggplot")
  expect_s3_class(jrplot_compare(unname(r), type = "both", scale = "mean"), "patchwork")
})

test_that("jr2_jointindex reproduces Conn (2010)", {
  d  <- read.csv(system.file("extdata", "conn_mackerel.csv", package = "JARA2"), check.names = FALSE)
  cn <- read.csv(system.file("extdata", "conn_mackerel_index.csv", package = "JARA2"))
  nm <- c("FL.GN1", "FL.GN2", "FL.CN", "FL.HL", "MRFSS", "LB.GN", "LB.HL")
  I <- d[, c("year", nm)]; se <- d[, c("year", paste0("cv.", nm))]; names(se) <- names(I); se[, -1] <- sqrt(log(1 + se[, -1]^2))
  ji <- jr2_jointindex(jara2(I, se, GL = 5, fixed.obsE = 0, silent = TRUE, ndraws = 300, osa = FALSE))
  expect_gt(cor(log(ji$index), log(cn$conn)), 0.98)
  expect_true(all(ji$index.lci <= ji$index & ji$index <= ji$index.uci))
})

test_that("jr2_lifehistory returns GL, GL.cv and rmax", {
  lh <- c(linf = 55.7, k = 0.08, M = 0.162, L50 = 31.2, a = 0.0047, b = 3.15, s = 0.75)
  g <- jr2_lifehistory(lh, M.cv = 0.2, h.sd = 0.1, nsim = 50)
  expect_true(g$GL > 10 && g$GL < 30 && g$GL.cv > 0 && g$rmax > 0)
  bio <- data.frame(age = 0:30, M = 0.12, mat = plogis((0:30 - 12)/1.5), fec = c(0, rep(8, 30)))
  gf <- jr2_lifehistory(bio, S0 = 0.6)
  expect_equal(gf$method, "fecundity")
  hs <- gf$summary$median[gf$summary$quantity == "implied steepness"]
  expect_equal(jr2_lifehistory(bio, method = "steepness", h = hs)$rmax, gf$rmax, tolerance = 1e-6)
})
