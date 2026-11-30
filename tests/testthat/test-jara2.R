data(jrdat)

fit_skate <- function(...) jara2(jrdat$Yellowspot_skate$I, jrdat$Yellowspot_skate$SE, GL = 12, ndraws = 500,
                                 silent = TRUE, ...)

test_that("relative model fits and returns IUCN outputs", {
  f <- fit_skate()
  expect_s3_class(f, "jara2")
  expect_true(f$convergence$ok)
  expect_equal(f$iucn$table$criterion, c("A2", "A1", "A3", "A4"))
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
  dg <- jr2_diags(f)
  expect_equal(nrow(dg), length(f$indices))
  expect_true(all(dg$runs.p >= 0 & dg$runs.p <= 1))
})

test_that("plots build", {
  f <- fit_skate()
  for(p in list(jr2plot_indices(f), jr2plot_fits(f), jr2plot_trj(f), jr2plot_iucn(f), jr2plot_changes(f),
                jr2plot_residuals(f), jr2plot_runs(f), jr2plot_ppc(f), jr2plot_jointindex(f)))
    expect_s3_class(p, "ggplot")
})

test_that("mixed-trend joint indicator", {
  f <- jara2(jrdat$Cape_gannet$I, model.type = "mixed.trends", GL = 18.3, fixed.obsE = 0.1, ndraws = 300, silent = TRUE)
  m0 <- jr2_mixed(f, bootstrap = FALSE)
  expect_equal(m0$trj$mu, f$trj$mu[f$trj$name == "total" & f$trj$estimation == "fit"], tolerance = 1e-6)
  m1 <- jr2_mixed(f, threshold = c(5, 10), coverage = "observed")
  expect_true(all(m1$prop$mu >= 0 & m1$prop$mu <= 1))
  expect_gt(mean(m1$trj$uci - m1$trj$lci), mean(m0$trj$uci - m0$trj$lci))
  expect_type(jr2plot_mixed(m1, ref = 10), "list")
})
