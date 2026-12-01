## =====================================================================================
## JARA2 trial script: a walk through the main tools, section by section
## Run line by line (or section by section) in RStudio. Each section is self-contained
## after section 1. Full guide: https://henning-winker.github.io/JARA2/
## =====================================================================================

## ---- 0. Install (once) ---------------------------------------------------------------
# install.packages("remotes")
# remotes::install_github("Henning-Winker/JARA2")      # pulls JABBA3 and RTMB as well

library(JARA2)
data(jrdat)            # the eight JARA example datasets
jara.examples          # their settings: generation length, model type, ...
names(jrdat)


## ---- 1. Quick start: yellowspotted skate (4 surveys, GL = 12) ------------------------
skate <- jrdat$Yellowspot_skate
fit <- jara2(skate$I, skate$SE, GL = 12, assessment = "Yellowspotted skate")
fit                                  # parameters + IUCN table (A2, A1)
plot(fit)                            # full summary panel (2 x 3)
plot(fit, type = "simple", criterion = "A1")   # 2 x 2 panel, A1 thresholds
jrplot_poptrj(fit)                   # single panels...
jrplot_iucn(fit)
# choose your own panels:
jaraplot2(fit, panels = c("poptrj", "rate", "priorpost", "iucn"))


## ---- 2. Data: formats, checks ---------------------------------------------------------
head(skate$I, 3)                     # data.frame(year, index1, index2, ...)
head(skate$SE, 3)                    # log-scale SEs, same layout
d <- jr2_data(skate$I, skate$SE)     # what the model sees
d
jrplot_indices(d)

# JABBA3 / JABBA inputs work directly, e.g. ICCAT blue marlin CPUE from JABBA3:
data(iccat, package = "JABBA3")
bum <- jara2(iccat$bum, GL = 7.3, silent = TRUE)
bum$iucn$table[, c("criterion", "change", "lci", "uci", "VU", "LC", "status")]


## ---- 3. Fitting, convergence and priors -------------------------------------------------
fit$convergence                      # ok = max gradient < 1e-3 and positive definite Hessian
fit$pars                             # mode, median and credible interval
fit$runtime
summary(fit)

# prior vs posterior of the process and observation SDs (PPMR / PPVR)
jrplot_priorpost(fit)

# a weakly identified process SD (smoothhound shark), and a wider prior
sh <- jrdat$SmoothhoundShark
fit_sh   <- jara2(sh$I, sh$SE, GL = 13.7, silent = TRUE)
fit_sh_w <- jara2(sh$I, sh$SE, GL = 13.7, priors = jr2_priors(sigma = c(0.1, 3)), silent = TRUE)
jrplot_priorpost(fit_sh)
rbind(default    = fit_sh$iucn$table[1, c("change", "lci", "uci", "status")],
      wide.prior = fit_sh_w$iucn$table[1, c("change", "lci", "uci", "status")])

# faster fits for exploring options (switch back to defaults for the final run)
system.time(jara2(skate$I, skate$SE, GL = 12, ndraws = 500, osa = FALSE, silent = TRUE))


## ---- 4. Diagnostics (JABBA3 graphics) ----------------------------------------------------
jrplot_fits(fit)                     # fits with predictive intervals
jrplot_residuals(fit)                # one-step-ahead residuals
jrplot_runstest(fit)
jr2_diags(fit)
jrplot_PPC(fit)                      # posterior predictive check
jr_qtable(fit, digits = 3)           # catchabilities relative to the reference index
jrplot_indexcor(fit)
jrplot_jointindex(fit)               # precision-weighted joint index

# retrospective analysis, retrospective Red List status, hindcast cross-validation
rt <- jr2_retro(fit, peels = 1:5)
rt
jrplot_retro(rt)
jrplot_retroiucn(rt)                 # Grüss et al. style: status by terminal year
jrplot_hcxval(rt)


## ---- 5. Red List assessment ------------------------------------------------------------
fit$iucn
jr2_iucn(fit, NT = TRUE)                       # with a Near Threatened band
jrplot_iucn(fit, criterion = "A1", NT = TRUE)
jr2_iucn(fit, criteria = c("A2", "A3", "A4"))  # projected criteria on request

# uncertainty in generation length: each draw gets its own GL and window
fit_gl <- jara2(skate$I, skate$SE, GL = 12, GL.cv = 0.25, silent = TRUE)
rbind(known  = fit$iucn$table[1, c("change", "lci", "uci", "CR", "EN", "VU", "LC")],
      cv0.25 = fit_gl$iucn$table[1, c("change", "lci", "uci", "CR", "EN", "VU", "LC")])

summary(fit)$annual.change.pct       # rates over all years, last 1-3 GL
jrplot_changes(fit)
jr2_state(fit)[c("state", "prob.extinct")]
jrplot_state(fit)                    # current and projected state vs first years

# JARA 1.x window convention and the simple IUCN estimators
fit_jw <- jara2(skate$I, skate$SE, GL = 12, window = "jara", silent = TRUE)
fit_jw$iucn$table[, c("criterion", "window", "change", "status")]
iucn_estimators(skate$I[, c(1, 2)], GL = 12)$change


## ---- 6. Census data: African penguin colonies -----------------------------------------
peng <- jara2(jrdat$Afr_penguin$I, model.type = "census", GL = 9.9, fixed.obsE = 0.1,
              assessment = "African penguin", silent = TRUE)
peng$iucn$table[, c("criterion", "change", "lci", "uci", "status")]
jrplot_poptrj(peng, stacked = TRUE)  # total as stacked colonies
jrplot_trjobs(peng)                  # each colony with its counts
plot(peng)

# one process SD per colony
peng_s <- jara2(jrdat$Afr_penguin$I, model.type = "census", GL = 9.9, fixed.obsE = 0.1,
                sigma.proc = "component", silent = TRUE)
rbind(shared    = peng$iucn$table[1, c("change", "lci", "uci", "status")],
      by.colony = peng_s$iucn$table[1, c("change", "lci", "uci", "status")])


## ---- 7. Mixed trends and joint indicators: ICES gadoids --------------------------------
data(ices_status)
gad <- ices_status[ices_status$order == "Gadiformes", ]
wide <- function(d, v){
  w <- reshape(d[, c("year", "stock", v)], idvar = "year", timevar = "stock", direction = "wide")
  names(w) <- sub(paste0("^", v, "\\."), "", names(w)); w[order(w$year), ]
}
runs <- c("F/Fmsy" = "FFmsy", "B/Bmsy" = "BBmsy")
fits <- lapply(runs, function(v) jara2(wide(gad, v), model.type = "mixed.trends", GL = 5, fixed.obsE = 0.05,
                                       criteria = "A2", ndraws = 1000, osa = FALSE, silent = TRUE))
mx <- jr2_mixed(fits, backcast.na = 2000, threshold = 1, direction = c("below", "above"))
jrplot_mixed(mx, type = "median", ref = 1)   # joint indicator per quantity
jrplot_mixed(mx, type = "prob")              # proportion of stocks below Fmsy / above Bmsy
jrplot_trjobs(fits[["F/Fmsy"]], log = TRUE)  # each stock with its observations


## ---- 8. Time blocks, break effects and STARS ------------------------------------------
fit_tb <- jara2(sh$I, sh$SE, GL = 13.7, timeblock = c(1998, 2008), silent = TRUE)
jr2_timeblock(fit_tb)                # rate per block, P(increase), P(faster than before)
jrplot_rate(fit_tb)
jrplot_timeblock(fit_tb)
jr2_tbeffect(fit_tb)                 # effect of each break
jrplot_tbeffect(fit_tb)
jaraplot2(fit_tb, panels = c("poptrj", "timeblock", "tbeffect", "trjobs", "residuals", "iucn"))

# where to put breaks: STARS on the process deviations of a fit without blocks
st <- jr2_stars(fit_sh, L = 6)
st                                   # check P(shift): low values = weak evidence
jrplot_stars(st)


## ---- 9. Projections ----------------------------------------------------------------------
zeb <- jara2(jrdat$Mountain_zebra$I, model.type = "census", GL = 15, fixed.obsE = 0.1, silent = TRUE)
zeb$r.prj
jrplot_poptrj(zeb)                   # damped near carrying capacity (theta-logistic)

# the skate series is shorter than 3 GL: part of the window is projected
fit_gl1 <- jara2(skate$I, skate$SE, GL = 12, proj.r = "GL1", silent = TRUE)
rbind(all = fit$iucn$table[1, c("projected", "change", "lci", "uci", "status")],
      GL1 = fit_gl1$iucn$table[1, c("projected", "change", "lci", "uci", "status")])


## ---- 10. Ski-jump preview (paper): time block, projection rule, state vs pressure ------
# stylised long decline, management in 2009, recovery (anchored on CCSBT TRO points; not assessment output)
set.seed(7)
yrs  <- 1952:2026
path <- ifelse(yrs <= 2009, log(0.10)*(yrs - 1952)/(2009 - 1952),
               log(0.10) + (log(0.28) - log(0.10))*(yrs - 2009)/(2026 - 2009))
sj   <- data.frame(year = yrs, TRO = exp(path + rnorm(length(yrs), 0, 0.15)))
sjse <- data.frame(year = yrs, TRO = 0.15)
naive  <- jara2(sj, sjse, GL = 20, criteria = c("A2", "A1", "A3"), silent = TRUE)
regime <- jara2(sj, sjse, GL = 20, criteria = c("A2", "A1", "A3"), timeblock = 2009, proj.r = "mean",
                pk.prior = c(1, 0.05), pk.yr = 1952:1956, silent = TRUE)
rbind(cbind(run = "naive",  naive$iucn$table[,  c("criterion", "change", "status")]),
      cbind(run = "regime", regime$iucn$table[, c("criterion", "change", "status")]))
patchwork::wrap_plots(jrplot_poptrj(naive), jrplot_poptrj(regime), ncol = 1)

# state (change over 3 GL) vs pressure (rate over the last GL / current block)
P <- naive$posteriors
c(state.median = median(P$pop.change), pressure.pct = 100*median(exp(P$r.1GL) - 1),
  P.surplus.1GL = mean(P$r.1GL > 0))
mu <- regime$draws$mu
c(current.block.rate.pct = 100*median(mu[, ncol(mu)]), P.increase.block = mean(mu[, ncol(mu)] > 0))


## ---- 11. Your own data ---------------------------------------------------------------------
# I  <- read.csv("my_indices.csv")   # year, index1, index2, ...
# se <- read.csv("my_se.csv")        # year, se1, se2, ... (log scale); or leave out
# myfit <- jara2(I, se, GL = 10, assessment = "My species")
# myfit$convergence; plot(myfit); jrplot_fits(myfit); jrplot_retroiucn(jr2_retro(myfit))
