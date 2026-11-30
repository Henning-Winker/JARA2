# JARA2: Just Another Red-list Assessment, next generation

JARA2 is the successor to [JARA](https://github.com/Henning-Winker/JARA) (Sherley et al. 2020; Winker, Pacoureau & Sherley 2020). It fits the same Bayesian state-space model (a random walk with drift on log abundance, observed through relative abundance indices or census counts) and turns the estimated trend into probabilities of the IUCN Red List categories under criterion A.

What changes is the engine. JARA2 runs in [RTMB](https://cran.r-project.org/package=RTMB) instead of JAGS, so a fit takes 1–5 seconds instead of minutes, and full posteriors are available through NUTS (tmbstan) when you want them.

**User guide:** https://henning-winker.github.io/JARA2/

## Installation

```r
# install.packages("remotes")
remotes::install_github("Henning-Winker/JARA2")
```

## Quick start

```r
library(JARA2)
data(jrdat)

# relative abundance indices (four surveys) with log-scale SEs
fit <- jara2(jrdat$Yellowspot_skate$I, jrdat$Yellowspot_skate$SE, GL = 12)
fit                    # parameters and IUCN table (A2, A1)
plot(fit)              # summary panel (as JABBA3); plot(fit, type = "simple")

jrplot_iucn(fit)       # posterior of the change over 3 GL on the IUCN bands
jrplot_poptrj(fit)     # population trajectory with projection and GL marks
jrplot_fits(fit)       # fits to each index
jrplot_runstest(fit)   # runs tests on OSA residuals

# census counts by colony, summed to the total population
peng <- jara2(jrdat$Afr_penguin$I, model.type = "census", GL = 9.9, fixed.obsE = 0.1)
jrplot_components(peng)

# uncertainty in generation length carried into the 3-GL window
fit_gl <- jara2(jrdat$Yellowspot_skate$I, jrdat$Yellowspot_skate$SE, GL = 12, GL.cv = 0.2)

# retrospective analysis, Mohn's rho and hindcast cross-validation (MASE)
rt <- jr2_retro(fit, peels = 1:5)
jrplot_retro(rt); jrplot_retroiucn(rt)

# full posterior with NUTS
fit_nuts <- jara2(jrdat$Yellowspot_skate$I, jrdat$Yellowspot_skate$SE, GL = 12, engine = "nuts")
```

## What is new compared with JARA 1.x

| | JARA 1.x | JARA2 |
|---|---|---|
| Engine | JAGS (Gibbs) | RTMB (mode + Laplace, MVN draws); NUTS via tmbstan |
| Run time per fit | 10-60 s | 1-5 s |
| Window | round(3 GL) - 1 years | exactly max(3 GL, 10 years) (IUCN); `window = "jara"` reproduces JARA |
| Generation length | fixed | `GL.cv`: uncertainty in GL carried through to the category probabilities |
| Mixed trends | bootstrap across stocks | `jr2_mixed()`: joint indicator (geomean/mean/median, bootstrap, observed coverage) and proportion of stocks above thresholds |
| Time blocks | one break (timeblock) | several breaks, `jr2_timeblock()` (rate per block, P(increase), P(faster)), effect of each break `jr2_tbeffect()` / `jrplot_tbeffect()`, block means in `jrplot_rate()`, candidate break years from STARS on the process deviations (`jr2_stars()`, `jrplot_stars()`) |
| Census components | one series per colony | `components`: several series per colony (one absolute, the others with q) |
| Process error | shared SD | shared or per component; AR(1) option (`rho`) |
| Status rule | most probable category | `"max"` (JARA), `"median"` or `"cumulative"` (`jr2_iucn(rule = )`) |
| Residuals | log residuals, runs test | one-step-ahead (OSA) residuals by default, runs test, PPC |
| Retrospective | `jara_hindcast()` | `jr2_retro()`: Mohn's rho, retrospective IUCN, hindcast MASE |
| Graphics | base R | ggplot2, shared with JABBA3 (same `jrplot_*` names as JARA) |
| Priors | gamma(0.001, 0.001) on precisions | weak lognormal priors on the SDs (`jr2_priors()`) |

## Inputs and graphics shared with JABBA3

- **Inputs:** data frames (JARA and JABBA format), `FLIndices`, JABBA3 data objects (`jb3_data()`), JABBA inputs
  (`build_jabba()`) and JARA inputs (`build_jara()`) all go straight into `jara2()`.
- **Graphics:** JARA2 imports [JABBA3](https://github.com/Henning-Winker/JABBA3). The index and trend diagnostics keep
  their JARA names (`jrplot_fits()`, `jrplot_trjfit()`, `jrplot_residuals()`, `jrplot_runstest()`, `jrplot_PPC()`,
  `jrplot_jointindex()`) and are drawn by the JABBA3 functions (`jbplot_fits()`, ...) on the JARA2 fit seen as a JABBA3
  trend fit (`jr2_as_jb3trend()`); the Red List plots (`jrplot_poptrj()`, `jrplot_iucn()`, `jrplot_criteria()`,
  `jrplot_state()`, `jrplot_retro()`, ...) use the JABBA3 theme and colours. `plot(fit)` is a summary panel as in
  JABBA3 (6 panels, or 4 with `type = "simple"`).

## Moving from JARA

`jara2()` replaces `build_jara()` + `fit_jara()` with the same arguments, `jara2(build_jara(...))` converts an existing
JARA input, and the plot functions keep their JARA names. See the [user guide](https://henning-winker.github.io/JARA2/).

## Validation against JARA 1.1.3 (JAGS)

All eight JARA example datasets (`jrdat`), with the settings of the JARA examples (`jara.examples`) and `window = "jara"`. The table gives the median change over 3 GL and the category probabilities (%) as JARA / JARA2:

| Dataset | Type | GL | Change JARA | Change JARA2 | CR | EN | VU | LC | Status |
|---|---|---|---|---|---|---|---|---|---|
| African penguin | census | 9.9 | -52.9 | -54.3 | 0/0 | 62/68 | 36/31 | 1/1 | EN/EN |
| Cape gannet | census | 18.3 | -45.9 | -46.7 | 0/0 | 34/37 | 57/58 | 8/5 | VU/VU |
| Cape mountain zebra | census | 15.0 | +2127 | +2060 | 0/0 | 0/0 | 0/0 | 100/100 | LC/LC |
| Striped marlin (IO CPUE) | relative | 5.2 | -36.5 | -36.1 | 0/0 | 18/14 | 48/50 | 35/35 | VU/VU |
| Blue marlin (Atl. CPUE) | relative | 7.3 | -32.3 | -30.4 | 0/0 | 14/12 | 41/39 | 45/49 | NT/NT |
| Blue marlin (ICCAT) | relative | 7.3 | -28.6 | -28.4 | 0/0 | 0/0 | 43/43 | 56/56 | LC/LC |
| Smoothhound shark | relative | 13.7 | +38.1 | +46.3 | 0/0 | 0/0 | 1/0 | 99/100 | LC/LC |
| Yellowspotted skate | relative | 12.0 | -54.6 | -52.2 | 1/0 | 60/54 | 28/32 | 11/13 | EN/EN |

Scripts and the full table, including the default IUCN window: `inst/validation/`. The process SD at the posterior mode (the default engine) is smaller than JAGS's posterior median on series with little process noise; `engine = "nuts"` samples the full posterior.

## References

Sherley, R.B., Winker, H., Rigby, C.L., Kyne, P.M., Pollom, R., Pacoureau, N., et al. (2020). Estimating IUCN Red List population reduction: JARA - a decision-support tool applied to pelagic sharks. *Conservation Letters* 13, e12688.

Winker, H., Pacoureau, N. and Sherley, R.B. (2020). JARA: 'Just Another Red-List Assessment'. *bioRxiv* 672899.
