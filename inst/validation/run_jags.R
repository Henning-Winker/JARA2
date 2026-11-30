library(JARA)
data(jrdat, package = "JARA2")
ex <- jara.examples; res <- list()
for(j in seq_len(nrow(ex))){
  nm <- as.character(ex$assessment[j]); d <- jrdat[[nm]]
  set.seed(1)
  b <- build_jara(I = d$I, se = d$SE, model.type = as.character(ex$abundance[j]), GL = ex$generation.length[j],
                  fixed.obsE = ex$sigma.obs.add[j], assessment = nm, silent = TRUE)
  t0 <- proc.time()[3]
  f <- fit_jara(b, quickmcmc = FALSE, silent = TRUE)
  res[[nm]] <- list(pars = f$pars, change = f$posteriors$pop.change, iucn = iucn(f), trj = f$trj, time = proc.time()[3]-t0,
                    rates = f$posteriors)
  saveRDS(res, "jags_res.rds"); cat(nm, "done\n")
}
