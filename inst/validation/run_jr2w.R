library(JARA2)
data(jrdat)
ex <- jara.examples; res <- list()
for(j in seq_len(nrow(ex))){
  nm <- as.character(ex$assessment[j]); d <- jrdat[[nm]]
  f <- jara2(d$I, d$SE, model.type = as.character(ex$abundance[j]), GL = ex$generation.length[j], fixed.obsE = ex$sigma.obs.add[j], assessment = nm, window = "jara", silent = TRUE)
  res[[nm]] <- f
  cat(sprintf("%-22s ok=%s t=%.1fs A2=%6.1f  status=%s  sigma=%.3f\n", nm, f$convergence$ok, f$runtime, f$iucn$table$change[1], f$iucn$table$status[1], f$pars$median[f$pars$parameter=="sigma.proc"]))
}
saveRDS(res, "jr2_res_jarawin.rds")
