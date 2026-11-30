library(JARA2)
jg <- readRDS("jags_res.rds")
jr <- readRDS("jr2_res.rds")
out <- NULL
for(nm in names(jg)){
  g <- jg[[nm]]; f <- jr[[nm]]
  pg <- g$iucn$perc.risk
  a2 <- f$iucn$table[f$iucn$table$criterion == "A2", ]
  sg <- g$pars["sigma.proc", "median"]
  sj <- f$pars$median[f$pars$parameter == "sigma.proc"]
  mrg <- if(f$model.type == "relative") c(g$pars["mu.r", "median"], f$pars$median[1]) else c(NA, NA)
  out <- rbind(out, data.frame(dataset = nm, type = f$model.type, GL = f$GL,
    change.JARA = median(g$change), change.JARA2 = a2$change,
    CI.JARA = paste0(round(quantile(g$change, .025)), ", ", round(quantile(g$change, .975))),
    CI.JARA2 = paste0(round(a2$lci), ", ", round(a2$uci)),
    CR = paste0(round(pg[,"CR"]), "/", round(a2$CR)), EN = paste0(round(pg[,"EN"]), "/", round(a2$EN)),
    VU = paste0(round(pg[,"VU"]), "/", round(a2$VU)), LC = paste0(round(pg[,"LC"]), "/", round(a2$LC)),
    status = paste0(g$iucn$status, "/", a2$status),
    sigma = paste0(round(sg, 3), "/", round(sj, 3)), mu.r = paste0(round(mrg[1], 4), "/", round(mrg[2], 4)),
    time = paste0(round(g$time), "/", round(f$runtime, 1))))
}
print(out, row.names = FALSE)
saveRDS(out, "compare.rds")
