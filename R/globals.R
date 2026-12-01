# data and parameters unpacked by RTMB::getAll() in the objective
utils::globalVariables(c("N", "agg", "bc", "comp", "fe2", "lcst", "logitrho", "logpk", "logq", "logsdi", "logsdp", "mu",
                         "n", "nK", "nb", "npy", "oi", "ot", "pkcv", "pkmu", "pky", "pr.mu", "pr.q", "pr.rho", "pr.sig",
                         "pr.tau", "prmode", "pw1", "pw2", "rb", "rho.est", "rho.fix", "rho.on", "se2", "sk", "stoch",
                         "theta", "u", "useK", "vset", "vw", "x", "x1pr"))

## set a seed locally and restore the caller's RNG state when the calling function exits
.jr2_local_seed <- function(seed, envir = parent.frame()){
  if(is.null(seed)) return(invisible(NULL))
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old <- if(had) get(".Random.seed", envir = globalenv()) else NULL
  do.call("on.exit", list(substitute(if(had) assign(".Random.seed", old, envir = globalenv())
                                     else if(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
                                       rm(".Random.seed", envir = globalenv()), list(had = had, old = old)), add = TRUE),
          envir = envir)
  set.seed(seed)
}
