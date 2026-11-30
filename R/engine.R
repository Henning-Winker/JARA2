# JARA2 objective (RTMB)
#
# state:   x_k,t = x_k,t-1 + mu_k,b(t) - bc*sigma_k^2/2 + e_k,t, e_k,t ~ N(rho*e_k,t-1, sigma_k^2 (1 - rho^2))
#          (JARA: r_t = mean.r + dr*tb_t + rdev_t - 0.5 sigma^2; rho = 0)
# obs:     log I_it ~ N(x_k(i),t + log q_i, se_it^2 + fixed.obsE^2 + tau_v(i)^2), q = 1 for anchor indices
# project: x_k,t+1 = x_k,t + r.proj_k (1 - (N_k,t/K_k)^theta) [+ e_k,t], K_k = max(N_k[pk.yr])/pk_k, log pk_k ~ N(log pk.mu, pk.cv)
# total:   sum (census), geometric mean (mixed.trends) or the single state (relative)

.jr2_nll <- function(par, dat){
  RTMB::getAll(par, dat)
  y <- RTMB::OBS(y)
  dnorm <- RTMB::dnorm
  sdp <- exp(logsdp); sdi <- exp(logsdi)
  rho <- if(rho.est == 1) 2/(1 + exp(-logitrho)) - 1 else rho.fix
  X <- x; dim(X) <- c(nK, n)
  XA <- RTMB::AD(matrix(0, nK, N))
  XA[, seq_len(n)] <- X
  rp <- RTMB::AD(numeric(nK)); logK <- RTMB::AD(numeric(nK))
  nll <- 0
  for(k in seq_len(nK)){
    s <- sdp[sk[k]]
    nll <- nll - dnorm(X[k, 1], x1pr[k], 5, log = TRUE)
    if(n > 1){
      m <- mu[(k - 1)*nb + rb[2:n]] - bc*0.5*s^2
      e <- X[k, 2:n] - X[k, 1:(n - 1)] - m
      if(rho.on == 1 && n > 2){
        nll <- nll - dnorm(e[1], 0, s, log = TRUE)
        nll <- nll - sum(dnorm(e[2:(n - 1)], rho*e[1:(n - 2)], s*sqrt(1 - rho^2), log = TRUE))
      } else {
        nll <- nll - sum(dnorm(e, 0, s, log = TRUE))
      }
    }
    # projections
    if(npy > 0){
      rp[k] <- if(prmode == 1) mu[(k - 1)*nb + nb] - bc*0.5*s^2 else (X[k, pw2] - X[k, pw1])/(pw2 - pw1)
      xs <- X[k, pky] - lcst
      logK[k] <- log(sum(exp(20*xs)))/20 + lcst - logpk[k]
      cur <- X[k, n]
      for(h in seq_len(npy)){
        g <- if(useK == 1) rp[k]*(1 - exp(theta*(cur - logK[k]))) else rp[k]
        cur <- cur + g
        if(stoch == 1) cur <- cur + u[(k - 1)*npy + h] - bc*0.5*s^2
        XA[k, n + h] <- cur
      }
      if(stoch == 1) nll <- nll - sum(dnorm(u[(k - 1)*npy + seq_len(npy)], 0, s, log = TRUE))
    }
  }
  # observations
  muo <- X[cbind(comp[oi], ot)] + logq[oi]
  sdo <- sqrt(se2 + fe2 + vw*sdi[vset[oi]]^2)
  nll <- nll - sum(dnorm(y, muo, sdo, log = TRUE))
  # priors
  nll <- nll - sum(dnorm(mu, 0, pr.mu, log = TRUE))
  nll <- nll - sum(dnorm(logsdp, log(pr.sig[1]), pr.sig[2], log = TRUE))
  if(vw == 1) nll <- nll - sum(dnorm(logsdi, log(pr.tau[1]), pr.tau[2], log = TRUE))
  nll <- nll - sum(dnorm(logq, 0, pr.q, log = TRUE))
  if(rho.est == 1) nll <- nll - dnorm(logitrho, pr.rho[1], pr.rho[2], log = TRUE)
  if(npy > 0 && useK == 1) nll <- nll - sum(dnorm(logpk, log(pkmu), pkcv, log = TRUE))
  # population total
  if(agg == 1){
    eX <- exp(XA); tot <- eX[1, ]
    if(nK > 1) for(k in 2:nK) tot <- tot + eX[k, ]
    logN <- log(tot)
  } else if(agg == 2){
    logN <- XA[1, ]
    if(nK > 1) { for(k in 2:nK) logN <- logN + XA[k, ]; logN <- logN/nK }
  } else logN <- XA[1, ]
  RTMB::REPORT(XA); RTMB::REPORT(logN); RTMB::REPORT(muo); RTMB::REPORT(sdo); RTMB::REPORT(logq)
  RTMB::REPORT(sdp); RTMB::REPORT(sdi); RTMB::REPORT(rp); RTMB::REPORT(logK); RTMB::REPORT(rho)
  RTMB::ADREPORT(logN)
  nll
}
