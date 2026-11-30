#' @export
print.jara2 <- function(x, ...){
  cat("JARA2 fit:", x$assessment, x$scenario, "|", x$model.type, "model |", length(x$indices), "series |",
      min(x$yr), "-", max(x$yr), "| GL =", round(x$GL, 2), if(x$GL.cv > 0) paste0("(CV ", x$GL.cv, ")"), "\n")
  cat("Engine:", x$engine, "| draws:", nrow(x$draws$logN), "| converged:", x$convergence$ok, "| run time:",
      round(x$runtime, 1), "s\n\nParameters:\n")
  P <- x$pars; P[-1] <- lapply(P[-1], signif, 3); print(P, row.names = FALSE)
  cat("\nIUCN criterion A (change in %):\n"); print(x$iucn)
  invisible(x)
}

#' Summary of a JARA2 fit
#' @param object a [jara2()] fit
#' @param ... unused
#' @return list with parameters, IUCN table, rates of change, goodness of fit and residual diagnostics
#' @export
summary.jara2 <- function(object, ...){
  cr <- object$settings$credibility
  rates <- data.frame(window = names(object$rates),
                      t(vapply(object$rates, function(r) 100*(exp(.qs(r, cr)) - 1), numeric(3))), row.names = NULL)
  names(rates)[2:4] <- c("lci", "median", "uci"); rates <- rates[, c(1, 3, 2, 4)]
  list(parameters = object$pars, iucn = object$iucn$table, annual.change.pct = rates, r.prj = object$r.prj,
       stats = object$stats, diags = jr2_diags(object), convergence = object$convergence)
}

#' @export
coef.jara2 <- function(object, ...) stats::setNames(object$pars$median, object$pars$parameter)

#' Default plot of a JARA2 fit
#'
#' Trajectory, index fits, OSA residuals and the IUCN plot; combined with patchwork if installed, otherwise a list.
#' @param x a [jara2()] fit
#' @param ... unused
#' @export
plot.jara2 <- function(x, ...){
  ps <- list(jr2plot_trj(x), jr2plot_iucn(x), jr2plot_fits(x), jr2plot_residuals(x))
  if(requireNamespace("patchwork", quietly = TRUE)) print(patchwork::wrap_plots(ps, ncol = 2)) else for(p in ps) print(p)
  invisible(ps)
}
