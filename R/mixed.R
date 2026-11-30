#' Joint indicator across stocks or sites (mixed trends)
#'
#' For `model.type = "mixed.trends"` (or census) fits: combines the component trajectories into a joint indicator for
#' each posterior draw, as JARA's mixed-trend option used for the CFP stock status indicators (STECF 2022) and the
#' Northeast Atlantic B/BMSY and F/FMSY trajectories (Winker et al. 2026). Each component is, for example, the B/BMSY
#' series of one stock, fitted with q = 1 so that the states stay on the indicator scale.
#'
#' With `bootstrap = TRUE` the components are resampled with replacement in each draw, so the uncertainty of the joint
#' indicator includes the variation among stocks as well as the estimation error of each stock. `coverage = "observed"`
#' leaves out a component in the years before its first and after its last observation (JARA's `backcast.na`), so the
#' indicator in a year only uses stocks assessed in that year; `"all"` uses the state-space predictions for missing years.
#' With `threshold` the function also returns the proportion of components above the threshold (e.g. the proportion
#' of stocks with B/BMSY > 1, or with F/FMSY > 1).
#' @param fit a [jara2()] fit with more than one component
#' @param scale `"geomean"` (default), `"mean"` or `"median"` across components
#' @param bootstrap resample components in each draw
#' @param coverage `"all"` or `"observed"` (see Details)
#' @param threshold optional value(s); proportion of components above each
#' @param years years to return (default the data years)
#' @param seed random seed for the bootstrap
#' @return list of class `jr2mixed`: `trj` (joint indicator by year: median and credible interval), `prop`
#'   (proportion above each threshold, if given), and the draws (`draws`, `prop.draws`)
#' @examples
#' \donttest{
#' data(jrdat)
#' # census counts used here only to illustrate; mixed.trends fits use q = 1 indicator series
#' f <- jara2(jrdat$Cape_gannet$I, model.type = "mixed.trends", GL = 18.3, fixed.obsE = 0.1, silent = TRUE)
#' mx <- jr2_mixed(f, threshold = 10)
#' jrplot_mixed(mx)
#' }
#' @export
jr2_mixed <- function(fit, scale = c("geomean", "mean", "median"), bootstrap = TRUE, coverage = c("all", "observed"),
                      threshold = NULL, years = fit$yr, seed = 1){
  scale <- match.arg(scale); coverage <- match.arg(coverage)
  nK <- length(fit$components)
  if(nK < 2) stop("jr2_mixed needs a fit with more than one component", call. = FALSE)
  cr <- fit$settings$credibility
  tt <- match(years, fit$pyr); if(anyNA(tt)) stop("years outside the fitted years", call. = FALSE)
  X <- exp(fit$draws$XA[, , tt, drop = FALSE])                 # draws x components x years
  nd <- dim(X)[1]
  if(coverage == "observed"){
    long <- fit$data$long; ck <- fit$data$comp[long$i]
    rng <- t(vapply(seq_len(nK), function(k) range(long$year[ck == k]), numeric(2)))
    for(k in seq_len(nK)) X[, k, years < rng[k, 1] | years > rng[k, 2]] <- NA
  }
  set.seed(seed)
  B <- if(bootstrap) matrix(sample.int(nK, nd*nK, replace = TRUE), nd, nK) else matrix(seq_len(nK), nd, nK, byrow = TRUE)
  agg <- switch(scale, geomean = function(v) exp(mean(log(v), na.rm = TRUE)), mean = function(v) mean(v, na.rm = TRUE),
                median = function(v) stats::median(v, na.rm = TRUE))
  J <- matrix(NA_real_, nd, length(tt))
  P <- if(!is.null(threshold)) array(NA_real_, c(nd, length(tt), length(threshold))) else NULL
  for(j in seq_len(nd)){
    Xj <- X[j, B[j, ], , drop = FALSE][1, , ]
    if(is.null(dim(Xj))) Xj <- matrix(Xj, nK)
    ok <- colSums(is.finite(Xj)) > 0
    J[j, ok] <- apply(Xj[, ok, drop = FALSE], 2, agg)
    if(!is.null(threshold)) for(h in seq_along(threshold))
      P[j, ok, h] <- colMeans(Xj[, ok, drop = FALSE] > threshold[h], na.rm = TRUE)
  }
  q <- apply(J, 2, .qs, cr = cr)
  trj <- data.frame(year = years, mu = q[2, ], lci = q[1, ], uci = q[3, ],
                    n = if(coverage == "observed") colSums(is.finite(X[1, , , drop = FALSE][1, , ])) else nK)
  prop <- NULL
  if(!is.null(threshold)) prop <- do.call(rbind, lapply(seq_along(threshold), function(h){
    qp <- apply(P[, , h, drop = FALSE][, , 1], 2, .qs, cr = cr)
    data.frame(threshold = threshold[h], year = years, mu = qp[2, ], lci = qp[1, ], uci = qp[3, ])
  }))
  structure(list(trj = trj, prop = prop, draws = J, prop.draws = P, scale = scale, bootstrap = bootstrap,
                 coverage = coverage, threshold = threshold, components = fit$components), class = "jr2mixed")
}

#' Plot a joint indicator
#'
#' `jrplot_mixed()`: the joint indicator with its credible interval and, if thresholds were given, the proportion of
#' components above each threshold (JABBA3 style).
#' @param mx a [jr2_mixed()] object
#' @param ref optional reference line for the indicator (e.g. 1 for B/BMSY)
#' @param ... unused
#' @return a ggplot, or a list of two if thresholds were given
#' @export
jrplot_mixed <- function(mx, ref = NULL, ...){
  p1 <- ggplot2::ggplot(mx$trj, ggplot2::aes(.data$year, .data$mu)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lci, ymax = .data$uci), fill = "grey45", alpha = 0.35) +
    ggplot2::geom_line(linewidth = 0.6) + ggplot2::expand_limits(y = 0) + .sx() +
    ggplot2::labs(x = "Year", y = paste0("Joint indicator (", mx$scale, ")")) + .th()
  if(!is.null(ref)) p1 <- p1 + ggplot2::geom_hline(yintercept = ref, linetype = 2, colour = "darkgreen")
  if(is.null(mx$prop)) return(p1)
  pr <- mx$prop; pr$threshold <- factor(pr$threshold); cols <- stats::setNames(.cols(nlevels(pr$threshold)), levels(pr$threshold))
  p2 <- ggplot2::ggplot(pr, ggplot2::aes(.data$year, .data$mu, colour = .data$threshold, fill = .data$threshold)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lci, ymax = .data$uci), alpha = 0.15, colour = NA) +
    ggplot2::geom_line(linewidth = 0.7) +
    ggplot2::scale_colour_manual(values = cols) + ggplot2::scale_fill_manual(values = cols) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) + .sx() +
    ggplot2::labs(x = "Year", y = "Proportion above threshold") + .th() + ggplot2::theme(legend.position = "right")
  list(indicator = p1, proportion = p2)
}
