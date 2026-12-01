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
#' `backcast.na = year` (as JARA) leaves out a component only in years before both its first observation and the given
#' year, so later missing years are still filled by the state-space predictions.
#' With `threshold` the function also returns the proportion of components above the threshold (e.g. the proportion
#' of stocks with B/BMSY > 1, or with F/FMSY > 1).
#' @param fit a [jara2()] fit with more than one component, or a named list of fits (runs, e.g. one per quantity:
#'   `list("F/Fmsy" = fitf, "B/Bmsy" = fitb)`); `threshold`, `direction`, `scale` and `coverage` can then be given per run
#'   (vectors or lists, recycled)
#' @param scale `"geomean"` (default), `"mean"` or `"median"` across components
#' @param bootstrap resample components in each draw
#' @param coverage `"all"` or `"observed"` (see Details)
#' @param backcast.na optional year: components enter the indicator before this year only from their first observation
#' @param threshold optional value(s); proportion of components above (or below) each
#' @param direction `"above"` (e.g. B > BMSY) or `"below"` (e.g. F < FMSY): the side of `threshold` whose proportion is
#'   returned
#' @param years years to return (default the data years)
#' @param seed random seed for the bootstrap
#' @return for one fit, a list of class `jr2mixed`: `trj` (joint indicator by year: median, credible interval `lci`-`uci`, 50\%
#'   interval `l50`-`u50`, number of components `n`, and `obs`, the indicator of the observations of that year), `prop`
#'   (proportion above each threshold, with the observed proportion `obs`, if thresholds are given), and the draws
#'   (`draws`, `prop.draws`); for a list of fits, a named list of them (class `jr2mixedlist`) for [jrplot_mixed()]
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
                      backcast.na = NULL, threshold = NULL, direction = c("above", "below"), years = NULL, seed = 1){
  if(is.list(fit) && !inherits(fit, "jara2")){            # a named list of fits (runs): one joint indicator per run
    if(!all(vapply(fit, inherits, TRUE, "jara2"))) stop("fit must be a jara2 fit or a list of jara2 fits", call. = FALSE)
    nm <- names(fit); if(is.null(nm) || any(nm == "")) stop("give the list of fits names (one per run)", call. = FALSE)
    if(missing(scale)) scale <- "geomean"
    if(missing(coverage)) coverage <- "all"
    if(missing(direction)) direction <- "above"
    per <- function(x, i) if(is.list(x)) x[[(i - 1) %% length(x) + 1]] else if(length(x)) x[(i - 1) %% length(x) + 1] else NULL
    out <- lapply(seq_along(fit), function(i)
      jr2_mixed(fit[[i]], scale = per(scale, i) %||% "geomean", bootstrap = bootstrap, coverage = per(coverage, i) %||% "all",
                backcast.na = backcast.na, threshold = per(threshold, i), direction = per(direction, i) %||% "above",
                years = years, seed = seed))
    return(structure(stats::setNames(out, nm), class = "jr2mixedlist"))
  }
  scale <- match.arg(scale); coverage <- match.arg(coverage); direction <- match.arg(direction)
  if(is.null(years)) years <- fit$yr
  nK <- length(fit$components)
  if(nK < 2) stop("jr2_mixed needs a fit with more than one component", call. = FALSE)
  cr <- fit$settings$credibility
  tt <- match(years, fit$pyr); if(anyNA(tt)) stop("years outside the fitted years", call. = FALSE)
  X <- exp(fit$draws$XA[, , tt, drop = FALSE])                 # draws x components x years
  nd <- dim(X)[1]
  if(coverage == "observed" || !is.null(backcast.na)){
    long <- fit$data$long; ck <- fit$data$comp[long$i]
    rng <- t(vapply(seq_len(nK), function(k) range(long$year[ck == k]), numeric(2)))
    for(k in seq_len(nK)){
      out <- if(coverage == "observed") years < rng[k, 1] | years > rng[k, 2] else rep(FALSE, length(years))
      if(!is.null(backcast.na)) out <- out | (years < backcast.na & years < rng[k, 1])   # JARA backcast.na
      X[, k, out] <- NA
    }
  }
  .jr2_local_seed(seed)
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
      P[j, ok, h] <- colMeans(if(direction == "above") Xj[, ok, drop = FALSE] > threshold[h] else Xj[, ok, drop = FALSE] < threshold[h],
                              na.rm = TRUE)
  }
  q <- apply(J, 2, .qs, cr = cr)
  q50 <- apply(J, 2, stats::quantile, c(0.25, 0.75), na.rm = TRUE)
  trj <- data.frame(year = years, mu = q[2, ], lci = q[1, ], uci = q[3, ], l50 = q50[1, ], u50 = q50[2, ],
                    n = colSums(is.finite(matrix(X[1, , ], nK))))
  # observed indicator and proportions in each year (assessed components only), as JARA's mixed.trend()
  long <- fit$data$long; lq <- apply(fit$draws$logq, 2, stats::median); v <- long$obs/exp(lq[long$i])
  trj$obs <- vapply(years, function(y){ w <- long$year == y; if(any(w)) agg(v[w]) else NA_real_ }, 0)
  prop <- NULL
  if(!is.null(threshold)) prop <- do.call(rbind, lapply(seq_along(threshold), function(h){
    qp <- apply(P[, , h, drop = FALSE][, , 1], 2, .qs, cr = cr)
    qp50 <- apply(P[, , h, drop = FALSE][, , 1], 2, stats::quantile, c(0.25, 0.75), na.rm = TRUE)
    data.frame(threshold = threshold[h], direction = direction, year = years, mu = qp[2, ], lci = qp[1, ], uci = qp[3, ], l50 = qp50[1, ], u50 = qp50[2, ],
               obs = vapply(years, function(y){ w <- long$year == y
                 if(any(w)) mean(if(direction == "above") v[w] > threshold[h] else v[w] < threshold[h]) else NA_real_ }, 0))
  }))
  structure(list(trj = trj, prop = prop, draws = J, prop.draws = P, scale = scale, bootstrap = bootstrap,
                 coverage = coverage, threshold = threshold, direction = direction, components = fit$components),
            class = "jr2mixed")
}

#' Plot joint indicators
#'
#' `jrplot_mixed()`: the joint indicator of one or several runs (quantities) with its 50\% and outer credible intervals and
#' the observed values of each year (points), as the indicator plots of Winker et al. (2026). Runs are given as a named
#' list of [jr2_mixed()] objects, or as the output of `jr2_mixed()` for a list of fits, and are colour-coded.
#' `type = "median"` plots the joint indicators (e.g. F/FMSY and B/BMSY), `type = "prob"` the proportion of components on
#' the chosen side of each run's threshold (e.g. F < FMSY and B > BMSY, set by `direction` in [jr2_mixed()]).
#' @param mx a [jr2_mixed()] object, or a named list of them (runs)
#' @param type `"median"`, `"prob"`, or `"both"` (a list of two ggplots); `"indicator"` and `"proportion"` are accepted
#'   as synonyms
#' @param ref reference line(s) for `type = "median"` (e.g. 1)
#' @param obs show the observed values
#' @param cols optional colours, one per run
#' @param ... unused
#' @return a ggplot, or a list of two
#' @examples
#' \donttest{
#' data(jrdat)
#' f <- jara2(jrdat$Cape_gannet$I, model.type = "mixed.trends", GL = 18.3, fixed.obsE = 0.1, silent = TRUE)
#' mx <- jr2_mixed(list(above = f, below = f), threshold = 10, direction = c("above", "below"))
#' jrplot_mixed(mx, type = "prob")
#' }
#' @export
jrplot_mixed <- function(mx, type = c("both", "median", "prob", "indicator", "proportion"), ref = NULL, obs = TRUE,
                         cols = NULL, ...){
  type <- match.arg(type); type <- c(indicator = "median", proportion = "prob")[type] %|na|% type
  ml <- if(inherits(mx, "jr2mixed")) list(Indicator = mx) else mx
  if(is.null(names(ml))) names(ml) <- paste("Run", seq_along(ml))
  pal <- function(lab) stats::setNames(if(!is.null(cols)) rep_len(cols, length(lab)) else if(length(lab) == 1) "black" else
    if(length(lab) == 2) c("black", "darkgreen") else if(length(lab) <= 4) c("black", "darkgreen", "darkorange", "blue")[seq_along(lab)]
    else JABBA3::jb3cols(length(lab)), lab)
  one <- function(d, ylab, refl, lab){
    d$run <- factor(d$run, lab); cl <- pal(lab)
    p <- ggplot2::ggplot(d, ggplot2::aes(.data$year, .data$mu, colour = .data$run, fill = .data$run)) +
      ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lci, ymax = .data$uci), alpha = 0.15, colour = NA) +
      ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$l50, ymax = .data$u50), alpha = 0.25, colour = NA) +
      ggplot2::geom_line(linewidth = 0.6)
    if(obs && "obs" %in% names(d)) p <- p + ggplot2::geom_point(ggplot2::aes(y = .data$obs), shape = 21, fill = "white", size = 1.4)
    if(!is.null(refl)) p <- p + ggplot2::geom_hline(yintercept = refl, linetype = 2, colour = "grey30")
    p + ggplot2::scale_colour_manual(values = cl, name = NULL) + ggplot2::scale_fill_manual(values = cl, name = NULL) +
      ggplot2::expand_limits(y = 0) + .sx() + ggplot2::labs(x = "Year", y = ylab) + .th() + ggplot2::theme(legend.position = "right")
  }
  p1 <- p2 <- NULL
  if(type != "prob")
    p1 <- one(do.call(rbind, lapply(names(ml), function(n) data.frame(run = n, ml[[n]]$trj))),
              if(length(ml) == 1) paste0("Joint indicator (", ml[[1]]$scale, ")") else "Ratio", ref, names(ml))
  hasp <- vapply(ml, function(m) !is.null(m$prop), TRUE)
  if(type == "prob" && !any(hasp)) stop("no thresholds: use jr2_mixed(threshold = )", call. = FALSE)
  if(type != "median" && any(hasp)){
    pd <- do.call(rbind, lapply(names(ml)[hasp], function(n){ pr <- ml[[n]]$prop
      data.frame(run = paste0(n, ifelse(pr$direction == "below", " < ", " > "), pr$threshold), pr) }))
    p2 <- one(pd, "Proportion", c(0.25, 0.5, 0.75), unique(pd$run)) + ggplot2::scale_y_continuous(limits = c(0, 1))
  }
  if(type == "median") return(p1)
  if(type == "prob") return(p2)
  if(is.null(p2)) p1 else list(median = p1, prob = p2)
}

`%|na|%` <- function(a, b) if(is.na(a)) b else unname(a)
`%||%` <- function(a, b) if(is.null(a)) b else a
