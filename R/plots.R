# JARA2 graphics in the JABBA3 style (theme_jabba3, jb3cols, scale_x_year). The index and trend plots are the JABBA3
# functions themselves (jb3.R); this file has the population and Red List plots that JABBA3 does not have.

.iucn_cols <- c(CR = "#D81E05", EN = "#FC7F3F", VU = "#F9E814", NT = "#CCE226", LC = "#60C659")
.th <- function(base_size = 11) JABBA3::theme_jabba3(base_size)
.cols <- function(n) if(n <= 1) "dodgerblue" else JABBA3::jb3cols(n)
.sx <- function(...) JABBA3::scale_x_year(...)
.inside <- function() ggplot2::theme(legend.position = "inside", legend.position.inside = c(0.99, 0.99),
                                     legend.justification = c(1, 1),
                                     legend.background = ggplot2::element_rect(fill = "white", colour = NA))
.z <- function(fit) stats::qnorm(1 - (1 - fit$settings$credibility)/2)

# expected rate of change per draw (draws x transitions 2..n) for component k: drift, covariates, bias correction
.jr2_mrate <- function(fit, k = 1){
  dr <- fit$draws; dat <- fit$dat; n <- fit$n
  s <- dr$sdp[, dat$sk[k]]
  m <- dr$mu[, (k - 1)*dat$nb + dat$rb[2:n], drop = FALSE] - dat$bc*0.5*s^2
  if(isTRUE(dat$ncov > 0)) m <- m + dr$ceff
  m
}

# process deviations per draw: data.frame(component, year, est, lci, uci)
.jr2_procdev <- function(fit){
  dr <- fit$draws; dat <- fit$dat; n <- fit$n; cr <- fit$settings$credibility
  if(n < 2) return(NULL)
  do.call(rbind, lapply(seq_along(fit$components), function(k){
    X <- matrix(dr$XA[, k, seq_len(n)], nrow(dr$XA))
    m <- .jr2_mrate(fit, k)
    e <- X[, 2:n, drop = FALSE] - X[, 1:(n - 1), drop = FALSE] - m
    q <- apply(e, 2, .qs, cr = cr)
    data.frame(component = fit$components[k], year = fit$yr[2:n], est = q[2, ], lci = q[1, ], uci = q[3, ])
  }))
}

#' JARA2 population and Red List plots
#'
#' Plots of the population trajectory and the Red List assessment, in the JABBA3 style. The index and trend
#' diagnostics are the JABBA3 functions ([jrplots_jb3]); [jaraplot2()] (and `plot(fit)`) combines both.
#'
#' - `jrplot_indices()`: observed indices with 95\% intervals from the input SEs
#' - `jrplot_poptrj()`: population trajectory with credible interval, projection and the 1-3 GL marks back from the last data year; relative models show the q-scaled observations by index
#' - `jrplot_components()`: census and mixed models: trajectory of each component with its observations
#' - `jrplot_rate()`: annual rate of change of the population by year
#' - `jrplot_changes()`: posteriors of the mean annual rate of change over all years and the last 1, 2 and 3 GL
#' - `jrplot_procdev()`: process deviations
#' - `jrplot_iucn()`: posterior of the change over the assessment window on the IUCN category bands
#' - `jrplot_criteria()`: category probabilities for each criterion evaluated, with the status
#' - `jrplot_rolling()`: change over the assessment window for every end year (`jr2_rolling()`) on the IUCN bands
#' - `jrplot_timeblock()`: posteriors of the mean annual rate of change in each time block ([jr2_timeblock()]); block
#'   boundaries are marked in `jrplot_poptrj()` and `jrplot_rate()`, which also shows the block means (dark red)
#' @param fit a [jara2()] fit (or index data for `jrplot_indices`, see [jr2_data()])
#' @param log plot on log scale
#' @param projection show the projection years
#' @param obs show the q-scaled observations (relative models)
#' @param stacked census models: the component trajectories as stacked areas under the total (data years)
#' @param overlay `jrplot_components`: all components in one panel (log scale) instead of one panel each
#' @param criterion IUCN criterion
#' @param NT show the Near Threatened band
#' @param labels `jrplot_iucn()`: `"bands"` (default; category and probability written on each band) or `"legend"`
#' @param ... unused
#' @return a ggplot
#' @name jrplots
#' @examples
#' data(jrdat)
#' fit <- jara2(jrdat$Yellowspot_skate$I, jrdat$Yellowspot_skate$SE, GL = 12, silent = TRUE)
#' jrplot_poptrj(fit)
#' jrplot_iucn(fit)
#' jrplot_rolling(fit)
NULL

#' @rdname jrplots
#' @export
jrplot_indices <- function(fit, log = FALSE, ...){
  d <- if(inherits(fit, "jara2")) fit$data else jr2_data(fit)
  l <- d$long; l$index <- factor(l$index, d$indices)
  l$lo <- l$obs*exp(-1.96*l$se); l$hi <- l$obs*exp(1.96*l$se)
  ni <- length(d$indices)
  p <- ggplot2::ggplot(l, ggplot2::aes(.data$year, .data$obs, colour = .data$index)) +
    ggplot2::geom_line(linewidth = 0.4) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$lo, ymax = .data$hi), width = 0, linewidth = 0.4) +
    ggplot2::geom_point(ggplot2::aes(fill = .data$index), shape = 21, colour = "grey20", size = 1.8) +
    ggplot2::scale_colour_manual(values = .cols(ni), name = NULL) + ggplot2::scale_fill_manual(values = .cols(ni), name = NULL) +
    .sx() + ggplot2::labs(x = "Year", y = "Index") + .th()
  if(ni > 8) p <- p + ggplot2::facet_wrap(~index, scales = "free_y") + ggplot2::theme(legend.position = "none")
  if(log) p + ggplot2::scale_y_log10() else p + ggplot2::expand_limits(y = 0)
}

#' @rdname jrplots
#' @export
jrplot_poptrj <- function(fit, projection = TRUE, obs = TRUE, stacked = FALSE, ...){
  if(stacked && fit$model.type == "census") return(.poptrj_stacked(fit))
  tr <- fit$trj[fit$trj$name == "total", ]
  last <- max(fit$yr); GL <- fit$GL
  ia <- fit$iucn$table[fit$iucn$table$criterion %in% c("A2", "A1"), ][1, ]
  xmax <- if(projection) max(last + 1, if(!is.na(ia$end)) ceiling(ia$end) + 1 else last) else last
  tr <- tr[tr$year <= xmax, ]
  fi <- tr[tr$estimation == "fit", ]; pr <- tr[tr$year >= last, ]
  p <- ggplot2::ggplot(fi, ggplot2::aes(.data$year, .data$mu)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lci, ymax = .data$uci), fill = "grey45", alpha = 0.35)
  if(projection && nrow(pr) > 1)
    p <- p + ggplot2::geom_ribbon(data = pr, ggplot2::aes(ymin = .data$lci, ymax = .data$uci), fill = "dodgerblue", alpha = 0.15) +
      ggplot2::geom_line(data = pr, colour = "dodgerblue", linewidth = 0.6, linetype = 2)
  p <- p + ggplot2::geom_line(linewidth = 0.6) + .tb_layers(fit)
  gl <- data.frame(year = last - (1:3)*GL, lab = paste0(1:3, "GL")); gl <- gl[gl$year >= min(fit$yr), ]
  if(nrow(gl)) p <- p + ggplot2::geom_vline(data = gl, ggplot2::aes(xintercept = .data$year), colour = "grey40", linetype = 3) +
    ggplot2::geom_label(data = gl, ggplot2::aes(x = .data$year, y = Inf, label = .data$lab), vjust = 1.2, size = 2.5,
                        fill = "white", linewidth = 0, label.padding = ggplot2::unit(0.1, "lines"), colour = "grey30")
  if(obs && fit$model.type == "relative"){
    f <- fit$fits; lq <- apply(fit$draws$logq, 2, stats::median)
    f$value <- f$obs/exp(lq[match(f$name, fit$indices)]); f$name <- factor(f$name, fit$indices)
    p <- p + ggplot2::geom_point(data = f, ggplot2::aes(.data$year, .data$value, fill = .data$name), shape = 21, size = 1.6,
                                 colour = "grey20", inherit.aes = FALSE) +
      ggplot2::scale_fill_manual(values = stats::setNames(.cols(length(fit$indices)), fit$indices), name = NULL)
  }
  p <- p + ggplot2::expand_limits(y = 0) + .sx() +
    ggplot2::labs(x = "Year", y = if(fit$model.type == "census") "Population size" else "Relative abundance") + .th()
  if(obs && fit$model.type == "relative") p + .inside() else p
}

#' @rdname jrplots
#' @export
jrplot_components <- function(fit, projection = FALSE, overlay = FALSE, ...){
  if(fit$model.type == "relative") stop("components are defined for census and mixed.trends models", call. = FALSE)
  tr <- fit$trj[fit$trj$name != "total", ]; if(!projection) tr <- tr[tr$estimation == "fit", ]
  if(overlay){
    tr$name <- factor(tr$name, fit$components); nk <- length(fit$components)
    return(ggplot2::ggplot(tr, ggplot2::aes(.data$year, .data$mu, colour = .data$name)) + ggplot2::geom_line(linewidth = 0.6) +
             ggplot2::scale_colour_manual(values = .cols(nk), name = NULL) + ggplot2::scale_y_log10() + .sx() +
             ggplot2::labs(x = "Year", y = "Abundance (log scale)") + .th() + ggplot2::theme(legend.position = "right"))
  }
  tt <- fit$trj[fit$trj$name == "total", ]; if(!projection) tt <- tt[tt$estimation == "fit", ]
  tt$name <- if(fit$model.type == "census") "Total" else "Geometric mean"
  d <- rbind(tr, tt); d$name <- factor(d$name, c(fit$components, unique(tt$name)))
  f <- fit$fits; lq <- apply(fit$draws$logq, 2, stats::median)
  f$value <- f$obs/exp(lq[match(f$name, fit$indices)])
  f$name <- factor(fit$components[fit$data$comp[match(f$name, fit$indices)]], levels(d$name))
  ggplot2::ggplot(d, ggplot2::aes(.data$year, .data$mu)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lci, ymax = .data$uci), fill = "grey75", alpha = 0.6) +
    ggplot2::geom_line(linewidth = 0.7) +
    ggplot2::geom_point(data = f, ggplot2::aes(.data$year, .data$value), shape = 21, fill = "white") +
    ggplot2::facet_wrap(~name, scales = "free_y") + ggplot2::expand_limits(y = 0) + .sx() +
    ggplot2::labs(x = "Year", y = "Abundance") + .th()
}

#' @rdname jrplots
#' @export
jrplot_rate <- function(fit, ...){
  L <- fit$draws$logN[, seq_len(fit$n), drop = FALSE]
  r <- 100*(exp(L[, -1, drop = FALSE] - L[, -ncol(L), drop = FALSE]) - 1)
  q <- apply(r, 2, .qs, cr = fit$settings$credibility)
  d <- data.frame(year = fit$yr[-1], est = q[2, ], lci = q[1, ], uci = q[3, ], pr = colMeans(r > 0))
  tb <- if(length(fit$settings$timeblock)) jr2_timeblock(fit) else NULL
  ggplot2::ggplot(d, ggplot2::aes(.data$year, .data$est)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lci, ymax = .data$uci), fill = "grey45", alpha = 0.35) +
    (if(!is.null(tb)) list(
      ggplot2::geom_rect(data = tb, ggplot2::aes(xmin = .data$start, xmax = .data$end, ymin = .data$lci, ymax = .data$uci),
                         inherit.aes = FALSE, fill = "darkred", alpha = 0.2),
      ggplot2::geom_segment(data = tb, ggplot2::aes(x = .data$start, xend = .data$end, y = .data$rate, yend = .data$rate),
                            inherit.aes = FALSE, colour = "darkred", linewidth = 1),
      .tb_layers(fit))) +
    ggplot2::geom_hline(yintercept = 0, linetype = 2) + ggplot2::geom_line(linewidth = 0.6) +
    ggplot2::geom_point(ggplot2::aes(fill = .data$pr), shape = 21, size = 1.6) +
    ggplot2::scale_fill_gradient2(low = "#d50102", mid = "white", high = "#1a9850", midpoint = 0.5, limits = c(0, 1),
                                  name = "Pr(increase)") +
    .sx() + ggplot2::labs(x = "Year", y = "Annual rate of change (%)") + .th() + ggplot2::theme(legend.position = "right")
}

#' @rdname jrplots
#' @export
jrplot_changes <- function(fit, ...){
  r <- fit$rates
  lab <- c(r.All.yrs = "All years", r.1GL = "1 GL", r.2GL = "2 GL", r.3GL = "3 GL")
  l <- do.call(rbind, lapply(names(r), function(nm) data.frame(window = lab[[nm]], x = 100*(exp(r[[nm]]) - 1))))
  l$window <- factor(l$window, lab[names(r)]); cols <- stats::setNames(.cols(nlevels(l$window)), levels(l$window))
  ggplot2::ggplot(l, ggplot2::aes(.data$x, colour = .data$window, fill = .data$window)) +
    ggplot2::geom_density(alpha = 0.35, adjust = 1.5) + ggplot2::geom_vline(xintercept = 0, linewidth = 0.8) +
    ggplot2::scale_fill_manual(values = cols, name = NULL) + ggplot2::scale_colour_manual(values = cols, name = NULL) +
    ggplot2::labs(x = "Mean annual rate of change (%)", y = "Density") + .th() + ggplot2::theme(legend.position = "right")
}

#' @rdname jrplots
#' @export
jrplot_procdev <- function(fit, ...){
  d <- .jr2_procdev(fit); d$component <- factor(d$component, fit$components)
  nk <- length(fit$components)
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$year, .data$est)) + ggplot2::geom_hline(yintercept = 0, linetype = 2)
  p <- if(nk == 1) p + ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lci, ymax = .data$uci), fill = "grey45", alpha = 0.35) +
    ggplot2::geom_line(linewidth = 0.6) else
    p + ggplot2::geom_line(ggplot2::aes(colour = .data$component), linewidth = 0.6) +
    ggplot2::scale_colour_manual(values = .cols(nk), name = NULL)
  p + .sx() + ggplot2::labs(x = "Year", y = "log scale") + .th()
}

#' @rdname jrplots
#' @export
jrplot_iucn <- function(fit, criterion = NULL, NT = FALSE, labels = c("bands", "legend"), ...){
  labels <- match.arg(labels)
  iu <- if(NT && !isTRUE(fit$iucn$NT)) jr2_iucn(fit, names(fit$iucn$change), NT = TRUE) else fit$iucn
  if(is.null(criterion)) criterion <- names(iu$change)[1]
  x <- iu$change[[criterion]]; x <- x[is.finite(x)]
  tb <- iu$table[iu$table$criterion == criterion, ]
  th <- iucn_thresholds(criterion, NT)
  xmax <- min(max(30, stats::quantile(x, 0.99)), 1000)
  den <- stats::density(x, adjust = 2, from = -100, to = xmax)
  dd <- data.frame(x = den$x, y = den$y); ymax <- max(dd$y)*1.1
  cats <- c(names(th), "LC")
  bands <- data.frame(cat = factor(cats, cats), xmin = c(-100, th), xmax = c(th, xmax))
  lab <- paste0(cats, " (", round(unlist(tb[cats])), "%)")
  ymax <- if(labels == "bands") max(dd$y)*1.3 else ymax                 # headroom for the band labels
  bands$mid <- (bands$xmin + bands$xmax)/2
  bands$txt <- paste0(cats, "\n", round(unlist(tb[cats])), "%")
  p <- ggplot2::ggplot() +
    ggplot2::geom_rect(data = bands, ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax, ymin = 0, ymax = ymax, fill = .data$cat), alpha = 0.85) +
    ggplot2::geom_area(data = dd, ggplot2::aes(.data$x, .data$y), fill = "grey45", colour = "black", alpha = 0.6, linewidth = 0.4) +
    ggplot2::geom_vline(xintercept = tb$change, linetype = 2) +
    ggplot2::annotate("label", x = min(max(tb$change, -80), xmax - 20), y = ymax*if(labels == "bands") 0.72 else 0.95,
                      size = 2.8, fill = "white",
                      label = paste0("Change = ", ifelse(tb$change > 0, "+", ""), round(tb$change, 1), "%"))
  if(labels == "bands"){
    if(all(bands$xmax - bands$xmin >= 0.07*(xmax + 100)))
      p <- p + ggplot2::geom_text(data = bands, ggplot2::aes(.data$mid, ymax*0.97, label = .data$txt), vjust = 1,
                                  size = 2.7, lineheight = 0.85, fontface = "bold", colour = "grey15")
    else p <- p + ggplot2::annotate("label", x = xmax, y = ymax*0.97, hjust = 1.03, vjust = 1, size = 2.6, fill = "white",
                                    linewidth = 0, label = paste(paste0(cats, " ", round(unlist(tb[cats])), "%"), collapse = "  "))
  }
  p +
    ggplot2::scale_fill_manual(values = .iucn_cols[cats], labels = lab, name = NULL,
                               guide = if(labels == "bands") "none" else "legend") +
    ggplot2::scale_x_continuous(expand = c(0, 0)) + ggplot2::scale_y_continuous(expand = c(0, 0)) +
    ggplot2::labs(x = paste0("Change (%), ", criterion, ": ", round(tb$start), "-", round(tb$end)), y = "Density") +
    .th() + ggplot2::theme(legend.position = "right", panel.grid.major = ggplot2::element_blank())
}

#' @rdname jrplots
#' @export
jrplot_criteria <- function(fit, NT = FALSE, ...){
  iu <- if(NT && !isTRUE(fit$iucn$NT)) jr2_iucn(fit, names(fit$iucn$change), NT = TRUE) else fit$iucn
  tb <- iu$table; cats <- intersect(names(.iucn_cols), names(tb))
  l <- do.call(rbind, lapply(cats, function(cc) data.frame(criterion = tb$criterion, cat = cc, p = tb[[cc]])))
  l$cat <- factor(l$cat, rev(cats)); l$criterion <- factor(l$criterion, rev(tb$criterion))
  st <- data.frame(criterion = factor(tb$criterion, levels(l$criterion)), status = tb$status)
  ggplot2::ggplot(l, ggplot2::aes(.data$criterion, .data$p, fill = .data$cat)) +
    ggplot2::geom_col(width = 0.7, colour = "white", linewidth = 0.4) +
    ggplot2::geom_text(data = st, ggplot2::aes(x = .data$criterion, y = 103, label = .data$status), inherit.aes = FALSE,
                       hjust = 0, size = 3, fontface = "bold") +
    ggplot2::scale_fill_manual(values = .iucn_cols[cats], breaks = cats, name = NULL) +
    ggplot2::scale_y_continuous(limits = c(0, 115), breaks = seq(0, 100, 25), expand = c(0, 0)) +
    ggplot2::coord_flip() + ggplot2::labs(x = NULL, y = "Probability (%)") + .th() +
    ggplot2::theme(legend.position = "bottom", panel.grid.major.y = ggplot2::element_blank())
}

#' @rdname jrplots
#' @export
jrplot_rolling <- function(fit, criterion = "A2", ...){
  d <- jr2_rolling(fit, criterion)
  if(is.null(d) || !nrow(d)) stop("no complete assessment window", call. = FALSE)
  th <- iucn_thresholds(criterion); cats <- c(names(th), "LC")
  ymax <- min(max(30, max(d$uci, na.rm = TRUE)), 1000)
  bands <- data.frame(cat = factor(cats, cats), ymin = c(-100, th), ymax = c(th, ymax))
  last <- max(fit$yr)
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$end, .data$change)) +
    ggplot2::geom_rect(data = bands, ggplot2::aes(xmin = -Inf, xmax = Inf, ymin = .data$ymin, ymax = .data$ymax, fill = .data$cat),
                       alpha = 0.5, inherit.aes = FALSE) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = pmax(.data$lci, -100), ymax = pmin(.data$uci, ymax)), fill = "grey45", alpha = 0.35) +
    (if(any(!d$projected)) ggplot2::geom_line(data = d[!d$projected, ], linewidth = 0.6)) +
    (if(any(d$end >= last)) ggplot2::geom_line(data = d[d$end >= last, ], linewidth = 0.6, linetype = 2)) +
    ggplot2::geom_vline(xintercept = last, colour = "grey30", linewidth = 0.3) +
    ggplot2::scale_fill_manual(values = .iucn_cols[cats], name = NULL) +
    ggplot2::scale_y_continuous(expand = c(0, 0)) + ggplot2::coord_cartesian(ylim = c(-100, ymax)) +
    .sx() + ggplot2::labs(x = "End year of the window", y = paste0("Change over ", round(stats::median(.jr2_W(fit)), 1), " years (%)")) +
    .th() + ggplot2::theme(legend.position = "right")
  p
}

#' @rdname jrplots
#' @export
jrplot_timeblock <- function(fit, ...){
  tb <- jr2_timeblock(fit); d <- attr(tb, "draws")
  lab <- paste0(tb$block, " (P(increase) = ", sprintf("%.2f", tb$P.increase), ")")
  l <- do.call(rbind, lapply(seq_len(nrow(tb)), function(b) data.frame(block = lab[b], x = d[, b])))
  l$block <- factor(l$block, lab); cols <- stats::setNames(.cols(nrow(tb)), lab)
  pk <- do.call(rbind, lapply(seq_len(nrow(tb)), function(b){ den <- stats::density(d[, b], adjust = 1.5)
    data.frame(block = lab[b], x = den$x[which.max(den$y)], y = max(den$y),
               txt = paste0(tb$block[b], "\nP(inc) = ", sprintf("%.2f", tb$P.increase[b]))) }))
  pk$block <- factor(pk$block, lab)
  ggplot2::ggplot(l, ggplot2::aes(.data$x, colour = .data$block, fill = .data$block)) +
    ggplot2::geom_density(alpha = 0.35, adjust = 1.5) + ggplot2::geom_vline(xintercept = 0, linewidth = 0.8) +
    ggplot2::geom_label(data = pk, ggplot2::aes(.data$x, .data$y, label = .data$txt, colour = .data$block), fill = "white",
                        vjust = -0.15, size = 2.6, lineheight = 0.85, linewidth = 0.3, show.legend = FALSE) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(c(0, 0.28))) +
    ggplot2::scale_fill_manual(values = cols, name = NULL) + ggplot2::scale_colour_manual(values = cols, name = NULL) +
    ggplot2::labs(x = "Mean annual rate of change (%)", y = "Density") + .th() + ggplot2::theme(legend.position = "none")
}

#' Rates of change by time block
#'
#' For a fit with `timeblock` year(s): the mean annual rate of change of the population (%) in each block, from the
#' posterior draws of the population total (the mean log change between the first and last year of the block), with
#' its credible interval and the probability of an increase, and the probability that the rate increased from each
#' block to the next (e.g. after a management measure, as in Pacoureau et al. 2023). Without time blocks the whole
#' series is one block.
#' @param fit a [jara2()] fit
#' @return data.frame(block, start, end, rate, lci, uci, P.increase, P.faster) with the draws in attribute "draws"
#' @examples
#' data(jrdat)
#' s <- jrdat$SmoothhoundShark
#' fit <- jara2(s$I, s$SE, GL = 13.7, timeblock = c(1998, 2008), silent = TRUE)
#' jr2_timeblock(fit)
#' @export
jr2_timeblock <- function(fit){
  yrs <- fit$yr; tbk <- fit$settings$timeblock
  b0 <- c(min(yrs), tbk); b1 <- c(tbk, max(yrs))                  # block b covers the changes from b0 to b1
  L <- fit$draws$logN; pos <- function(y) match(y, fit$pyr)
  D <- sapply(seq_along(b0), function(b) 100*(exp((L[, pos(b1[b])] - L[, pos(b0[b])])/(b1[b] - b0[b])) - 1))
  D <- matrix(D, nrow(L))
  q <- apply(D, 2, .qs, cr = fit$settings$credibility)
  out <- data.frame(block = .tb_lab(yrs, tbk), start = b0, end = b1, rate = q[2, ], lci = q[1, ], uci = q[3, ],
                    P.increase = colMeans(D > 0), P.faster = c(NA, if(ncol(D) > 1) colMeans(D[, -1, drop = FALSE] > D[, -ncol(D), drop = FALSE])))
  attr(out, "draws") <- D
  out
}

#' Effect of time block breaks on the rate of change
#'
#' The change in the mean rate of change across each `timeblock` year (the "effect", as JARA's `mean.dr`): the rate
#' of the block after minus the rate of the block before, on the log scale, expressed as % change in the annual rate,
#' \eqn{100(e^{r_{b+1} - r_b} - 1)}, with its credible interval and the probability of a positive effect (a higher
#' rate of change after the break, e.g. after a management measure). For models with one component (relative indices)
#' the rates are the estimated drifts of the blocks (JARA's effect); for census and mixed models, with one drift per
#' component, they are the mean rates of change of the population total in each block.
#' `jrplot_tbeffect()` plots the posterior of each effect with its median and P(effect > 0).
#' @param fit a [jara2()] fit with `timeblock`
#' @return `jr2_tbeffect()`: data.frame(break.year, before, after, effect, lci, uci, P.positive) with the draws (%) in
#'   attribute "draws"; `jrplot_tbeffect()`: a ggplot
#' @examples
#' data(jrdat)
#' s <- jrdat$SmoothhoundShark
#' fit <- jara2(s$I, s$SE, GL = 13.7, timeblock = c(1998, 2008), silent = TRUE)
#' jr2_tbeffect(fit)
#' jrplot_tbeffect(fit)
#' @export
jr2_tbeffect <- function(fit){
  tbk <- fit$settings$timeblock
  if(!length(tbk)) stop("no timeblock in this fit", call. = FALSE)
  nb <- length(tbk) + 1; lab <- .tb_lab(fit$yr, tbk)
  R <- if(length(fit$components) == 1) fit$draws$mu[, seq_len(nb), drop = FALSE] else {
    tb <- jr2_timeblock(fit); log(1 + attr(tb, "draws")/100) }
  E <- 100*(exp(R[, -1, drop = FALSE] - R[, -nb, drop = FALSE]) - 1)
  q <- apply(E, 2, .qs, cr = fit$settings$credibility)
  out <- data.frame(break.year = tbk, before = lab[-nb], after = lab[-1], effect = q[2, ], lci = q[1, ], uci = q[3, ],
                    P.positive = colMeans(E > 0))
  attr(out, "draws") <- E
  out
}

#' @rdname jr2_tbeffect
#' @export
jrplot_tbeffect <- function(fit){
  ef <- jr2_tbeffect(fit); E <- attr(ef, "draws")
  lab <- paste0("Break ", ef$break.year, " (", ef$before, " to ", ef$after, ")")
  lo <- stats::quantile(E, 0.001); hi <- stats::quantile(E, 0.999)
  d <- do.call(rbind, lapply(seq_len(ncol(E)), function(j){ den <- stats::density(E[, j], adjust = 2, from = lo, to = hi)
    data.frame(panel = lab[j], x = den$x, y = den$y) }))
  d$panel <- factor(d$panel, lab); ef$panel <- factor(lab, lab)
  ggplot2::ggplot(d, ggplot2::aes(.data$x, .data$y)) +
    ggplot2::geom_area(fill = "grey70", colour = "black", alpha = 0.6, linewidth = 0.4) +
    ggplot2::geom_vline(xintercept = 0, linetype = 2, colour = "#d50102", linewidth = 0.7) +
    ggplot2::geom_vline(data = ef, ggplot2::aes(xintercept = .data$effect), linewidth = 0.7) +
    ggplot2::geom_label(data = transform(ef, xl = ifelse(effect > 0, -Inf, Inf), hj = ifelse(effect > 0, -0.05, 1.05)),
                        ggplot2::aes(x = .data$xl, y = Inf, hjust = .data$hj,
                                     label = sprintf("P(effect > 0)\n= %.1f%%", 100*.data$P.positive)),
                        vjust = 1.2, size = 2.7, lineheight = 0.85, fill = "white", linewidth = 0) +
    ggplot2::facet_wrap(~panel, scales = "free_y", ncol = 1) + ggplot2::scale_y_continuous(expand = ggplot2::expansion(c(0, 0.05))) +
    ggplot2::labs(x = "Effect change in the rate of change (%)", y = "Density") + .th()
}

# time block boundaries for the trajectory and rate plots
.tb_layers <- function(fit){
  tbk <- fit$settings$timeblock
  if(!length(tbk)) return(NULL)
  list(ggplot2::geom_vline(xintercept = tbk, colour = "darkred", linetype = 4, linewidth = 0.5))
}

#' Retrospective plots
#'
#' `jrplot_retro()`: population trajectories of the retrospective peels with Mohn's rho (as `JABBA3::jbplot_retro()`).
#' `jrplot_retroiucn()`: category probabilities by terminal year of each peel.
#' @param rt a [jr2_retro()] object
#' @param criterion IUCN criterion
#' @param ... unused
#' @return a ggplot
#' @export
jrplot_retro <- function(rt, ...){
  ts <- rt$trj[rt$trj$name == "total" & rt$trj$year <= rt$last - rt$trj$peel, ]
  peels <- sort(unique(ts$peel))
  plab <- ifelse(peels == 0, "Reference", as.character(rt$last - peels))
  ts$run <- factor(plab[match(ts$peel, peels)], levels = plab)
  cols <- stats::setNames(c("black", JABBA3::jb3cols(max(length(peels) - 1, 1))[seq_len(length(peels) - 1)]), plab)
  ends <- ts[stats::ave(ts$year, ts$run, FUN = max) == ts$year & ts$peel > 0, ]
  r0 <- ts[ts$peel == 0, ]; ts$panel <- sprintf("Population\nMohn's rho = %.3f", rt$rho[1])
  ggplot2::ggplot(ts, ggplot2::aes(.data$year, .data$mu, colour = .data$run)) +
    ggplot2::geom_ribbon(data = r0, ggplot2::aes(ymin = .data$lci, ymax = .data$uci), fill = "grey80", colour = NA) +
    ggplot2::geom_line(linewidth = 0.6) + ggplot2::geom_point(data = ends, size = 2) +
    ggplot2::scale_colour_manual(values = cols, name = NULL) + ggplot2::facet_wrap(~panel) +
    ggplot2::expand_limits(y = 0) + .sx() + ggplot2::labs(x = "Year", y = NULL) + .th()
}

#' @rdname jrplot_retro
#' @param style `"density"` (default): for each terminal year, the posterior of the change over the assessment window
#'   as a half-violin coloured by IUCN category, with the status on top (as Grüss et al. 2024, Fig. 4b); `"bars"`:
#'   stacked category probabilities
#' @export
jrplot_retroiucn <- function(rt, criterion = NULL, style = c("density", "bars"), ...){
  style <- match.arg(style)
  if(is.null(criterion)) criterion <- rt$iucn$criterion[1]
  tb <- rt$iucn[rt$iucn$criterion == criterion, ]
  cats <- intersect(names(.iucn_cols), names(tb))
  if(style == "bars"){
    l <- do.call(rbind, lapply(cats, function(cc) data.frame(year = rt$last - tb$peel, cat = cc, p = tb[[cc]])))
    l$cat <- factor(l$cat, rev(cats))
    return(ggplot2::ggplot(l, ggplot2::aes(factor(.data$year), .data$p, fill = .data$cat)) +
      ggplot2::geom_col(width = 0.7, colour = "white", linewidth = 0.4) +
      ggplot2::scale_fill_manual(values = .iucn_cols[cats], breaks = cats, name = NULL) +
      ggplot2::scale_y_continuous(expand = c(0, 0)) +
      ggplot2::labs(x = "Terminal year", y = paste0("Probability (%), ", criterion)) + .th())
  }
  th <- iucn_thresholds(criterion); cn <- c(names(th), "LC")
  ch <- lapply(as.character(sort(rt$peels)), function(pn){ x <- rt$fits[[pn]]$iucn$change[[criterion]]
    if(is.null(x)) x <- jr2_iucn(rt$fits[[pn]], criterion)$change[[criterion]]; x[is.finite(x)] })
  yrs <- rt$last - sort(rt$peels)
  ymax <- max(25, min(100, max(sapply(ch, stats::quantile, 0.975))))   # upper tails beyond are cut, as in Grüss et al.
  grid <- seq(-100, ymax, length.out = 400)
  dens <- lapply(ch, function(x) stats::approx(stats::density(x, adjust = 2, from = -100, to = ymax), xout = grid)$y)
  w <- 0.9/max(unlist(dens), na.rm = TRUE)                        # common scale: half-violins up to 0.9 years wide
  brk <- c(-100, th, ymax)
  poly <- do.call(rbind, lapply(seq_along(yrs), function(j) do.call(rbind, lapply(seq_along(cn), function(k){
    sel <- grid >= brk[k] & grid <= brk[k + 1]; if(sum(sel) < 2) return(NULL)
    yy <- grid[sel]; dd <- dens[[j]][sel]
    data.frame(year = yrs[j], cat = cn[k], grp = paste(j, k), x = c(yrs[j], yrs[j] + dd*w, yrs[j]), y = c(yy[1], yy, yy[length(yy)]))
  }))))
  poly$cat <- factor(poly$cat, rev(cn))
  outl <- do.call(rbind, lapply(seq_along(yrs), function(j) data.frame(year = yrs[j], x = yrs[j] + dens[[j]]*w, y = grid)))
  st <- data.frame(year = rt$last - tb$peel, status = tb$status)
  ggplot2::ggplot() +
    ggplot2::geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
    ggplot2::geom_polygon(data = poly, ggplot2::aes(.data$x, .data$y, group = .data$grp, fill = .data$cat), colour = NA) +
    ggplot2::geom_path(data = outl, ggplot2::aes(.data$x, .data$y, group = .data$year), linewidth = 0.3) +
    ggplot2::geom_segment(data = data.frame(year = yrs), ggplot2::aes(x = .data$year, xend = .data$year, y = -100, yend = ymax),
                          linewidth = 0.3) +
    ggplot2::geom_text(data = st, ggplot2::aes(.data$year + 0.45, ymax, label = .data$status), vjust = -0.4, size = 3) +
    ggplot2::scale_fill_manual(values = .iucn_cols[cn], breaks = cn, name = NULL) +
    ggplot2::scale_y_continuous(limits = c(-100, ymax*1.08), expand = c(0, 0)) +
    ggplot2::scale_x_continuous(breaks = yrs) +
    ggplot2::labs(x = "Terminal year", y = paste0("Change (%), ", criterion)) + .th() +
    ggplot2::theme(panel.grid.major.x = ggplot2::element_blank())
}

#' JARA2 summary plot with selectable panels
#'
#' A grid of panels, as `JABBA3::jabbaplot3()`. `type = "full"` (2 x 3): population trajectory, rate of change over
#' all years and the last 1-3 GL, current and projected state relative to the first years / trend with the q-scaled
#' indices (relative models) or the component trajectories with their observations (census and mixed models), OSA
#' residuals and the IUCN plot. `type = "simple"` (2 x 2): population trajectory (with the q-scaled indices for
#' relative models), rate of change, state and the IUCN plot. For census models the population panel shows the
#' component trajectories as stacked areas under the total (its legend identifies the colours of the components panel).
#' `plot(fit)` calls `jaraplot2(fit)`.
#' @param fit a [jara2()] fit
#' @param type `"full"` (6 panels) or `"simple"` (4 panels); ignored when `panels` is given
#' @param criterion IUCN criterion of the IUCN panel (`"A2"` or `"A1"`; default the first evaluated)
#' @param panels panel names, in order: any of `"poptrj"`, `"poptrj.obs"`, `"rate"`, `"state"`, `"trjobs"`, `"residuals"`, `"iucn"`,
#'   `"changes"`, `"timeblock"`, `"tbeffect"`, `"priorpost"`, `"criteria"`, `"procdev"`, `"jointindex"`, `"components"`, `"fits"`, `"runs"`, `"indices"`,
#'   `"rolling"`
#' @param ncol number of columns
#' @param base_size font size
#' @return a patchwork (or a list of ggplots if patchwork is not installed)
#' @examples
#' data(jrdat)
#' fit <- jara2(jrdat$Yellowspot_skate$I, jrdat$Yellowspot_skate$SE, GL = 12, silent = TRUE)
#' jaraplot2(fit)
#' jaraplot2(fit, type = "simple", criterion = "A1")
#' @export
jaraplot2 <- function(fit, type = c("full", "simple"), criterion = NULL, panels = NULL, ncol = NULL, base_size = 9){
  type <- match.arg(type)
  p1 <- if(fit$model.type == "census") "poptrj.obs" else "poptrj"      # census: stacked components under the total
  if(is.null(panels)) panels <- if(type == "full") c(p1, "changes", "state", "trjobs", "residuals", "iucn") else
    c("poptrj.obs", "changes", "state", "iucn")
  if(is.null(ncol)) ncol <- if(length(panels) <= 4) 2 else 3
  th <- .th(base_size)
  ttl <- function(p, t, legend = "none"){                 # strip title as on the facetted JABBA3 panels
    if(is.data.frame(p$data)) p$data$.panel <- rep(t, nrow(p$data))
    for(i in seq_along(p$layers)) if(is.data.frame(p$layers[[i]]$data)) p$layers[[i]]$data$.panel <- rep(t, nrow(p$layers[[i]]$data))
    p <- p + ggplot2::labs(title = NULL, subtitle = NULL, x = NULL) + ggplot2::facet_wrap(~.panel) + th
    if(inherits(legend, "theme")) p + legend else p + ggplot2::theme(legend.position = legend)
  }
  inside <- .inside()
  bottom <- ggplot2::theme(legend.position = "bottom", legend.direction = "horizontal", legend.title = ggplot2::element_blank(),
                           legend.text = ggplot2::element_text(size = 0.8*base_size),
                           legend.key.size = ggplot2::unit(0.3, "cm"), legend.margin = ggplot2::margin(0, 0, 0, 0),
                           legend.box.margin = ggplot2::margin(-6, 0, 0, 0), legend.spacing.x = ggplot2::unit(2, "pt"))
  rows <- function(k) ggplot2::guides(colour = ggplot2::guide_legend(nrow = ceiling(k/4)),
                                      fill = ggplot2::guide_legend(nrow = ceiling(k/4)))
  crit <- if(is.null(criterion)) names(fit$iucn$change)[1] else criterion
  if(!crit %in% names(fit$iucn$change)) fit$iucn <- jr2_iucn(fit, unique(c(names(fit$iucn$change), crit)))
  ci <- fit$iucn$table[fit$iucn$table$criterion == crit, ]
  one <- function(pn){
    t0 <- if(fit$model.type == "census") "Population" else "Abundance"
    switch(pn,
      poptrj = ttl(jrplot_poptrj(fit, obs = FALSE), t0),
      poptrj.obs = ttl(jrplot_poptrj(fit, obs = TRUE, stacked = TRUE) + (if(fit$model.type == "relative") rows(length(fit$indices))), t0,
                       if(fit$model.type == "relative") bottom else
                         ggplot2::theme(legend.position = "right", legend.text = ggplot2::element_text(size = 6),
                                        legend.key.size = ggplot2::unit(0.25, "cm"))),
      state = ttl(jrplot_state(fit), paste0("State relative to ", if(fit$n >= 3) paste0(fit$yr[1], "-", fit$yr[3]) else fit$yr[1]),
                  bottom),
      trjobs = ttl(jrplot_trjobs(fit) + rows(if(fit$model.type == "relative") length(fit$indices) else length(fit$components)),
                   if(fit$model.type == "relative") "Trend and indices" else "Components",
                   if(fit$model.type == "relative") bottom else "none"),     # census: the Population legend identifies the colours
      rate = ttl(jrplot_rate(fit), "Annual rate of change (%)"),
      changes = ttl(jrplot_changes(fit) + ggplot2::labs(x = "Mean annual rate of change (%)"), "Rate of change", bottom),
      iucn = ttl(jrplot_iucn(fit, crit, labels = "bands") + ggplot2::labs(x = "Change (%)"), paste0("IUCN ", crit, ": ",
             round(ci$start), "-", round(ci$end))),
      criteria = ttl(jrplot_criteria(fit), "IUCN criterion A"),
      rolling = ttl(jrplot_rolling(fit, crit) + ggplot2::labs(y = "Change (%)"),
                    paste0("Change over ", round(stats::median(.jr2_W(fit)), 1), " years by end year")),
      procdev = ttl(jrplot_procdev(fit), "Process deviation"),
      timeblock = ttl(jrplot_timeblock(fit) + ggplot2::labs(x = "Mean annual rate of change (%)"), "Rate of change by time block"),
      tbeffect = jrplot_tbeffect(fit) + ggplot2::labs(x = "Effect change (%)") + th,
      priorpost = jrplot_priorpost(fit) + th,
      residuals = ttl(jrplot_residuals(fit), "OSA residuals"),
      jointindex = ttl(jrplot_jointindex(fit), "Joint index"),
      components = ttl(jrplot_components(fit, overlay = TRUE), "Components", if(length(fit$components) <= 6) .inside() else "none"),
      fits = jrplot_fits(fit) + ggplot2::labs(x = NULL) + th,
      runs = jrplot_runstest(fit) + ggplot2::labs(x = NULL) + th,
      indices = ttl(jrplot_indices(fit) + rows(length(fit$indices)), "Indices", bottom),
      stop("unknown panel: ", pn, call. = FALSE))
  }
  pl <- stats::setNames(lapply(panels, one), panels)
  if(!requireNamespace("patchwork", quietly = TRUE)) return(pl)
  patchwork::wrap_plots(pl, ncol = ncol)
}

#' Current and projected state relative to a reference period
#'
#' As JARA's `jrplot_state()`: the posterior of the population in the last data year (current) and at the end of the
#' projection relative to the mean of the reference years (default the first three years), with the probability that
#' the projected population falls below `extinction` (quasi-extinction relative to the reference).
#' @param fit a [jara2()] fit
#' @param ref.yr reference year(s); default the first three years
#' @param prj.yr projected year; default 3 GL after the last data year (max(3 GL, 10) years, at most 100)
#' @param extinction quasi-extinction threshold relative to the reference
#' @return `jr2_state()`: list with `state` (median and credible interval of the current and projected state),
#'   `prob.extinct` and the draws; `jrplot_state()`: a ggplot
#' @examples
#' data(jrdat)
#' fit <- jara2(jrdat$Yellowspot_skate$I, jrdat$Yellowspot_skate$SE, GL = 12, silent = TRUE)
#' jr2_state(fit)$state
#' jrplot_state(fit)
#' @export
jr2_state <- function(fit, ref.yr = NULL, prj.yr = NULL, extinction = 0.01){
  N <- exp(fit$draws$logN); pyr <- fit$pyr; last <- max(fit$yr); cr <- fit$settings$credibility
  if(is.null(ref.yr)) ref.yr <- fit$yr[seq_len(min(3, fit$n))]
  if(is.null(prj.yr)) prj.yr <- min(max(pyr), round(last + min(stats::median(.jr2_W(fit)), fit$settings$max.future)))
  ref <- rowMeans(N[, pyr %in% ref.yr, drop = FALSE])
  S <- cbind(current = N[, pyr == last]/ref, projected = N[, pyr == prj.yr]/ref)
  q <- apply(S, 2, .qs, cr = cr)
  list(state = data.frame(state = c("current", "projected"), year = c(last, prj.yr), median = q[2, ], lci = q[1, ],
                          uci = q[3, ], row.names = NULL),
       ref.yr = ref.yr, prob.extinct = mean(S[, 2] < extinction), draws = S)
}

#' @rdname jr2_state
#' @param projected also show the projected state
#' @param ... passed to [jr2_state()]
#' @export
jrplot_state <- function(fit, projected = TRUE, ...){
  st <- jr2_state(fit, ...)
  S <- st$draws; k <- if(projected) 1:2 else 1
  xmax <- max(1.3, stats::quantile(S[, k], 0.99))
  lab <- c(sprintf("%d: %.2f", st$state$year[1], st$state$median[1]),
           sprintf("%d (projected): %.2f", st$state$year[2], st$state$median[2]))
  d <- do.call(rbind, lapply(k, function(j){ den <- stats::density(S[, j], adjust = 2, from = 0, to = xmax)
    data.frame(state = lab[j], x = den$x, y = den$y) }))
  d$state <- factor(d$state, lab[k])
  cols <- stats::setNames(c("grey45", "dodgerblue")[k], lab[k])   # projected in the colour of the projection (jrplot_poptrj)
  ref <- if(length(st$ref.yr) > 1) paste0(min(st$ref.yr), "-", max(st$ref.yr)) else st$ref.yr
  ggplot2::ggplot(d, ggplot2::aes(.data$x, .data$y, fill = .data$state, colour = .data$state)) +
    ggplot2::geom_area(alpha = 0.45, position = "identity", linewidth = 0.4) +
    ggplot2::geom_vline(data = data.frame(state = factor(lab[k], lab[k]), m = st$state$median[k]),
                        ggplot2::aes(xintercept = .data$m, colour = .data$state), linewidth = 0.7) +
    ggplot2::geom_vline(xintercept = 1, linetype = 2) +
    ggplot2::annotate("label", x = 1, y = Inf, label = paste("Reference", ref), vjust = 1.3, hjust = 1.05, size = 2.6,
                      fill = "white", linewidth = 0) +
    ggplot2::scale_fill_manual(values = cols, name = NULL) + ggplot2::scale_colour_manual(values = cols, name = NULL) +
    ggplot2::scale_x_continuous(limits = c(0, xmax), expand = c(0, 0)) +
    ggplot2::labs(x = "State relative to reference", y = "Density") + .th() + ggplot2::theme(legend.position = "bottom")
}

#' Trajectories with the observations
#'
#' Relative models: the population trend with the q-scaled indices coloured by index (as the B panel of
#' `JABBA3::jabbaplot3()`). Census and mixed models: the trajectory of each component with its observations, colour-coded
#' by component, on the absolute scale, with credible intervals at `cr` (default 90%); the y-axis is set by the data
#' and the medians, so wide intervals in years without observations do not dominate.
#' @param fit a [jara2()] fit
#' @param log log scale
#' @param cr credibility of the component intervals (census and mixed models)
#' @param ... unused
#' @return a ggplot
#' @export
jrplot_trjobs <- function(fit, log = FALSE, cr = 0.9, ...){
  if(fit$model.type == "relative") return(jrplot_poptrj(fit, projection = FALSE, obs = TRUE) +
                                            (if(log) ggplot2::scale_y_log10() else NULL))
  nk <- length(fit$components); n <- fit$n
  tr <- do.call(rbind, lapply(seq_len(nk), function(k){      # component intervals at credibility cr
    q <- apply(exp(matrix(fit$draws$XA[, k, seq_len(n)], nrow(fit$draws$XA))), 2, .qs, cr = cr)
    data.frame(name = fit$components[k], year = fit$yr, mu = q[2, ], lci = q[1, ], uci = q[3, ]) }))
  tr$name <- factor(tr$name, fit$components)
  f <- fit$fits; lq <- apply(fit$draws$logq, 2, stats::median)
  f$value <- f$obs/exp(lq[match(f$name, fit$indices)])
  f$name <- factor(fit$components[fit$data$comp[match(f$name, fit$indices)]], fit$components)
  cols <- stats::setNames(.cols(nk), fit$components)
  p <- ggplot2::ggplot(tr, ggplot2::aes(.data$year, .data$mu, colour = .data$name, fill = .data$name)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lci, ymax = .data$uci), alpha = if(nk <= 3) 0.2 else 0.15, colour = NA) +
    ggplot2::geom_line(linewidth = 0.6) +
    ggplot2::geom_point(data = f, ggplot2::aes(.data$year, .data$value, fill = .data$name), shape = 21, size = 1.4,
                        colour = "grey20", inherit.aes = FALSE) +
    ggplot2::scale_colour_manual(values = cols, name = NULL) + ggplot2::scale_fill_manual(values = cols, name = NULL) +
    .sx() + ggplot2::labs(x = "Year", y = if(log) "Abundance (log scale)" else "Abundance") + .th() +
    ggplot2::theme(legend.position = "right")
  ytop <- 1.1*max(c(f$value, tr$mu), na.rm = TRUE)               # axis from the data and medians, not the widest bands
  if(log) p + ggplot2::scale_y_log10() else p + ggplot2::coord_cartesian(ylim = c(0, ytop))
}

# census: component trajectories (posterior medians) stacked under the total with its credible interval
.poptrj_stacked <- function(fit){
  tr <- fit$trj[fit$trj$estimation == "fit", ]
  co <- tr[tr$name != "total", ]; co$name <- factor(co$name, rev(fit$components))
  tt <- tr[tr$name == "total", ]
  last <- max(fit$yr); GL <- fit$GL
  gl <- data.frame(year = last - (1:3)*GL, lab = paste0(1:3, "GL")); gl <- gl[gl$year >= min(fit$yr), ]
  cols <- stats::setNames(.cols(length(fit$components)), fit$components)
  p <- ggplot2::ggplot() +
    ggplot2::geom_ribbon(data = tt, ggplot2::aes(.data$year, ymin = .data$lci, ymax = .data$uci), fill = "grey45", alpha = 0.4) +
    ggplot2::geom_area(data = co, ggplot2::aes(.data$year, .data$mu, fill = .data$name), colour = "white", linewidth = 0.15,
                       alpha = 0.65) +
    ggplot2::geom_line(data = tt, ggplot2::aes(.data$year, .data$lci), linewidth = 0.3) +
    ggplot2::geom_line(data = tt, ggplot2::aes(.data$year, .data$uci), linewidth = 0.3) +
    ggplot2::geom_line(data = tt, ggplot2::aes(.data$year, .data$mu), linewidth = 0.8) +
    ggplot2::scale_fill_manual(values = cols, breaks = fit$components, name = NULL)
  if(nrow(gl)) p <- p + ggplot2::geom_vline(data = gl, ggplot2::aes(xintercept = .data$year), colour = "grey30", linetype = 3) +
    ggplot2::geom_label(data = gl, ggplot2::aes(x = .data$year, y = Inf, label = .data$lab), vjust = 1.2, size = 2.5,
                        fill = "white", linewidth = 0, label.padding = ggplot2::unit(0.1, "lines"), colour = "grey30")
  p + ggplot2::expand_limits(y = 0) + .sx() + ggplot2::labs(x = "Year", y = "Population size") + .th() +
    ggplot2::theme(legend.position = "right")
}

#' Prior and posterior of the variance parameters
#'
#' Densities of the prior (grey) and the posterior (blue) of the process SD and, where estimated, the additional
#' observation SD (as `JABBA3::jbplot_priorpost()`), with the ratio of posterior to prior median (PPMR) and of
#' posterior to prior variance on the log scale (PPVR). A posterior equal to the prior (PPVR near 1) means the data carry
#' little information on that parameter; a posterior piled up at the lower end of the prior means the variance is
#' weakly identified and the prior holds it away from zero.
#' @param fit a [jara2()] fit
#' @return a ggplot; the table in attribute "table"
#' @examples
#' data(jrdat)
#' fit <- jara2(jrdat$SmoothhoundShark$I, jrdat$SmoothhoundShark$SE, GL = 13.7, silent = TRUE)
#' jrplot_priorpost(fit)
#' @export
jrplot_priorpost <- function(fit){
  pr <- fit$settings$priors; dr <- fit$draws
  pars <- list()
  if(isFALSE(fit$settings$sigma.proc.fixed)) for(j in seq_len(ncol(dr$sdp)))
    pars[[if(ncol(dr$sdp) > 1) paste0("sigma.proc.", fit$components[j]) else "sigma.proc"]] <- list(x = dr$sdp[, j], p = pr$sigma)
  if(!identical(fit$settings$variance.weighting, "fixed")) for(j in seq_len(ncol(dr$sdi)))
    pars[[paste0("tau", if(ncol(dr$sdi) > 1) paste0(".", j) else "")]] <- list(x = dr$sdi[, j], p = pr$tau)
  if(!length(pars)) stop("no estimated variance parameters", call. = FALSE)
  d <- do.call(rbind, lapply(names(pars), function(n){
    x <- pars[[n]]$x; p <- pars[[n]]$p
    hi <- max(stats::quantile(x, 0.995), stats::qlnorm(0.95, log(p[1]), p[2]))
    g <- seq(1e-4, hi, length.out = 300)
    rbind(data.frame(parameter = n, type = "Prior", x = g, y = stats::dlnorm(g, log(p[1]), p[2])),
          data.frame(parameter = n, type = "Posterior", x = g,
                     y = stats::approx(stats::density(x, from = 0, to = hi, adjust = 1.5), xout = g)$y))
  }))
  tab <- do.call(rbind, lapply(names(pars), function(n){ x <- pars[[n]]$x; p <- pars[[n]]$p
    data.frame(parameter = n, prior.median = p[1], post.median = stats::median(x), PPMR = stats::median(x)/p[1],
               PPVR = stats::var(log(x))/p[2]^2) }))
  lab <- stats::setNames(sprintf("%s\nPPMR = %.2f, PPVR = %.2f", tab$parameter, tab$PPMR, tab$PPVR), tab$parameter)
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$x, .data$y, fill = .data$type, colour = .data$type)) +
    ggplot2::geom_area(alpha = 0.45, position = "identity", linewidth = 0.4) +
    ggplot2::scale_fill_manual(values = c(Prior = "grey60", Posterior = "dodgerblue"), name = NULL) +
    ggplot2::scale_colour_manual(values = c(Prior = "grey40", Posterior = "dodgerblue4"), name = NULL) +
    ggplot2::facet_wrap(~parameter, scales = "free", labeller = ggplot2::as_labeller(lab)) +
    ggplot2::labs(x = NULL, y = "Density") + .th() + ggplot2::theme(legend.position = "bottom")
  attr(p, "table") <- tab
  p
}
