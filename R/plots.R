# ggplot2 graphics for JARA2

.jr2_cols <- c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647")
.iucn_cols <- c(CR = "#D81E05", EN = "#FC7F3F", VU = "#F9E814", NT = "#CCE226", LC = "#60C659")
.ink <- "grey20"; .band <- "grey80"; .band2 <- "grey60"

.theme <- function(){
  ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   panel.grid.major = ggplot2::element_line(colour = "grey92", linewidth = 0.3),
                   panel.border = ggplot2::element_rect(colour = "grey70", fill = NA, linewidth = 0.3),
                   strip.text = ggplot2::element_text(face = "bold", hjust = 0), legend.position = "bottom",
                   axis.ticks = ggplot2::element_line(colour = "grey70", linewidth = 0.3))
}
.colscale <- function(n, aes = "colour"){
  f <- if(aes == "colour") ggplot2::scale_colour_manual else ggplot2::scale_fill_manual
  f(values = rep_len(.jr2_cols, max(n, 1)), name = NULL)
}

#' JARA2 plots
#'
#' ggplot2 graphics for [jara2()] fits. All functions return a ggplot object.
#' \describe{
#'   \item{`jr2plot_indices`}{observed indices (with 95\% CIs from the input SEs); one panel per index for more
#'     than 8 series}
#'   \item{`jr2plot_fits`}{fits to each index: observations with their posterior predictive intervals (grey bars), and
#'     the posterior median and credible interval of the expected index in every year}
#'   \item{`jr2plot_trj`}{population trajectory with credible interval, projection (dashed) and the 1-3 GL marks
#'     back from the last data year; relative models show the q-scaled observations}
#'   \item{`jr2plot_components`}{census and mixed models: trajectory of each component with its observations}
#'   \item{`jr2plot_iucn`}{posterior of the change over the assessment window on the IUCN category bands}
#'   \item{`jr2plot_changes`}{posteriors of the annual rate of change over all years and the last 1, 2 and 3 GL}
#'   \item{`jr2plot_residuals`}{residuals by index with a loess smoother}
#'   \item{`jr2plot_runs`}{runs tests with 3-sigma limits by index}
#'   \item{`jr2plot_ppc`}{posterior predictive check: realised vs predicted discrepancy, Bayesian p-value}
#'   \item{`jr2plot_timeblock`}{mean rate of change before and after the timeblock year(s)}
#'   \item{`jr2plot_jointindex`}{joint index and trend (relative models)}
#' }
#' @param fit a [jara2()] fit (or a [jr2_data()] object for `jr2plot_indices`)
#' @param log plot on log scale
#' @param criterion IUCN criterion for `jr2plot_iucn`
#' @param type residual type: `"osa"` or `"ordinary"`
#' @param ... unused
#' @return a ggplot object
#' @name jr2plots
#' @examples
#' data(jrdat)
#' fit <- jara2(jrdat$Yellowspot_skate$I, jrdat$Yellowspot_skate$SE, GL = 12, silent = TRUE)
#' jr2plot_fits(fit)
#' jr2plot_trj(fit)
#' jr2plot_iucn(fit)
NULL

#' @rdname jr2plots
#' @export
jr2plot_indices <- function(fit, log = FALSE, ...){
  d <- if(inherits(fit, "jara2")) fit$data else if(inherits(fit, "jr2data")) fit else jr2_data(fit)
  l <- d$long; l$index <- factor(l$index, d$indices)
  l$lo <- l$obs*exp(-1.96*l$se); l$hi <- l$obs*exp(1.96*l$se)
  facet <- length(d$indices) > 8
  p <- ggplot2::ggplot(l, ggplot2::aes(.data$year, .data$obs, colour = .data$index)) +
    ggplot2::geom_line(linewidth = 0.5, alpha = 0.6) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$lo, ymax = .data$hi), width = 0, linewidth = 0.4) +
    ggplot2::geom_point(size = 2) + ggplot2::labs(x = "Year", y = "Abundance index") + .theme()
  if(facet) p <- p + ggplot2::facet_wrap(~index, scales = "free_y") + ggplot2::scale_colour_manual(values = rep(.ink, length(d$indices)), guide = "none")
  else p <- p + .colscale(length(d$indices))
  if(log) p <- p + ggplot2::scale_y_log10()
  p
}

#' @rdname jr2plots
#' @export
jr2plot_fits <- function(fit, log = FALSE, ...){
  f <- fit$fits; f$name <- factor(f$name, fit$indices)
  ix <- fit$idx; ix$name <- factor(ix$name, fit$indices)
  tf <- if(log) log else identity
  p <- ggplot2::ggplot(f, ggplot2::aes(.data$year)) +
    ggplot2::geom_ribbon(data = ix, ggplot2::aes(ymin = tf(.data$lci), ymax = tf(.data$uci)), fill = .band) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = tf(.data$lpp), ymax = tf(.data$upp)), colour = "grey55", linewidth = 0.5) +
    ggplot2::geom_line(data = ix, ggplot2::aes(y = tf(.data$hat)), colour = .ink, linewidth = 0.7) +
    ggplot2::geom_point(ggplot2::aes(y = tf(.data$obs)), shape = 21, fill = .jr2_cols[1], colour = "white", size = 2.2, stroke = 0.4) +
    ggplot2::facet_wrap(~name, scales = "free_y") +
    ggplot2::labs(x = "Year", y = if(log) "log(index)" else "Index") + .theme()
  p
}

#' @rdname jr2plots
#' @param projection show the projection years
#' @export
jr2plot_trj <- function(fit, projection = TRUE, ...){
  tr <- fit$trj[fit$trj$name == "total", ]
  last <- max(fit$yr); GL <- fit$GL
  ia <- fit$iucn$table[fit$iucn$table$criterion %in% c("A2", "A1"), ][1, ]
  xmax <- if(projection) max(last + 1, if(!is.na(ia$end)) ia$end + 1 else last) else last
  tr <- tr[tr$year <= xmax, ]
  p <- ggplot2::ggplot(tr, ggplot2::aes(.data$year)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lci, ymax = .data$uci), fill = .band) +
    ggplot2::geom_line(data = tr[tr$estimation == "fit", ], ggplot2::aes(y = .data$mu), colour = .ink, linewidth = 0.8)
  if(projection && any(tr$estimation == "prj"))
    p <- p + ggplot2::geom_line(data = tr[tr$year >= last, ], ggplot2::aes(y = .data$mu), colour = .ink, linewidth = 0.8, linetype = 2)
  gl <- data.frame(year = last - (1:3)*GL, lab = paste0(1:3, " GL")); gl <- gl[gl$year >= min(fit$yr), ]
  if(nrow(gl)) p <- p + ggplot2::geom_vline(data = gl, ggplot2::aes(xintercept = .data$year), colour = .band2, linetype = 3) +
    ggplot2::annotate("text", x = gl$year, y = Inf, label = gl$lab, vjust = 1.5, hjust = -0.1, size = 3, colour = "grey40")
  if(fit$model.type == "relative"){
    f <- fit$fits; lq <- apply(fit$draws$logq, 2, stats::median)
    f$sc <- f$obs/exp(lq[match(f$name, fit$indices)]); f$name <- factor(f$name, fit$indices)
    p <- p + ggplot2::geom_point(data = f, ggplot2::aes(y = .data$sc, colour = .data$name), size = 1.8) + .colscale(length(fit$indices))
  }
  p + ggplot2::geom_vline(xintercept = last, colour = "grey50", linewidth = 0.3) +
    ggplot2::labs(x = "Year", y = if(fit$model.type == "census") "Population size" else "Abundance (relative)") + .theme()
}

#' @rdname jr2plots
#' @export
jr2plot_components <- function(fit, projection = FALSE, ...){
  if(fit$model.type == "relative") stop("components are defined for census and mixed.trends models", call. = FALSE)
  tr <- fit$trj[fit$trj$name != "total", ]; if(!projection) tr <- tr[tr$estimation == "fit", ]
  tr$name <- factor(tr$name, fit$components)
  f <- fit$fits; lq <- apply(fit$draws$logq, 2, stats::median)
  f$sc <- f$obs/exp(lq[match(f$name, fit$indices)]); f$name <- factor(fit$components[fit$data$comp[match(f$name, fit$indices)]], fit$components)
  ggplot2::ggplot(tr, ggplot2::aes(.data$year)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lci, ymax = .data$uci), fill = .band) +
    ggplot2::geom_line(ggplot2::aes(y = .data$mu), colour = .ink, linewidth = 0.7) +
    ggplot2::geom_point(data = f, ggplot2::aes(y = .data$sc), shape = 21, fill = .jr2_cols[1], colour = "white", size = 2.2, stroke = 0.4) +
    ggplot2::facet_wrap(~name, scales = "free_y") + ggplot2::labs(x = "Year", y = "Abundance") + .theme()
}

#' @rdname jr2plots
#' @param NT show the Near Threatened band
#' @export
jr2plot_iucn <- function(fit, criterion = NULL, NT = FALSE, ...){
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
  ggplot2::ggplot() +
    ggplot2::geom_rect(data = bands, ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax, ymin = 0, ymax = ymax, fill = .data$cat)) +
    ggplot2::geom_area(data = dd, ggplot2::aes(.data$x, .data$y), fill = "grey50", colour = .ink, alpha = 0.75, linewidth = 0.4) +
    ggplot2::geom_vline(xintercept = tb$change, linetype = 2, colour = .ink) +
    ggplot2::annotate("label", x = min(max(tb$change, -85), xmax - 15), y = ymax*0.95, size = 3.2,
                      label = paste0("Change = ", ifelse(tb$change > 0, "+", ""), round(tb$change, 1), "%")) +
    ggplot2::scale_fill_manual(values = .iucn_cols[cats], labels = lab, name = NULL) +
    ggplot2::scale_x_continuous(expand = c(0, 0)) + ggplot2::scale_y_continuous(expand = c(0, 0)) +
    ggplot2::labs(x = paste0("Change (%) over ", round(tb$window, 1), " years (", round(tb$start), "-", round(tb$end), "), criterion ", criterion),
                  y = "Density") + .theme() + ggplot2::theme(legend.position = "right", panel.grid.major = ggplot2::element_blank())
}

#' @rdname jr2plots
#' @export
jr2plot_changes <- function(fit, ...){
  r <- fit$rates
  lab <- c(r.All.yrs = "All years", r.1GL = "Last 1 GL", r.2GL = "Last 2 GL", r.3GL = "Last 3 GL")
  l <- do.call(rbind, lapply(names(r), function(nm) data.frame(window = lab[[nm]], x = 100*(exp(r[[nm]]) - 1))))
  l$window <- factor(l$window, lab[names(r)])
  ggplot2::ggplot(l, ggplot2::aes(.data$x, colour = .data$window, fill = .data$window)) +
    ggplot2::geom_density(alpha = 0.15, linewidth = 0.7, adjust = 1.5) + ggplot2::geom_vline(xintercept = 0, colour = "grey50") +
    .colscale(nlevels(l$window)) + .colscale(nlevels(l$window), "fill") +
    ggplot2::labs(x = "Annual rate of change (%)", y = "Density") + .theme()
}

#' @rdname jr2plots
#' @export
jr2plot_residuals <- function(fit, type = c("osa", "ordinary"), ...){
  type <- match.arg(type)
  f <- fit$fits; f$r <- if(type == "osa" && any(is.finite(f$osa))) f$osa else f$residual
  f$name <- factor(f$name, fit$indices)
  ggplot2::ggplot(f, ggplot2::aes(.data$year, .data$r)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey50") +
    ggplot2::geom_smooth(ggplot2::aes(group = 1), method = "loess", formula = y ~ x, se = FALSE, colour = .ink, linewidth = 0.8) +
    ggplot2::geom_point(ggplot2::aes(colour = .data$name), size = 2) +
    (if(length(fit$indices) <= 8) .colscale(length(fit$indices)) else ggplot2::scale_colour_manual(values = rep(.ink, length(fit$indices)), guide = "none")) +
    ggplot2::labs(x = "Year", y = if(type == "osa") "OSA residual" else "log residual") + .theme()
}

#' @rdname jr2plots
#' @export
jr2plot_runs <- function(fit, type = c("osa", "ordinary"), ...){
  type <- match.arg(type)
  dg <- jr2_diags(fit, type)
  f <- fit$fits; f$r <- if(type == "osa" && any(is.finite(f$osa))) f$osa else f$residual
  f$name <- factor(f$name, fit$indices); dg$name <- factor(dg$name, fit$indices)
  dg$fill <- ifelse(dg$runs.p < 0.05, "#ec4647", "#00b894")
  dg$lab <- paste0("p = ", dg$runs.p)
  ggplot2::ggplot(f, ggplot2::aes(.data$year, .data$r)) +
    ggplot2::geom_rect(data = dg, inherit.aes = FALSE, ggplot2::aes(xmin = -Inf, xmax = Inf, ymin = .data$sig3.lo, ymax = .data$sig3.hi, fill = .data$fill), alpha = 0.25) +
    ggplot2::scale_fill_identity() + ggplot2::geom_hline(yintercept = 0, colour = "grey50", linetype = 2) +
    ggplot2::geom_segment(ggplot2::aes(xend = .data$year, yend = 0), colour = "grey50", linewidth = 0.4) +
    ggplot2::geom_point(ggplot2::aes(colour = abs(.data$r) > dg$sig3.hi[match(.data$name, dg$name)]), size = 2) +
    ggplot2::scale_colour_manual(values = c(`FALSE` = .ink, `TRUE` = "#ec4647"), guide = "none") +
    ggplot2::geom_text(data = dg, inherit.aes = FALSE, ggplot2::aes(x = -Inf, y = Inf, label = .data$lab), hjust = -0.1, vjust = 1.4, size = 3) +
    ggplot2::facet_wrap(~name) + ggplot2::labs(x = "Year", y = if(type == "osa") "OSA residual" else "log residual") + .theme()
}

#' @rdname jr2plots
#' @export
jr2plot_ppc <- function(fit, ...){
  pc <- fit$ppc; pc$name <- factor(pc$name, fit$indices)
  pv <- do.call(rbind, lapply(split(pc, pc$name), function(x) data.frame(name = x$name[1], p = round(mean(x$Dy > x$Dx), 2))))
  pc <- pc[unlist(lapply(split(seq_len(nrow(pc)), pc$name), function(j) j[seq(1, length(j), length.out = min(500, length(j)))])), ]
  ggplot2::ggplot(pc, ggplot2::aes(.data$Dx, .data$Dy)) + ggplot2::geom_point(colour = .jr2_cols[1], alpha = 0.3, size = 1) +
    ggplot2::geom_abline(colour = .ink) +
    ggplot2::geom_text(data = pv, ggplot2::aes(x = -Inf, y = Inf, label = paste0("p = ", .data$p)), hjust = -0.1, vjust = 1.4, size = 3) +
    ggplot2::facet_wrap(~name, scales = "free") + ggplot2::labs(x = "Realised discrepancy", y = "Predicted discrepancy") + .theme()
}

#' @rdname jr2plots
#' @export
jr2plot_timeblock <- function(fit, ...){
  if(!length(fit$settings$timeblock)) stop("no timeblock in this fit", call. = FALSE)
  nb <- length(fit$settings$timeblock) + 1; lab <- .tb_lab(fit$yr, fit$settings$timeblock)
  l <- do.call(rbind, lapply(seq_along(fit$components), function(k) do.call(rbind, lapply(seq_len(nb), function(b)
    data.frame(component = fit$components[k], block = lab[b], x = 100*(exp(fit$draws$mu[, (k - 1)*nb + b]) - 1))))))
  l$block <- factor(l$block, lab)
  p <- ggplot2::ggplot(l, ggplot2::aes(.data$x, colour = .data$block, fill = .data$block)) +
    ggplot2::geom_density(alpha = 0.2, linewidth = 0.7) + ggplot2::geom_vline(xintercept = 0, colour = "grey50") +
    .colscale(nb) + .colscale(nb, "fill") + ggplot2::labs(x = "Mean annual rate of change (%)", y = "Density") + .theme()
  if(length(fit$components) > 1) p <- p + ggplot2::facet_wrap(~component, scales = "free")
  p
}

#' @rdname jr2plots
#' @export
jr2plot_jointindex <- function(fit, ...){
  ji <- jr2_jointindex(fit)
  ggplot2::ggplot(ji, ggplot2::aes(.data$year)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lci, ymax = .data$uci), fill = .band) +
    ggplot2::geom_line(ggplot2::aes(y = .data$trend), colour = .ink, linewidth = 0.8) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$index*exp(-1.96*.data$log.se), ymax = .data$index*exp(1.96*.data$log.se)), width = 0, colour = .jr2_cols[1]) +
    ggplot2::geom_point(ggplot2::aes(y = .data$index), colour = .jr2_cols[1], size = 2) +
    ggplot2::labs(x = "Year", y = "Joint index") + .theme()
}

#' Retrospective plots
#'
#' `jr2plot_retro()`: population trajectories of the retrospective peels with Mohn's rho.
#' `jr2plot_retroiucn()`: category probabilities by terminal year of each peel.
#' @param rt a [jr2_retro()] object
#' @param criterion IUCN criterion
#' @param ... unused
#' @return a ggplot object
#' @export
jr2plot_retro <- function(rt, ...){
  tr <- rt$trj[rt$trj$name == "total" & rt$trj$year <= rt$last - rt$trj$peel, ]
  tr$peel <- factor(tr$peel, rt$peels)
  ref <- tr[tr$peel == "0", ]
  ggplot2::ggplot(tr, ggplot2::aes(.data$year, .data$mu, colour = .data$peel)) +
    ggplot2::geom_ribbon(data = ref, ggplot2::aes(ymin = .data$lci, ymax = .data$uci), fill = .band, colour = NA) +
    ggplot2::geom_line(linewidth = 0.7) +
    ggplot2::geom_point(data = do.call(rbind, lapply(split(tr, tr$peel), function(x) x[which.max(x$year), ])), size = 2.2) +
    ggplot2::annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.4, label = paste0("Mohn's rho = ", round(rt$rho[1], 2))) +
    ggplot2::scale_colour_manual(values = c(.ink, rep_len(.jr2_cols, length(rt$peels) - 1)), name = "Peel") +
    ggplot2::labs(x = "Year", y = "Abundance") + .theme()
}

#' @rdname jr2plot_retro
#' @export
jr2plot_retroiucn <- function(rt, criterion = NULL, ...){
  if(is.null(criterion)) criterion <- rt$iucn$criterion[1]
  tb <- rt$iucn[rt$iucn$criterion == criterion, ]
  cats <- intersect(names(.iucn_cols), names(tb))
  l <- do.call(rbind, lapply(cats, function(cc) data.frame(year = rt$last - tb$peel, cat = cc, p = tb[[cc]])))
  l$cat <- factor(l$cat, rev(cats))
  ggplot2::ggplot(l, ggplot2::aes(factor(.data$year), .data$p, fill = .data$cat)) +
    ggplot2::geom_col(width = 0.7, colour = "white", linewidth = 0.5) +
    ggplot2::scale_fill_manual(values = .iucn_cols[cats], breaks = cats, name = NULL) +
    ggplot2::labs(x = "Terminal year", y = paste0("Probability (%), criterion ", criterion)) + .theme()
}
