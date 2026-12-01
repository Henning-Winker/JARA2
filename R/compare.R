#' Compare several JARA2 runs
#'
#' Sensitivity plots for a (named) list of [jara2()] fits, in the style of `JABBA3::jbplot_ensemble()`:
#' `"trajectory"` overlays the estimated population trajectories (projections dotted), and `"change"` overlays the
#' posteriors of the change over the assessment window on the IUCN category bands, with each run's status and its
#' probability in the legend. Runs are told apart by colour and line type, so overlapping runs stay visible.
#' @param fits named list of [jara2()] fits (unnamed fits are called run1, run2, ...)
#' @param type `"trajectory"`, `"change"` or `"both"`
#' @param criterion criterion for `"change"` (default: the first of each fit)
#' @param ci add credible intervals to the trajectories (`"ribbon"`) or not (`"none"`)
#' @param scale `"none"` or `"mean"` (each trajectory divided by its mean over the data years, for runs with
#'   different scaling)
#' @param projection show the projected years in the trajectories (`FALSE`: data years only)
#' @param colours optional colours (named by run, or recycled); default the JABBA3 palette as in
#'   `JABBA3::jbplot_ensemble()`
#' @return a ggplot object (patchwork for `"both"`)
#' @examples
#' data(jrdat)
#' bm <- jrdat$Bluemarlin_Atl_CPUE
#' runs <- list(model = jara2(bm$I, bm$SE, GL = 7.3, silent = TRUE),
#'              equal = jara2(bm$I, bm$SE, GL = 7.3, variance.weighting = "equal", silent = TRUE),
#'              GL1   = jara2(bm$I, bm$SE, GL = 7.3, proj.r = "GL1", silent = TRUE))
#' jrplot_compare(runs, type = "both")
#' @export
jrplot_compare <- function(fits, type = c("trajectory", "change", "both"), criterion = NULL, ci = c("none", "ribbon"),
                           scale = c("none", "mean"), projection = TRUE, colours = NULL){
  type <- match.arg(type); ci <- match.arg(ci); scale <- match.arg(scale)
  if(inherits(fits, "jara2")) fits <- list(fits)
  if(is.null(names(fits)) || any(names(fits) == "")) names(fits) <- paste0("run", seq_along(fits))
  nm <- names(fits); nr <- length(nm)
  cols <- if(is.null(colours)) stats::setNames(.jr2cols(nr), nm)
          else if(!is.null(names(colours)) && all(nm %in% names(colours))) colours[nm]
          else stats::setNames(rep_len(colours, nr), nm)
  ltys <- stats::setNames(rep_len(c("solid", "22", "42", "12", "4212", "1242"), nr), nm)
  lwds <- stats::setNames(seq(1.3, 0.6, length.out = max(nr, 2))[seq_len(nr)], nm)   # first run widest
  trj_plot <- function(lab = stats::setNames(nm, nm)){
    d <- do.call(rbind, lapply(nm, function(n){ f <- fits[[n]]; t <- f$trj
      t <- t[t$name == t$name[1] & (projection | t$estimation == "fit"), ]
      if(scale == "mean") { m <- mean(t$mu[t$estimation == "fit"]); t[, c("mu", "lci", "uci")] <- t[, c("mu", "lci", "uci")]/m }
      t$run <- n; t }))
    d$run <- factor(d$run, nm)
    p <- ggplot2::ggplot(d, ggplot2::aes(.data$year, .data$mu, colour = .data$run, linetype = .data$run))
    if(ci == "ribbon") p <- p + ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lci, ymax = .data$uci, fill = .data$run),
                                                     colour = NA, alpha = 0.12, show.legend = FALSE)
    fy <- max(d$year[d$estimation == "fit"])
    p + ggplot2::geom_line(data = d[d$estimation == "fit", ], ggplot2::aes(linewidth = .data$run)) +
      (if(projection) ggplot2::geom_line(data = d[d$estimation != "fit" | d$year == fy, ], linetype = 3, linewidth = 0.6,
                                          show.legend = FALSE)) +
      (if(projection) ggplot2::geom_vline(xintercept = fy, colour = "grey50", linewidth = 0.3)) +
      ggplot2::scale_colour_manual(values = cols, labels = lab, name = NULL) + ggplot2::scale_fill_manual(values = cols, guide = "none") +
      ggplot2::scale_linetype_manual(values = ltys, labels = lab, name = NULL) +
      ggplot2::scale_linewidth_manual(values = lwds, labels = lab, name = NULL) +
      ggplot2::expand_limits(y = 0) + .sx() +
      ggplot2::labs(x = "Year", y = if(scale == "mean") "Population (relative to mean)" else "Population") +
      .th() + ggplot2::theme(legend.key.width = grid::unit(1.6, "lines"))
  }
  crit <- criterion %||% names(fits[[1]]$iucn$change)[1]
  chg_lab <- function() vapply(nm, function(n){ tb <- fits[[n]]$iucn$table; tb <- tb[tb$criterion == crit, ]
    sprintf("%s: %s %.0f%% (%s%.0f%%)", n, tb$status, unlist(tb[tb$status]), ifelse(tb$change > 0, "+", ""), tb$change) }, "")
  chg_plot <- function(){
    th <- iucn_thresholds(crit); cats <- c(names(th), "LC")
    dl <- list(); lab <- character(0)
    for(n in nm){ iu <- fits[[n]]$iucn
      if(is.null(iu$change[[crit]])) stop("run '", n, "' has no criterion ", crit, call. = FALSE)
      x <- iu$change[[crit]]; x <- x[is.finite(x)]; tb <- iu$table[iu$table$criterion == crit, ]
      dl[[n]] <- list(x = x, tb = tb)
    }
    lab <- chg_lab()
    xmax <- min(max(30, max(vapply(dl, function(z) stats::quantile(z$x, 0.99), 0))), 1000)
    dens <- do.call(rbind, lapply(nm, function(n){ den <- stats::density(dl[[n]]$x, adjust = 2, from = -100, to = xmax)
      data.frame(run = n, x = den$x, y = den$y) }))
    dens$run <- factor(dens$run, nm); ymax <- max(dens$y)*1.15
    bands <- data.frame(cat = factor(cats, cats), xmin = c(-100, th), xmax = c(th, xmax))
    bands$mid <- (bands$xmin + bands$xmax)/2
    med <- data.frame(run = factor(nm, nm), x = vapply(dl, function(z) z$tb$change, 0))
    ggplot2::ggplot() +
      ggplot2::geom_rect(data = bands, ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax, ymin = 0, ymax = ymax, fill = .data$cat),
                         alpha = 0.35, show.legend = FALSE) +
      ggplot2::geom_text(data = bands, ggplot2::aes(.data$mid, ymax*0.97, label = .data$cat), vjust = 1, size = 3,
                         fontface = "bold", colour = "grey30") +
      ggplot2::geom_line(data = dens, ggplot2::aes(.data$x, .data$y, colour = .data$run, linetype = .data$run, linewidth = .data$run)) +
      ggplot2::geom_segment(data = med, ggplot2::aes(x = .data$x, xend = .data$x, y = 0, yend = ymax*0.06, colour = .data$run),
                            linewidth = 1, show.legend = FALSE) +
      ggplot2::scale_fill_manual(values = .iucn_cols[cats]) +
      ggplot2::scale_colour_manual(values = cols, labels = lab, name = NULL) +
      ggplot2::scale_linetype_manual(values = ltys, labels = lab, name = NULL) +
      ggplot2::scale_linewidth_manual(values = lwds, labels = lab, name = NULL) +
      ggplot2::scale_x_continuous(expand = c(0, 0)) + ggplot2::scale_y_continuous(expand = c(0, 0)) +
      ggplot2::labs(x = paste0("Change (%), ", crit), y = "Density") +
      .th() + ggplot2::theme(panel.grid.major = ggplot2::element_blank(), legend.key.width = grid::unit(1.6, "lines"))
  }
  switch(type, trajectory = trj_plot(), change = chg_plot(),
         both = patchwork::wrap_plots(trj_plot(chg_lab()), chg_plot(), ncol = 1) + patchwork::plot_layout(guides = "collect"))
}

# the JABBA3 run palette (JABBA3:::jb3cols), so that JARA2 and JABBA3 comparison plots match
.jr2cols <- function(n){
  rc <- function(n){ x <- seq(0, 1, length.out = n)
    grDevices::rgb(1/(1 + exp(20 - 35*x)), pmin(pmax(0, -0.8 + 6*x - 5*x^2), 1),
                   stats::dnorm(x, 0.25, 0.15)/max(stats::dnorm(x, 0.25, 0.15))) }
  if(n == 1) return("dodgerblue")
  if(n == 3) return(c("blue", "red", "green3"))
  if(n > 3) rc(n + 1)[-1] else rc(n)
}
