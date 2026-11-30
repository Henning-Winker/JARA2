#' IUCN thresholds for criterion A
#' @param criteria `"A1"` or `"A2"` (A2, A3 and A4 share thresholds)
#' @param NT add a Near Threatened band (JARA's `NT_opt`: 40% decline for A1, 20% otherwise)
#' @return named vector of upper % change bounds for CR, EN, VU (and NT)
#' @export
iucn_thresholds <- function(criteria = "A2", NT = FALSE){
  th <- if(criteria == "A1") c(CR = -90, EN = -70, VU = -50) else c(CR = -80, EN = -50, VU = -30)
  if(NT) th <- c(th, NT = if(criteria == "A1") -40 else -20)
  th
}

#' Assign IUCN categories from a change in abundance
#'
#' As in JARA: CR if the change (%) is at or below the CR threshold, and so on.
#' @param change change in abundance over the assessment window (%)
#' @param criteria `"A1"`, `"A2"`, `"A3"` or `"A4"`
#' @param NT add the Near Threatened band
#' @return character vector of categories
#' @examples
#' assign_iucn(c(-85, -60, -35, -10))
#' @export
assign_iucn <- function(change, criteria = "A2", NT = FALSE){
  th <- iucn_thresholds(criteria, NT)
  cats <- c(names(th), "LC")
  cats[findInterval(change, th, left.open = TRUE) + 1]
}

#' Category probabilities from posterior draws of the change
#' @param change draws of the % change
#' @param criteria IUCN criterion
#' @param NT add the Near Threatened band
#' @return named vector of probabilities (%)
#' @export
iucn_probs <- function(change, criteria = "A2", NT = FALSE){
  th <- iucn_thresholds(criteria, NT)
  cats <- c(names(th), "LC")
  p <- as.numeric(table(factor(assign_iucn(change[is.finite(change)], criteria, NT), cats)))
  stats::setNames(100*p/sum(p), cats)
}

# status from category probabilities
.iucn_status <- function(p, change, criteria, NT, rule, p.cut){
  cats <- names(p)
  if(rule == "max"){                       # JARA: most probable; NT if LC is most probable but below 50%
    s <- cats[which.max(p)]
    if(s == "LC" && max(p) < 50 && !NT) s <- "NT"
    s
  } else if(rule == "median"){
    assign_iucn(stats::median(change, na.rm = TRUE), criteria, NT)
  } else {                                 # cumulative: highest category whose cumulative probability >= p.cut
    cp <- cumsum(p[cats != "LC"])
    if(any(cp >= 100*p.cut)) names(cp)[which(cp >= 100*p.cut)[1]] else "LC"
  }
}

# smoothed log abundance (JARA: centred 3-year median)
.smooth3 <- function(L){
  N <- ncol(L); if(N < 3) return(L)
  a <- L[, 1:(N - 2)]; b <- L[, 2:(N - 1)]; c <- L[, 3:N]
  L[, 2:(N - 1)] <- pmax(pmin(a, b), pmin(pmax(a, b), c))
  L
}

# log abundance at (fractional) year positions, one per draw
.interp <- function(L, pos){
  N <- ncol(L); pos <- pmin(pmax(pos, 1), N)
  lo <- floor(pos); hi <- pmin(lo + 1, N); w <- pos - lo
  j <- seq_len(nrow(L))
  L[cbind(j, lo)]*(1 - w) + L[cbind(j, hi)]*w
}

#' Change in abundance and IUCN Red List categories under criterion A
#'
#' Computes, for every posterior draw, the change in population size over the assessment window of
#' \eqn{W = \max(3 GL, min.yrs)} years and the probability of each category:
#' \describe{
#'   \item{A1, A2}{past reduction: the window ends in the last data year. If the series is shorter than W, the
#'     window starts in the first year and ends in the future, using the projection (as in JARA).}
#'   \item{A3}{(on request) projected reduction: from the last data year to W years ahead (at most `max.future`).}
#'   \item{A4}{(on request) any window of length W that includes the last data year (past and future): the window ending
#'     0 to W years after the last data year with the largest median decline.}
#' }
#' The window length follows `window` in [jara2()]: exactly W years (`"iucn"`, default) or round(3 GL) - 1 years
#' between the end points (`"jara"`, as JARA 1.x, which reproduces its results).
#' With `GL.cv > 0` in [jara2()] each draw has its own GL and window. The status is the most probable category
#' (`rule = "max"`, JARA), the category of the median change (`"median"`), or the highest category whose cumulative
#' probability reaches `p.cut` (`"cumulative"`).
#' @param fit a [jara2()] fit
#' @param criteria any of `"A1"`, `"A2"`, `"A3"`, `"A4"`
#' @param GL optional generation length to override the fit's (draws are rescaled)
#' @param NT add a Near Threatened band
#' @param rule status rule, see Details
#' @param p.cut probability for `rule = "cumulative"`
#' @return object of class `jr2iucn`: `table` (one row per criterion) and `change` (draws, % change)
#' @examples
#' data(jrdat)
#' fit <- jara2(jrdat$Yellowspot_skate$I, jrdat$Yellowspot_skate$SE, GL = 12, silent = TRUE)
#' jr2_iucn(fit, c("A2", "A1"), NT = TRUE)
#' @export
jr2_iucn <- function(fit, criteria = c("A2", "A1"), GL = NULL, NT = FALSE,
                     rule = c("max", "median", "cumulative"), p.cut = 0.5){
  rule <- match.arg(rule)
  criteria <- match.arg(criteria, c("A1", "A2", "A3", "A4"), several.ok = TRUE)
  st <- fit$settings; cr <- st$credibility
  GLd <- if(is.null(GL)) fit$GLdraws else fit$GLdraws/fit$GL*GL
  W <- .jr2_W(fit, GLd)
  L <- .jr2_L(fit)
  first <- min(fit$yr); last <- max(fit$yr); ylast <- max(fit$pyr)
  chg <- function(s, e) .jr2_chg(fit, L, s, e)
  out <- list(); tab <- NULL
  for(cn in criteria){
    if(cn %in% c("A1", "A2")){ e <- pmax(last, first + W); s <- e - W }
    else if(cn == "A3"){ s <- rep(last, length(W)); e <- last + pmin(W, st$max.future) }
    else {
      hs <- 0:ceiling(stats::median(pmin(W, st$max.future)))
      cm <- sapply(hs, function(h){ e <- last + h; s <- e - W; x <- chg(s, e); x[s < first - 1e-8] <- NA; x })
      med <- apply(cm, 2, stats::median, na.rm = TRUE); med[colMeans(is.na(cm)) > 0.5] <- Inf
      h <- hs[which.min(med)]; e <- last + h; s <- e - W
    }
    if(mean(e > ylast + 1e-8) > 0.01) warning(cn, ": window extends beyond the projection years for ",
                                              round(100*mean(e > ylast + 1e-8), 1), "% of draws; refit with larger proj.yrs", call. = FALSE)
    e <- pmin(e, ylast)
    x <- chg(s, e)
    p <- iucn_probs(x, cn, NT)
    q <- .qs(x, cr)
    tab <- rbind(tab, data.frame(criterion = cn, start = stats::median(s), end = stats::median(e),
                                 GL = stats::median(GLd), window = stats::median(W), change = q[2], lci = q[1], uci = q[3],
                                 Pr.decline = 100*mean(x < 0), t(p), status = .iucn_status(p, x, cn, NT, rule, p.cut),
                                 projected = stats::median(e) > last, check.names = FALSE))
    out[[cn]] <- x
  }
  rownames(tab) <- NULL
  structure(list(table = tab, change = out, NT = NT, rule = rule), class = "jr2iucn")
}

#' @export
print.jr2iucn <- function(x, digits = 1, ...){
  tb <- x$table; num <- vapply(tb, is.numeric, TRUE); tb[num] <- lapply(tb[num], round, digits)
  print(tb, row.names = FALSE)
  invisible(x)
}

#' Simple decline estimators (two-point and log-linear regression)
#'
#' As in JARA: the change over 3 GL from the first and last observation, and from a log-linear regression,
#' extrapolated to 3 GL.
#' @param I data.frame(year, index)
#' @param GL generation length
#' @param criteria IUCN criterion
#' @return list with the regression rate, predictions, changes and categories
#' @export
iucn_estimators <- function(I, GL = 10, criteria = "A2"){
  d <- data.frame(I)[, 1:2]; colnames(d) <- c("yr", "y"); d <- d[is.finite(d$y) & d$y > 0, ]
  p2 <- d$y[nrow(d)]/d$y[1]
  m <- stats::lm(log(y) ~ yr, d); pr <- exp(stats::predict(m))
  reg <- as.numeric(pr[nrow(d)]/pr[1])
  span <- max(d$yr) - min(d$yr)
  p2c <- 100*(p2^(3*GL/span) - 1); regc <- 100*(reg^(3*GL/span) - 1)
  list(reg.r = data.frame(est = stats::coef(m)[2], se = summary(m)$coef[2, 2]),
       reg.pr = data.frame(yr = d$yr, yobs = d$y, yhat = pr),
       change = data.frame(p2 = p2c, reg = regc),
       status = data.frame(p2 = assign_iucn(p2c, criteria), reg = assign_iucn(regc, criteria)))
}

# assessment window per draw
.jr2_W <- function(fit, GLd = fit$GLdraws){
  st <- fit$settings
  if(identical(st$window, "jara")) pmax(round(3*GLd), st$min.yrs) - 1 else pmax(3*GLd, st$min.yrs)
}
# log abundance draws used for the change (smoothed as set in the fit)
.jr2_L <- function(fit){ L <- fit$draws$logN; if(fit$settings$smooth == "jara") L <- .smooth3(L); L }
# % change between (fractional) years s and e, per draw
.jr2_chg <- function(fit, L, s, e){ y0 <- min(fit$pyr); 100*(exp(.interp(L, e - y0 + 1) - .interp(L, s - y0 + 1)) - 1) }

#' Change over the assessment window by end year
#'
#' The posterior of the change over the preceding \eqn{W = \max(3 GL, 10)} years for every possible end year, from the
#' first year a full window is available to W years after the last data year (end years after the last data year use
#' the projection). This shows A2 (end = last data year), A3 (start = last data year) and every A4 window in one
#' view, and how the assessment would have looked in earlier years given the full series.
#' @param fit a [jara2()] fit
#' @param criterion IUCN criterion for the category probabilities
#' @return data.frame(end, start, change, lci, uci, projected, category probabilities)
#' @export
jr2_rolling <- function(fit, criterion = "A2"){
  st <- fit$settings; cr <- st$credibility
  W <- .jr2_W(fit); L <- .jr2_L(fit)
  first <- min(fit$yr); last <- max(fit$yr)
  Wm <- stats::median(W)
  ends <- seq(ceiling(first + Wm), floor(min(max(fit$pyr) - 1, last + min(Wm, st$max.future))))
  do.call(rbind, lapply(ends, function(e){
    s <- e - W; x <- .jr2_chg(fit, L, s, rep(e, length(W))); x[s < first - 1e-8] <- NA
    q <- .qs(x, cr)
    data.frame(end = e, start = e - Wm, change = q[2], lci = q[1], uci = q[3], projected = e > last,
               t(iucn_probs(x, criterion)), check.names = FALSE)
  }))
}
