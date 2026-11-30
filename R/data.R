#' Prepare abundance data for JARA2
#'
#' Arranges abundance indices or census counts and their log-scale standard errors for [jara2()]. Each index belongs to a
#' population *component* with its own state (log abundance):
#' \describe{
#'   \item{`"relative"`}{all indices observe one common trend (CPUE, surveys). Each index has a catchability q; the q of
#'     the anchor index (by default the one with the earliest observation) is 1, so the trend is on its scale.}
#'   \item{`"census"`}{each index is the absolute abundance of a subpopulation (colony, area). The total population is
#'     the sum of the components. With `components`, several series can observe the same subpopulation: the first
#'     series of a component is the absolute count (q = 1), the others get a q.}
#'   \item{`"mixed.trends"`}{as census (one state per index), but the components are relative trends of different
#'     sites and the population trend is their geometric mean (JARA's `mixed.trends`).}
#' }
#' In relative models the anchor index is moved to the first column (as in JARA), so that it is the reference for q.
#' Zeros are replaced by 0.1 times the index mean (as in JARA) or set to NA (`zeros = "na"`). Leading years without any
#' observation are dropped.
#' @param I indices in any of these formats: a data.frame(year, index1, index2, ...) (JARA and JABBA format); `FLIndices`,
#'   `FLIndexBiomass` or `FLIndex` (or a list of them; SEs from `index.var`); a JABBA3 data object (`JABBA3::jb3_data()`);
#'   a JABBA input (`JABBA::build_jabba()`) or a JABBA data list with `cpue` and `se`
#' @param se optional data.frame(year, se1, se2, ...) of log-scale standard errors with the columns of `I` (ignored when
#'   `I` carries its own SEs)
#' @param model.type `"relative"`, `"census"` or `"mixed.trends"`
#' @param components census only: component (subpopulation) name of each index; default one component per index
#' @param anchor optional index name(s) whose q is fixed at 1 (one per component)
#' @param start.year,end.year optional subset of years
#' @param se.na SE used where an index value has no SE (only if `se` is given)
#' @param zeros `"replace"` (0.1 x index mean, JARA) or `"na"`
#' @return object of class `jr2data`
#' @examples
#' data(jrdat)
#' d <- jr2_data(jrdat$Afr_penguin$I, model.type = "census")
#' d
#' @export
jr2_data <- function(I, se = NULL, model.type = c("relative", "census", "mixed.trends"), components = NULL,
                     anchor = NULL, start.year = NA, end.year = NA, se.na = 0.2, zeros = c("replace", "na")){
  if(inherits(I, "jr2data")) return(I)
  model.type <- match.arg(model.type); zeros <- match.arg(zeros)
  inp <- .jr2_input(I, se); I <- inp$I; se <- inp$se
  names(I)[1] <- "year"
  if(ncol(I) < 2) stop("I needs a year column and at least one index", call. = FALSE)
  if(!is.null(se)){
    if(ncol(se) != ncol(I)) stop("se must have the same columns as I", call. = FALSE)
    names(se) <- names(I)
    se <- se[match(I$year, se[[1]]), ]; se$year <- I$year
  }
  if(!is.na(start.year)) { keep <- I$year >= start.year; I <- I[keep, ]; if(!is.null(se)) se <- se[keep, ] }
  if(!is.na(end.year)) { keep <- I$year <= end.year; I <- I[keep, ]; if(!is.null(se)) se <- se[keep, ] }
  nm <- names(I)[-1]; nI <- length(nm)
  M <- as.matrix(I[, -1, drop = FALSE]); storage.mode(M) <- "double"
  z <- which(M == 0, arr.ind = TRUE)
  if(nrow(z)){
    if(zeros == "replace"){
      warning("zeros in the index series were replaced by 0.1 x index mean; check the residuals", call. = FALSE)
      mu <- colMeans(M, na.rm = TRUE); M[z] <- 0.1*mu[z[, 2]]
    } else M[z] <- NA
  }
  M[M < 0] <- NA
  has <- which(rowSums(is.finite(M)) > 0)
  if(!length(has)) stop("no positive index values", call. = FALSE)
  rows <- seq(min(has), nrow(M))
  yrs <- I$year[rows]
  if(any(diff(yrs) != 1)){                   # fill missing years
    full <- seq(min(yrs), max(yrs))
    M <- M[rows, , drop = FALSE][match(full, yrs), , drop = FALSE]
    S <- if(!is.null(se)) as.matrix(se[rows, -1, drop = FALSE])[match(full, yrs), , drop = FALSE] else NULL
    yrs <- full
  } else {
    M <- M[rows, , drop = FALSE]
    S <- if(!is.null(se)) as.matrix(se[rows, -1, drop = FALSE]) else NULL
  }
  colnames(M) <- nm
  if(model.type == "relative") components <- rep("global", nI)
  if(is.null(components)) components <- nm
  if(length(components) != nI) stop("components must have one entry per index", call. = FALSE)
  comps <- unique(components); comp <- match(components, comps)
  # anchors: one index per component with q = 1
  anc <- rep(FALSE, nI)
  first.obs <- apply(M, 2, function(v) which(is.finite(v))[1])
  nobs <- colSums(is.finite(M))
  for(k in seq_along(comps)){
    w <- which(comp == k)
    a <- intersect(match(anchor, nm), w)
    if(!length(a)){
      if(model.type == "relative") a <- w[order(first.obs[w], -nobs[w])][1] else a <- w[1]
    }
    anc[a[1]] <- TRUE
  }
  if(model.type == "relative" && !anc[1]){          # anchor (reference) index first, as JARA
    o <- c(which(anc), which(!anc))
    M <- M[, o, drop = FALSE]; if(!is.null(S)) S <- S[, o, drop = FALSE]
    nm <- nm[o]; components <- components[o]; comp <- comp[o]; anc <- anc[o]
  }
  long <- do.call(rbind, lapply(seq_len(nI), function(i){
    ok <- which(is.finite(M[, i]))
    if(!length(ok)) return(NULL)
    s <- if(is.null(S)) rep(0, length(ok)) else S[ok, i]
    s[!is.finite(s)] <- se.na
    data.frame(index = nm[i], i = i, t = ok, year = yrs[ok], obs = M[ok, i], se = s)
  }))
  rownames(long) <- NULL
  structure(list(years = yrs, I = data.frame(year = yrs, M, check.names = FALSE, row.names = NULL),
                 se = if(is.null(S)) NULL else data.frame(year = yrs, `colnames<-`(S, nm), check.names = FALSE),
                 SE.I = !is.null(S), long = long, indices = nm, components = comps, comp = comp, anchor = anc,
                 model.type = model.type), class = "jr2data")
}

#' @export
print.jr2data <- function(x, ...){
  cat("JARA2 data:", x$model.type, "model,", length(x$indices), "series,", length(x$components), "component(s),",
      min(x$years), "-", max(x$years), "\n")
  tab <- data.frame(index = x$indices, component = x$components[x$comp], anchor = x$anchor,
                    n = as.vector(table(factor(x$long$index, x$indices))),
                    first = tapply(x$long$year, factor(x$long$index, x$indices), min),
                    last = tapply(x$long$year, factor(x$long$index, x$indices), max), row.names = NULL)
  print(tab, row.names = FALSE)
  invisible(x)
}

# indices and SEs from the supported input formats, as data.frames(year, ...)
.jr2_input <- function(I, se = NULL){
  is_fl <- function(x) inherits(x, c("FLIndex", "FLIndexBiomass"))
  out <- function(I, se){
    I <- as.data.frame(I, check.names = FALSE)
    if(!is.null(se)){ se <- as.data.frame(se, check.names = FALSE); if(all(!is.finite(as.matrix(se[, -1])))) se <- NULL }
    list(I = I, se = se)
  }
  if(is_fl(I)) I <- list(index = I)
  if(inherits(I, "FLIndices") || (is.list(I) && !is.data.frame(I) && length(I) && all(vapply(I, is_fl, TRUE)))){
    if(!requireNamespace("FLCore", quietly = TRUE)) stop("FLIndices input needs the FLCore package", call. = FALSE)
    nm <- names(I); if(is.null(nm) || any(nm == "")) nm <- paste0("index", seq_along(I))
    yrs <- sort(unique(unlist(lapply(I, function(x) as.numeric(dimnames(FLCore::index(x))$year)))))
    Id <- Sd <- data.frame(year = yrs)
    for(k in seq_along(I)){
      x <- I[[k]]; iq <- FLCore::index(x); y <- as.numeric(dimnames(iq)$year)
      v <- tryCatch(FLCore::index.var(x), error = function(e) NULL)
      Id[[nm[k]]] <- as.numeric(iq[1, , 1, 1, 1, 1])[match(yrs, y)]
      Sd[[nm[k]]] <- if(is.null(v) || all(!is.finite(v))) NA_real_ else as.numeric(v[1, , 1, 1, 1, 1])[match(yrs, y)]
    }
    return(out(Id, Sd))
  }
  if(inherits(I, "jb3data")){                              # JABBA3 data object
    yrs <- as.numeric(rownames(I$I))
    return(out(data.frame(year = yrs, I$I, check.names = FALSE), data.frame(year = yrs, I$SE, check.names = FALSE)))
  }
  if(is.list(I) && !is.data.frame(I) && !is.null(I$data$cpue))   # JABBA build_jabba() input
    return(out(I$data$cpue, I$data$se))
  if(is.list(I) && !is.data.frame(I) && !is.null(I$cpue))        # JABBA data list (cpue, se)
    return(out(I$cpue, I$se))
  out(I, se)
}
