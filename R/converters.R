#' Convert a JARA `build_jara()` object to JARA2
#'
#' Maps the data and settings of a JARA input (from `JARA::build_jara()`) to the arguments of [jara2()] and fits the
#' model, so existing JARA scripts need only one changed line. Settings without a JARA2 counterpart (`proc.pen`,
#' `backcast.na`) are dropped with a message. `mixed.trends` inputs map to `model.type = "mixed.trends"`.
#' @param jarainput object from `JARA::build_jara()`
#' @param run fit the model (default) or return the argument list for [jara2()]
#' @param ... further arguments to [jara2()] (override the converted ones)
#' @return a `jara2` fit, or a list of arguments
#' @examples
#' \dontrun{
#' jrin <- JARA::build_jara(I = jrdat$Afr_penguin$I, GL = 9, model.type = "census")
#' fit  <- jarainput2jara2(jrin)
#' }
#' @export
jarainput2jara2 <- function(jarainput, run = TRUE, ...){
  s <- jarainput$settings; d <- jarainput$data
  mt <- if(isTRUE(s$mixed.trends)) "mixed.trends" else s$model.type
  vw <- s$variance.weighting
  tb <- if(isFALSE(s$timeblock) || is.null(s$timeblock)) NULL else s$timeblock
  args <- list(I = d$I, se = if(isTRUE(s$SE.I)) d$se else NULL, model.type = mt, GL = s$GL, defaults = "jara",
               assessment = s$assessment, scenario = s$scenario, fixed.obsE = s$fixed.obsE,
               variance.weighting = vw, sigma.proc.fixed = s$sigma.proc.fixed, timeblock = tb,
               proj.mod = s$proj.mod, pk.prior = s$pk.prior, proj.r = s$proj.r, proj.stoch = s$proj.stoch)
  if(!is.null(s$pk.i) && mt != "relative" && length(unique(s$pk.i)) > 1) args$pk.i <- s$pk.i
  if(length(s$pk.yr) && !identical(as.numeric(s$pk.yr), as.numeric(d$yr))) args$pk.yr <- s$pk.yr
  if(!is.null(s$proj.yrs.user)) message("proj.yrs.user is not used: JARA2 sets the projection years from GL")
  if(any(s$bc != 0)) message("backcast.na is not used by JARA2")
  args <- utils::modifyList(args, list(...))
  if(!run) return(args)
  do.call(jara2, args)
}
