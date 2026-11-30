#' JARA2: Bayesian state-space population trend analysis for Red List assessments in RTMB
#'
#' The next generation of JARA (Just Another Red-list Assessment; Sherley et al. 2020, Winker et al.). Main
#' functions: [jara2()] (fit and assess), [jr2_iucn()] (criteria A1 and A2), [jr2_retro()] (retrospective analysis and
#' hindcast cross-validation), [jr2_diags()], [jr2_jointindex()], the plots ([jrplots], [jrplots_jb3], [jaraplot2()]) and [jarainput2jara2()] for JARA
#' inputs.
#' @references
#' Sherley, R.B., Winker, H., Rigby, C.L., Kyne, P.M., Pollom, R., Pacoureau, N., et al. (2020). Estimating IUCN Red
#' List population reduction: JARA - a decision-support tool applied to pelagic sharks. Conservation Letters 13,
#' e12688. doi:10.1111/conl.12688
#'
#' Winker, H., Pacoureau, N. and Sherley, R.B. (2020). JARA: 'Just Another Red-List Assessment'. bioRxiv 672899.
#' doi:10.1101/672899
#' @keywords internal
#' @importFrom ggplot2 .data
"_PACKAGE"

#' JARA example datasets
#'
#' `jrdat`: the example datasets of JARA, each a list with `I` (data.frame(year, indices)) and, for relative indices,
#' `SE` (log-scale standard errors): `Afr_penguin`, `Cape_gannet`, `Mountain_zebra` (census counts by colony or
#' reserve), `StripedMarlin_IO_CPUE`, `Bluemarlin_Atl_CPUE`, `Bluemarlin_ICCAT`, `SmoothhoundShark`,
#' `Yellowspot_skate` (relative indices). `jara.examples`: the settings used in the JARA examples (generation length,
#' model type).
#' @format lists and a data.frame
#' @source JARA (https://github.com/Henning-Winker/JARA)
#' @name jrdat
#' @aliases jara.examples
#' @docType data
NULL
