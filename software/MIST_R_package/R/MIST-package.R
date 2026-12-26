#' Prior-aware effect size estimation for ultra-low-replicate RNA-seq
#'
#' @description
#' MIST combines informative-prior shrinkage with a prior quality
#' assessment step for differential expression analysis at ultra-low
#' replicate numbers.
#'
#' @details
#' The package exposes a single high-level entry point, \code{\link{mist}},
#' that runs the four-stage MIST workflow on a counts matrix and an
#' optional pre-computed external expression atlas prior.  An
#' \code{alignment_score} attribute indicates whether prior-informed
#' shrinkage is likely to improve effect-size estimates for the given
#' pilot data.
#'
#' @section Main functions:
#' \itemize{
#'   \item \code{\link{mist}}: run the full MIST workflow.
#'   \item \code{\link{alignment_score}}: compute prior-data alignment.
#'   \item \code{\link{load_atlas_csv}}: load an external atlas prior.
#' }
#'
#' @author MIST Development Team
#' @keywords internal
"_PACKAGE"
