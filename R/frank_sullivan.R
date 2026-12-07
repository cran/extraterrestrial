#' @title Frank and Sullivan technological species model
#'
#' @description Expected historical number of technological species (not currently active civilizations).
#'
#' @param N_star Number of stars formed over the population history.
#' @param fp Fraction of stars hosting planets.
#' @param ne Mean number of habitable-zone planets per planetary system.
#' @param fbt Probability that a habitable-zone planet produces a technological species.
#'
#' @details
#' The expected number is calculated as \eqn{A=N_* f_p n_e f_{bt}}.
#' The astrophysical factor is \code{N_ast = N_star * fp * ne}. The one-event threshold is \code{1 / N_ast} when this factor is positive; otherwise it is undefined (\code{NA}).
#' The result is a historical expectation, not a count of civilizations active at the same time. Fractions are between zero and one; inputs may be scalars or vectors of a common length.
#'
#' @section Historical Background:
#' Frank and Sullivan (2016) reformulated the Drake equation using advances in
#' knowledge of exoplanet populations to investigate whether technological
#' species have ever arisen elsewhere in cosmic history. Rather than estimating
#' the number of civilizations that are communicating at the present epoch, the
#' formulation separates the astrophysical inventory of opportunities from the
#' uncertain biological and technological probability. This removes the need to
#' specify a communicative lifetime for the historical expectation and allows
#' exploration of the probability threshold corresponding to one expected event.
#'
#' @section Assumptions:
#' N_star denotes the total stellar population formed over the chosen region and
#' historical interval. The planet-host fraction and mean number of suitable
#' planets per planetary system summarize that population. fbt is the conditional
#' probability of a technological species emerging on such a planet at least
#' once. The product represents an expected count of successful planetary
#' opportunities, treating each as contributing at most one counted outcome.
#' Independence among planets is not required for linearity of expectation, but
#' the same effective probability must appropriately characterize the
#' opportunities.
#'
#' @section Limitations:
#' The historical expected count is not the number of extant civilizations or the
#' probability of actual coexistence. The reciprocal threshold corresponds to an
#' expectation of one event, not certainty of one event or a confidence bound.
#' Unknown differences in planetary history, correlated emergence, or multiple
#' technological species per planet are not represented explicitly. The
#' biological factor is user-supplied and remains unconstrained by the function.
#' Neither the original astronomical parameter estimates nor a probability
#' distribution of realized counts is calculated.
#'
#' @section Computational Details:
#' The internal validator accepts finite nonnegative numeric inputs, restricts fp
#' and fbt to [0,1], and permits scalars or vectors of a common length. The
#' astrophysical factor is evaluated as N_star*fp*ne, followed by multiplication
#' by fbt. The threshold is its reciprocal where positive; zero opportunity
#' yields NA for the threshold and zero expected events. If the threshold exceeds
#' one, one expected event cannot be reached within the allowed probability
#' range. All calculations are deterministic and vectorized, with no rounding of
#' expected counts or stochastic sampling. Extreme products may exceed
#' floating-point range.
#'
#' @return Data frame of inputs, astrophysical factor, expected number A, and one-expected-event threshold.
#'
#' @examples
#' frank_sullivan(1e11, 0.8, 0.2, 1e-8)
#'
#' @references
#' Frank, A., and Sullivan, W. T., III (2016). A new empirical constraint on the prevalence of technological species in the universe. Astrobiology, 16, 359-362. \doi{10.1089/ast.2015.1418}.
#'
#' @export
frank_sullivan <- function(N_star, fp, ne, fbt) {
  d <- .et_args(list(N_star=N_star, fp=fp, ne=ne, fbt=fbt), c("fp","fbt"))
  d$N_ast <- with(d, N_star * fp * ne)
  d$A <- d$N_ast * d$fbt
  d$fbt_one <- ifelse(d$N_ast > 0, 1 / d$N_ast, NA_real_)
  d
}
