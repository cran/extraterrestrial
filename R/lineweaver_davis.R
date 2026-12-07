#' @title Lineweaver and Davis biogenesis lottery
#'
#' @description Uniform prior on per-interval biogenesis probability q. Conditions on biogenesis occurring by N_intervals; observed success in the first interval. Uses equally spaced midpoint quadrature.
#'
#' @param N_intervals Number of possible biogenesis intervals (positive integer).
#' @param n Number of midpoint grid cells.
#'
#' @details
#' For a per-interval success probability q, the conditional likelihood is \code{q / (1 - (1-q)^N_intervals)}. The grid uses midpoint values of q between zero and one.
#' The prior is uniform in q. The likelihood is normalized across the grid to obtain discrete posterior masses; \code{cdf} is their cumulative sum. N_intervals represents equal-duration opportunities, not a physical time unit.
#' Both arguments are scalar. Grid resolution affects numerical accuracy.
#'
#' @section Historical Background:
#' Lineweaver and Davis (2002) investigated whether the relatively early
#' emergence of terrestrial life provides evidence about the frequency of
#' abiogenesis on comparable planets. Their discrete lottery formulation
#' explicitly accounts for the fact that observers necessarily inhabit a world
#' where life originated. Spiegel and Turner (2012) subsequently examined the
#' related continuous-time problem and emphasized the dependence of inference on
#' prior distributions. This implementation retains a restricted first-interval
#' observation and a uniform prior on the per-interval success probability.
#'
#' @section Assumptions:
#' The available interval is divided into N_intervals equal opportunities. Before
#' the first success, each opportunity is an independent Bernoulli trial with the
#' same probability q. The observation is that biogenesis occurred during the
#' first opportunity, conditional on at least one success occurring within the
#' full window. The probability of that conditioning event is
#' 1-(1-q)^N_intervals. A uniform prior on q is imposed; planets to which the
#' inference is transferred are assumed to share the same underlying success
#' probability.
#'
#' @section Limitations:
#' Only one known biosphere supplies the motivating observation, and neither the
#' duration of the first interval nor the total permissible interval is
#' established exactly. Different choices of discretization, conditioning window
#' and prior can change the posterior. The function does not integrate geological
#' dating uncertainty or represent environments with different abiogenesis
#' mechanisms. The result is a posterior for the probability of success per
#' stipulated interval, not a measured universal probability of extraterrestrial
#' life or a probability per unit time.
#'
#' @section Computational Details:
#' N_intervals must be a positive integer scalar and n an integer from 2 to
#' 100000. The open unit interval is partitioned into n equal cells and evaluated
#' at their midpoints, avoiding singular endpoint expressions. The denominator is
#' evaluated as -expm1(N_intervals*log1p(-q)) for numerical stability. Likelihood
#' weights are normalized to discrete posterior masses and cumulatively summed in
#' ascending q order. The masses are not continuous density values; convergence
#' should be checked by increasing n. If N_intervals equals one, the likelihood
#' is constant and the posterior equals the uniform prior.
#'
#' @return Data frame of q, relative likelihood, posterior mass and cumulative posterior probability.
#'
#' @examples
#' lineweaver_davis(5, n=1000)
#'
#' @references
#' Lineweaver, C. H., and Davis, T. M. (2002). Does the rapid appearance of life on Earth suggest that life is common in the universe? Astrobiology. \doi{10.1089/153110702762027871}.
#'
#' Spiegel, D. S., and Turner, E. L. (2012). Bayesian analysis of the astrobiological implications of life's early emergence on Earth. PNAS. \doi{10.1073/pnas.1111694108}.
#'
#' @export
lineweaver_davis <- function(N_intervals, n=2000L) {
  .et_num(N_intervals,"N_intervals",positive=TRUE,scalar=TRUE,integer=TRUE)
  .et_grid_n(n)
  q <- (seq_len(n)-0.5)/n
  likelihood <- q / (-expm1(N_intervals*log1p(-q)))
  mass <- .et_weights(likelihood)
  data.frame(q=q,likelihood=likelihood,posterior_mass=mass,cdf=cumsum(mass))
}
