#' @title Carter conditional hard-step model
#'
#' @description Rare independent sequential steps, conditional on completing all n by the end of a habitable interval. The r-th completion time divided by T has the Beta(r,n-r+1) distribution in the hard-step limit.
#'
#' @param n Positive integer total hard steps.
#' @param step Integer step index between 1 and n.
#' @param T Positive duration of habitability.
#' @param t Time at which the conditional distribution is evaluated, between 0 and T.
#'
#' @details
#' Conditional on all n rare steps completing within T, \code{t / T} for step r has a Beta(r, n-r+1) distribution. The mean completion time is \code{T * step / (n + 1)}.
#' The conditional CDF and density are evaluated at t; the density has inverse-time units. T and t must use the same time units. This is the rare-hard-step limiting distribution, not an unconditional probability of completing all steps.
#' Inputs may be scalars or vectors of a common length.
#'
#' @section Historical Background:
#' Carter (1983) examined the relation between stellar evolution and the time
#' needed for biological observers to appear. The anthropic argument
#' distinguishes intrinsically improbable evolutionary transitions from their
#' observed timing on a planet where all required transitions have succeeded.
#' Watson (2008) developed the sequential hard-step interpretation further,
#' connecting the predicted spacing of transitions with terrestrial evolutionary
#' history. The function evaluates the conditional rare-step timing distribution
#' associated with this framework rather than inferring a preferred number of
#' steps.
#'
#' @section Assumptions:
#' A habitable interval of fixed duration T contains n obligatory transitions in
#' a prescribed order. Waiting times are modeled as independent exponential
#' variables with constant rates, each sufficiently small that its characteristic
#' timescale greatly exceeds T. In that limiting regime, conditional on
#' completing every step by T, the ordered completion times have the distribution
#' of uniform order statistics. The step indexed by r therefore has a scaled
#' Beta(r,n-r+1) distribution. This conclusion does not require equal rates in
#' the rare-event limit, but does require conditioning on overall success.
#'
#' @section Limitations:
#' The conditional distribution does not estimate the unconditional probability
#' of completing the sequence because the intrinsic transition rates are not
#' provided. The number and identity of genuinely hard steps remain uncertain.
#' Long evolutionary waiting times may also reflect changing environmental
#' prerequisites rather than intrinsically rare biological innovations, as
#' discussed by Mills et al. (2025). Reversible transitions, parallel
#' evolutionary pathways, variable habitability and dependencies among events are
#' omitted. The rare-step approximation is not necessarily adequate when one or
#' more transition timescales are comparable to T.
#'
#' @section Computational Details:
#' Positive integer values of n and step are required, with step no greater than
#' n. T must be strictly positive and t must lie in [0,T]. Scalars are expanded
#' to a common vector length; incompatible lengths and nonfinite values are
#' rejected. Base R stats::pbeta and stats::dbeta evaluate the cumulative
#' probability and density of t/T; the density is divided by T to preserve units.
#' The mean is T*step/(n+1). Evaluation is deterministic and pointwise; no
#' trajectory simulation or parameter fitting is performed.
#'
#' @return Data frame containing conditional CDF, density per time unit, and expected completion time.
#'
#' @examples
#' carter(4, 4, 5, c(1, 3, 5))
#'
#' @references
#' Carter, B. (1983). The anthropic principle and its implications for biological evolution. Philosophical Transactions of the Royal Society of London A. \doi{10.1098/rsta.1983.0096}.
#'
#' Watson, A. J. (2008). Implications of an anthropic model of evolution for emergence of complex life and intelligence. Astrobiology. \doi{10.1089/ast.2006.0115}.
#'
#' Mills et al. (2025). A reassessment of the hard-steps model for the evolution of intelligent life. Science Advances. \url{https://pmc.ncbi.nlm.nih.gov/articles/PMC11827626/}.
#'
#' @export
carter <- function(n, step, T, t) {
  .et_num(n,"n",positive=TRUE,integer=TRUE)
  .et_num(step,"step",positive=TRUE,integer=TRUE)
  d <- .et_args(list(n=n,step=step,T=T,t=t),positive="T")
  if (any(d$step>d$n | d$t>d$T)) stop("Require step <= n and t <= T",call.=FALSE)
  d$cdf <- with(d, stats::pbeta(t/T,step,n-step+1))
  d$density <- with(d, stats::dbeta(t/T,step,n-step+1)/T)
  d$expected_time <- with(d, T*step/(n+1))
  d
}
