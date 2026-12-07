#' @title Kipping joint Bayesian model of life and intelligence
#'
#' @description Numerically evaluates the truncated two-exponential likelihood (equation 6), using independent Jeffreys Beta(1/2,1/2) priors on success fractions over T. Equal prior-mass midpoint grid; no limiting-model Bayes factors are claimed.
#'
#' @param tL Upper bound on elapsed time to first life evidence.
#' @param tI Observed interval from first life evidence to intelligence.
#' @param T Total habitability window, with tL+tI <= T.
#' @param n Number of prior midpoint cells on each axis (2 to 200).
#'
#' @details
#' The success fractions are \code{f = 1-exp(-lambda*T)}; each has an independent Beta(1/2,1/2) prior. Two independent exponential waiting times are conditioned on their sum being at most T.
#' The likelihood integrates over the allowed evidence region (first waiting time at most tL; second between tI and tI+tL; both together at most T), divided by the probability that both steps finish within T. Equal-prior-mass midpoint cells approximate the posterior.
#' Times must share a unit and rates have inverse-time units. Numerical inputs are scalar. The grid is not a calculation of the published limiting-model Bayes factors.
#'
#' @section Historical Background:
#' Kipping (2020) extended Bayesian analyses of terrestrial abiogenesis by
#' considering the early emergence of life together with the relatively late
#' arrival of technological observers. In contrast to models that impose a fixed
#' minimum interval for intelligence, the framework treats both transitions as
#' stochastic processes and conditions on their joint completion within a
#' habitable window. The paper also examined prior construction and compared
#' limiting fast and slow scenarios. The present implementation evaluates a joint
#' likelihood on a prior-weighted numerical grid; it does not compute the
#' published limiting-model Bayes factors.
#'
#' @section Assumptions:
#' Life and intelligence are modeled as successive exponential waiting times with
#' independent constant rates. Intelligence can arise only after life and both
#' transitions must finish by T. The evidence restricts the first waiting time to
#' at most tL and the second to the interval from tI to tI+tL, subject to their
#' sum not exceeding T. Independent Jeffreys Beta(1/2,1/2) priors are applied to
#' the success fractions over T, which are transformed to exponential rates. The
#' evidence times and total habitable interval are fixed for a given calculation.
#'
#' @section Limitations:
#' The inferred rates depend on the assumed exponential waiting-time model, prior
#' construction, dating constraints and habitability duration. Terrestrial
#' evolutionary history may reflect environmental thresholds, multiple
#' transitions or nonconstant hazards. The framework does not represent those
#' mechanisms explicitly or infer occurrence rates directly from a sample of
#' exoplanets. The finite grid cannot resolve arbitrarily extreme rates;
#' convergence and sensitivity to evidence times should be examined. The returned
#' joint masses are not the Bayes factors reported in the paper and must not be
#' interpreted as a reproduction of its limiting-model odds.
#'
#' @section Computational Details:
#' All three time parameters must be finite positive scalars and tL+tI must not
#' exceed T. The integer n is restricted to [2,200], generating n squared cells
#' from equally spaced quantiles of independent Beta priors. Each success
#' fraction is transformed using -log1p(-f)/T. For each rate pair,
#' stats::integrate evaluates the conditional likelihood in first-event CDF space
#' with relative tolerance 1e-8 and up to 200 subdivisions; the evidence integral
#' is split into analytic and numerical pieces. Likelihoods are bounded
#' numerically to [0,1] and normalized to posterior cell masses. Runtime grows at
#' least quadratically with n; numerical integration errors or extreme-rate
#' underflow may require review. No model evidence or limiting Bayes factors are
#' returned.
#'
#' @return Data frame of both success fractions, both rates, conditional likelihood and joint posterior mass.
#'
#' @examples
#' kipping(.304,4.1,5.304,n=10)
#'
#' @references
#' Kipping, D. (2020). An objective Bayesian analysis of life's early start and our late arrival. PNAS, 117, 11995-12003. \doi{10.1073/pnas.1921655117}.
#'
#' Spiegel, D. S., and Turner, E. L. (2012). Bayesian analysis of the astrobiological implications of life's early emergence on Earth. PNAS. \doi{10.1073/pnas.1111694108}.
#'
#' @export
kipping <- function(tL,tI,T,n=30L) {
  for(nm in c("tL","tI","T")) .et_num(get(nm),nm,positive=TRUE,scalar=TRUE)
  .et_num(n,"n",lower=2,upper=200,scalar=TRUE,integer=TRUE)
  if(tL+tI>T) stop("Require tL + tI <= T",call.=FALSE)
  f <- stats::qbeta((seq_len(n)-0.5)/n,.5,.5)
  d <- expand.grid(f_life=f,f_intelligence=f)
  d$lambda_life <- -log1p(-d$f_life)/T
  d$lambda_intelligence <- -log1p(-d$f_intelligence)/T
  # Integrate in the CDF of the first exponential: u=1-exp(-a*x).
  # This removes its density and keeps the integrand numerically bounded.
  calc <- function(a,b) {
    integrate_u <- function(fun,lo,hi) {
      if(hi<=lo) return(0)
      stats::integrate(fun,lo,hi,rel.tol=1e-8,abs.tol=0,
                       subdivisions=200L)$value
    }
    x_at <- function(u) -log1p(-u)/a
    denom <- integrate_u(function(u) .et_prob(b,pmax(0,T-x_at(u))),
                         0,.et_prob(a,T))
    upper <- tI+tL
    # Probability in the permitted evidence rectangle intersected with x+y<=T.
    cut <- min(tL,max(0,T-upper))
    flat <- .et_prob(a,cut)*exp(-b*tI)*.et_prob(b,tL)
    curved <- integrate_u(function(u) exp(-b*tI)*
      .et_prob(b,pmax(0,T-x_at(u)-tI)),.et_prob(a,cut),.et_prob(a,tL))
    min(1,max(0,(flat+curved)/denom))
  }
  d$likelihood <- mapply(calc,d$lambda_life,d$lambda_intelligence)
  d$posterior_mass <- .et_weights(d$likelihood)
  d
}
