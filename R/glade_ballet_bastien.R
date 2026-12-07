#' @title Glade, Ballet and Bastien stochastic Drake model
#'
#' @description Poisson civilization births at rate R*fp*Ne*fl*fi*fc, independent lifetimes, initially empty population. Implements deterministic and exponential lifetime special cases of the survival-integral result; pointwise counts are Poisson, not independent trajectories.
#'
#' @param R Star formation rate per unit time.
#' @param fp Fraction with planetary systems.
#' @param Ne Mean number of potentially habitable planets per system.
#' @param fl Fraction developing life.
#' @param fi Fraction developing intelligence.
#' @param fc Fraction developing communicative technology.
#' @param L Positive mean communicative lifetime.
#' @param t Time since process start, in same units as L.
#' @param lifetime Lifetime distribution: fixed or exponential.
#'
#' @details
#' The birth rate is \code{lambda = R*fp*Ne*fl*fi*fc}. For an initially empty population, the Poisson mean is \code{lambda*min(t,L)} for fixed lifetime and \code{lambda*L*(1-exp(-t/L))} for exponential lifetime.
#' The variance equals the mean and \code{p_any = 1-exp(-mean)}. Births follow a homogeneous Poisson process and lifetimes are independent. R is expressed per unit time; t and L must use that same time unit. Pointwise distributions do not specify independent trajectories.
#' Numeric inputs may be scalars or vectors of a common length; lifetime selects one distribution for the entire call.
#'
#' @section Historical Background:
#' Glade, Ballet and Bastien (2012) introduced a stochastic process treatment of
#' the Drake equation to address the absence of explicit temporal evolution and
#' uncertainty in its classical algebraic expression. Their work relates the
#' appearance and persistence of communicating civilizations to stochastic
#' population dynamics. The present implementation evaluates two restricted
#' lifetime scenarios under homogeneous Poisson arrivals, providing a pointwise
#' count distribution rather than reproducing every temporal extension considered
#' by the authors.
#'
#' @section Assumptions:
#' The population initially contains no communicating civilizations. Successful
#' arrivals follow a homogeneous Poisson process with constant rate
#' lambda=R*fp*Ne*fl*fi*fc. Each arrival has an independent communicating
#' lifetime, either exactly L or exponentially distributed with mean L. Arrival
#' times and lifetimes are independent; civilizations do not interact. Under
#' these assumptions the count at any given t is Poisson with mean equal to the
#' arrival rate multiplied by the integral of lifetime survival over [0,t].
#'
#' @section Limitations:
#' A constant arrival rate neglects Galactic chemical evolution, changing star
#' formation and delays from stellar formation to intelligence. The two lifetime
#' distributions are simplifying scenarios, not observationally constrained
#' survival models. The Poisson variance describes demographic stochasticity with
#' fixed parameters; uncertainty in the Drake factors is not propagated. Counts
#' at successive times are generally correlated even though their marginal
#' distributions are Poisson. This implementation does not simulate trajectories
#' or estimate probabilities of simultaneous signal reception.
#'
#' @section Computational Details:
#' The validator requires finite nonnegative numeric inputs, probabilities in
#' [0,1], a strictly positive L, and scalar or common-length arguments. The
#' lifetime option is selected with match.arg. Fixed lifetimes use pmin(t,L);
#' exponential lifetimes use L*(-expm1(-t/L)) for stable evaluation of the
#' survival integral. The Poisson mean and variance coincide, its standard
#' deviation is the square root, and the probability of a nonzero population is
#' -expm1(-mean). Computation is deterministic and vectorized across input
#' scenarios; both lifetime models approach lambda*L for sufficiently long times.
#'
#' @return Data frame of birth rates, pointwise expected count, variance, SD and probability of at least one.
#'
#' @examples
#' glade_ballet_bastien(2,.5,1,.1,.1,.5,100,c(0,100,1000))
#'
#' @references
#' Glade, N., Ballet, P., and Bastien, O. (2012). A stochastic process approach of the Drake equation parameters. International Journal of Astrobiology, 11, 103-108. \doi{10.1017/S1473550411000413}.
#'
#' @export
glade_ballet_bastien <- function(R,fp,Ne,fl,fi,fc,L,t,
                                lifetime=c("fixed","exponential")) {
  lifetime <- match.arg(lifetime)
  d <- .et_args(list(R=R,fp=fp,Ne=Ne,fl=fl,fi=fi,fc=fc,L=L,t=t),
                c("fp","fl","fi","fc"),"L")
  d$lambda <- with(d,R*fp*Ne*fl*fi*fc)
  exposure <- if(lifetime=="fixed") pmin(d$t,d$L) else
    d$L*(-expm1(-d$t/d$L))
  d$mean <- d$lambda*exposure
  d$variance <- d$mean; d$sd <- sqrt(d$mean)
  d$p_any <- -expm1(-d$mean)
  d
}
