#' @title Westby and Conselice CETI equation
#'
#' @description Evaluates equation (3) from supplied population factors; the paper's stellar-population estimation is not reproduced.
#'
#' @param N_star Number of stars.
#' @param fL Fraction meeting stellar age criterion.
#' @param fHZ Fraction hosting a suitable habitable-zone planet.
#' @param fM Fraction satisfying metallicity criterion.
#' @param L Communicative lifetime in years.
#' @param tau Effective emergence interval in years, positive; L must not exceed tau.
#'
#' @details
#' The model calculates \code{kappa = N_star * fL * fHZ * fM / tau} and \code{N = kappa * L}.
#' The stellar population and habitability factors are supplied by the user. L and tau must use the same time units (years in the original example); L must not exceed tau. This evaluates the expression without reproducing the original stellar-population calibration.
#' Inputs may be scalars or vectors of a common length.
#'
#' @section Historical Background:
#' Westby and Conselice (2020) introduced Astrobiological Copernican weak and
#' strong conditions to constrain the number of communicating extraterrestrial
#' intelligent civilizations (CETI) in the Milky Way. The approach uses
#' terrestrial evolutionary timing as a basis for scenario selection and
#' incorporates stellar ages, metallicity and the occurrence of suitable
#' habitable-zone planets. The current function evaluates the published
#' population-factor expression with supplied inputs rather than reconstructing
#' the authors' Galactic population calculations or selecting a Copernican
#' scenario automatically.
#'
#' @section Assumptions:
#' The stellar population N_star and eligibility fractions fL, fHZ and fM
#' represent the age, suitable-planet and metallicity criteria of the selected
#' scenario. The product assumes the factors can be combined as effective
#' conditional fractions, or that the relevant criteria are independent when
#' marginal fractions are used. The eligible population is distributed over an
#' effective emergence interval tau; the fraction of that interval occupied by
#' communication is L/tau. The scenario assumes terrestrial-like evolutionary
#' conditions can inform other planetary systems and uses a representative
#' communicating lifetime.
#'
#' @section Limitations:
#' The Copernican conditions are hypotheses, not empirical demonstrations that
#' terrestrial evolutionary timing is universal. Stellar age, metallicity and
#' planet occurrence can be correlated. Biological emergence and communicative
#' lifetime remain uncertain; a constant effective emergence rate may be
#' inappropriate for evolving stellar populations. The current calculation does
#' not reproduce the original stellar population synthesis, published uncertainty
#' intervals or distance estimates. It estimates a scenario-dependent
#' expectation, not the number of confirmed civilizations or the probability of
#' detecting them.
#'
#' @section Computational Details:
#' The shared validator accepts finite nonnegative arguments, fractions in [0,1],
#' and strictly positive tau. L and tau must use the same units and the current
#' implementation requires L no greater than tau to maintain a bounded lifetime
#' fraction. Scalars are expanded to a common length. The eligible stellar
#' product divided by tau gives kappa, and multiplication by L gives the expected
#' population. The computation is deterministic with no rounding or uncertainty
#' propagation. A zero eligible population or zero lifetime gives zero expected
#' civilizations. User-supplied population fractions must be calibrated
#' independently.
#'
#' @return Data frame including kappa (per year) and expected communicating civilizations N.
#'
#' @examples
#' westby_conselice(1e11, 0.1, 0.2, 0.5, 100, 1e9)
#'
#' @references
#' Westby, T., and Conselice, C. J. (2020). The Astrobiological Copernican weak and strong limits for intelligent life. The Astrophysical Journal, 896, 58. \doi{10.3847/1538-4357/ab8225}.
#'
#' @export
westby_conselice <- function(N_star, fL, fHZ, fM, L, tau) {
  d <- .et_args(list(N_star=N_star,fL=fL,fHZ=fHZ,fM=fM,L=L,tau=tau),
                c("fL","fHZ","fM"), "tau")
  if (any(d$L > d$tau)) stop("L must not exceed tau", call. = FALSE)
  d$kappa <- with(d, N_star*fL*fHZ*fM/tau)
  d$N <- d$kappa*d$L
  d
}
