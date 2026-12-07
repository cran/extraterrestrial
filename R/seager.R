#' @title The Seager Equation (2013)
#'
#' @description
#' Estimates the number of exoplanets with detectable atmospheric
#' biosignatures in a specified stellar observational sample. The model
#' integrates astronomical suitability, observational accessibility,
#' biological occurrence, and gaseous biosignature detectability.
#' Unlike the Drake equation, it does not require intelligent life
#' or the development of communication technology.
#'
#' @param Ns Number of stars considered in the observational sample.
#'   Must be non-negative. Non-integer values are permitted when
#'   representing an effective or expected sample size.
#' @param fQ Fraction of sampled stars sufficiently quiet for the
#'   observational strategy. Dimensionless; must be between 0 and 1.
#' @param fHZ Fraction of quiet stars hosting rocky planets within
#'   the habitable zone. Dimensionless; must be between 0 and 1.
#' @param fo Fraction of eligible planets accessible to the specified
#'   observational strategy. Dimensionless; must be between 0 and 1.
#' @param fL Fraction of the eligible observable planets supporting
#'   life. Dimensionless; must be between 0 and 1.
#' @param fS Fraction of inhabited eligible planets on which life
#'   produces an atmospheric biosignature gas detectable under the
#'   specified observational conditions. Dimensionless; must be
#'   between 0 and 1.
#'
#' @details
#' The Seager equation is expressed as:
#'
#' \deqn{N = N_s f_Q f_{HZ} f_o f_L f_S}
#'
#' The first four factors define an effective observationally
#' accessible population of candidate planets:
#'
#' \deqn{N_{obs} = N_s f_Q f_{HZ} f_o}
#'
#' The remaining factors describe biological occurrence and the
#' detectability of biological atmospheric emissions:
#'
#' \deqn{N = N_{obs} f_L f_S}
#'
#' This decomposition is an algebraic rearrangement of the original
#' formulation, not a new astrobiological equation. It distinguishes
#' target selection from biological and chemical detectability.
#' The estimate is specific to the stellar sample, observing strategy,
#' and biosignature criteria represented by the input parameters
#' (Powell, 2013; Maccone, 2015).
#'
#' @section Historical Background:
#' Sara Seager introduced the equation in 2013 as a biosignature-focused
#' adaptation of the Drake equation. In an interview published that
#' year, she described a search strategy centred on small host stars,
#' transiting rocky planets, and atmospheric spectroscopy (Powell, 2013).
#' The conceptual emphasis shifted from technological communication
#' to evidence of biological activity, including microbial metabolism.
#'
#' The chemical basis of such searches is developed in the biomass
#' and atmospheric chemistry framework of Seager, Bains and Hu (2013)
#' and in the review by Seager and Bains (2015). These publications
#' provide theoretical context rather than the original six-factor
#' equation. Maccone (2015) subsequently developed a statistical
#' extension in which the factors are treated as random variables.
#'
#' @section Assumptions:
#' The following assumptions describe the interpretation adopted
#' for this implementation of the classical model:
#'
#' \enumerate{
#'   \item All factors refer to a consistent stellar population,
#'   observational strategy, and detection criterion.
#'   \item Successive fractions describe conditional selection or
#'   occurrence within the eligible population. Independence between
#'   these successive events is not required when conditional
#'   fractions are used.
#'   \item The conversion from eligible host stars to candidate
#'   planets uses an effective single-candidate-per-host approximation.
#'   Multiple eligible planets per star are not explicitly counted.
#'   \item The habitable-zone and rocky-planet criteria define a
#'   target-selection domain, not proof of actual habitability.
#'   \item The biosignature fraction incorporates both biological
#'   production and sufficient atmospheric detectability under the
#'   assumed observing conditions.
#'   \item Fixed input values represent a specified scenario rather
#'   than probability distributions over uncertain parameters.
#' }
#'
#' @section Limitations:
#' \enumerate{
#'   \item \strong{Biological uncertainty.} The occurrence of life on
#'   eligible exoplanets is poorly constrained by independent examples.
#'   \item \strong{Chemical specificity.} Nonbiological chemistry can
#'   generate gases also associated with metabolism. Detection of a
#'   gas alone is therefore insufficient to establish a biological
#'   source (Seager, Bains and Hu, 2013; Seager and Bains, 2015).
#'   \item \strong{Atmospheric persistence.} Biological production,
#'   chemical destruction, transport, and atmospheric composition
#'   jointly influence gas abundance. These processes are not simulated
#'   explicitly by the six-factor equation.
#'   \item \strong{Observational selection.} Detectability is affected
#'   by stellar activity, observing geometry, instrument sensitivity,
#'   and spectral interference. The model aggregates such effects into
#'   fractions and does not perform instrument-level calculations.
#'   \item \strong{Restricted target domain.} The classical formulation
#'   targets rocky habitable-zone planets and does not explicitly
#'   represent other possible environments for life. Habitability is
#'   more complex than orbital location alone (Seager, 2013).
#'   \item \strong{Planetary multiplicity.} The host-star fraction is
#'   not equivalent to the mean number of eligible planets per star
#'   when systems contain more than one candidate planet.
#'   \item \strong{Uncertainty propagation.} Evaluation with fixed
#'   inputs yields no uncertainty interval or predictive distribution.
#'   Statistical extensions require additional modelling assumptions
#'   (Maccone, 2015).
#' }
#'
#' The equation is a scenario-based estimator, not a method for
#' establishing the biological origin of a measured spectral feature.
#'
#' @section Computational Details:
#' The model is evaluated using double-precision numeric arithmetic
#' and the internal validation and multiplication functions shared
#' by the extraterrestrial package.
#'
#' \enumerate{
#'   \item All inputs must be non-empty, finite, real numeric vectors
#'   without dimensions or additional object classes.
#'   \item All inputs must be non-negative. The five fraction
#'   parameters must be within the closed interval [0, 1].
#'   \item Inputs must have a common length or length one. Scalars
#'   are recycled across parameter scenarios.
#'   \item Missing, infinite, complex, negative, or incompatible
#'   inputs generate an error.
#'   \item Any scenario with a zero-valued factor returns zero.
#'   \item Non-finite products generate an error. Very small positive
#'   products may underflow to zero due to finite numerical precision.
#' }
#'
#' The function is deterministic, supports vectorized evaluation,
#' and requires no external R packages for numerical computation.
#' It does not estimate parameter values or sample their distributions.
#'
#' @return
#' A non-negative numeric vector containing the model-estimated
#' number of planets with detectable biogenic atmospheric signatures
#' for each parameter scenario. The result is an expected count
#' under the supplied assumptions and may be fractional. It is not
#' a probability, an observed planet count, or a confirmation of life.
#' Because the five fractions are bounded by one, the mathematical
#' result cannot exceed the corresponding input value of \code{Ns}.
#'
#' @author
#' Chester C. Deocaris
#' (Scholarly synthesis, computational methodology,
#' R implementation, and scientific documentation).
#'
#' @references
#' Powell, D. (2013).
#' The Drake Equation Revisited: Interview with Planet Hunter Sara Seager.
#' Astrobiology Magazine; republished by Space.com, September 6, 2013.
#' \url{https://www.space.com/22648-drake-equation-alien-life-seager.html}
#'
#' Seager, S. (2013).
#' Exoplanet habitability.
#' \emph{Science}, 340(6132), 577-581.
#' \doi{10.1126/science.1232226}
#'
#' Seager, S., Bains, W., and Hu, R. (2013).
#' A biomass-based model to estimate the plausibility of exoplanet
#' biosignature gases.
#' \emph{The Astrophysical Journal}, 775(2), 104.
#' \doi{10.1088/0004-637X/775/2/104}
#'
#' Seager, S., and Bains, W. (2015).
#' The search for signs of life on exoplanets at the interface of
#' chemistry and planetary science.
#' \emph{Science Advances}, 1(2), e1500047.
#' \doi{10.1126/sciadv.1500047}
#'
#' Maccone, C. (2015).
#' Statistical Drake-Seager Equation for exoplanet and SETI searches.
#' \emph{Acta Astronautica}, 115, 277-285.
#' \doi{10.1016/j.actaastro.2015.05.005}
#'
#' Seager, S. (2018).
#' The search for habitable planets with biosignature gases framed by a
#' 'Biosignature Drake Equation'.
#' \emph{International Journal of Astrobiology}, 17(4), 294-302.
#' \doi{10.1017/S1473550417000052}
#'
#' @seealso
#' \code{\link{drake}}, \code{\link{fhlwb}}
#'
#' @examples
#' # Example 1: Corrected original package example
#' seager(Ns = 500, fQ = 0.5, fHZ = 0.2,
#'        fo = 0.05, fL = 0.5, fS = 0.45)
#'
#' # Example 2: Hypothetical low biological occurrence
#' seager(10000, 0.5, 0.2, 0.05, 0.01, 0.1)
#'
#' # Example 3: Hypothetical high biological occurrence
#' seager(10000, 0.5, 0.2, 0.05, 0.9, 0.8)
#'
#' # Example 4: Variable stellar sample size
#' seager(c(100, 1000, 10000), 0.5, 0.2, 0.05, 0.5, 0.4)
#'
#' # Example 5: Variable biosignature detectability
#' seager(10000, 0.5, 0.2, 0.05, 0.5, c(0.01, 0.1, 0.5, 1))
#'
#' # Example 6: Zero biosignature detectability
#' seager(10000, 0.5, 0.2, 0.05, 0.5, 0)
#'
#' @export
seager <- function(Ns, fQ, fHZ, fo, fL, fS) {
  args <- list(Ns = Ns, fQ = fQ, fHZ = fHZ,
               fo = fo, fL = fL, fS = fS)
  .validate_inputs(args, fractions = c("fQ", "fHZ", "fo", "fL", "fS"))
  .model_product(args)
}
