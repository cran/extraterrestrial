#' @title The Drake Equation (1961)
#'
#' @description
#' Estimates the expected number of extraterrestrial technological
#' civilizations in the Milky Way galaxy that are capable of
#' producing detectable interstellar signals. The model integrates
#' astronomical, biological, evolutionary, and technological
#' parameters within a multiplicative mathematical framework.
#'
#' @param R Mean rate of star formation in the Milky Way galaxy,
#'   expressed in stars per year. Must be non-negative.
#'
#' @param fp Fraction of stars possessing planetary systems.
#'   Dimensionless and bounded between 0 and 1.
#'
#' @param Ne Mean number of potentially habitable planets per
#'   planetary system. Must be non-negative.
#'
#' @param fl Fraction of potentially habitable planets on which
#'   life emerges. Dimensionless and bounded between 0 and 1.
#'
#' @param fi Fraction of life-bearing planets on which intelligent
#'   life evolves. Dimensionless and bounded between 0 and 1.
#'
#' @param fc Fraction of intelligent-life-bearing planets on which
#'   civilizations develop technologies capable of producing
#'   detectable interstellar signals.
#'   Dimensionless and bounded between 0 and 1.
#'
#' @param L Mean duration during which a technological civilization
#'   remains detectable, expressed in years. Must be non-negative.
#'
#' @details
#' The classical Drake equation is expressed as:
#'
#' \deqn{N = R f_p n_e f_l f_i f_c L}
#'
#' where \eqn{N} represents the expected number of detectable
#' technological civilizations in the galaxy.
#'
#' The first three parameters describe the astronomical conditions
#' associated with the formation of potentially habitable planetary
#' environments. The subsequent two parameters describe the emergence
#' of life and the evolution of intelligence, respectively. The final
#' two parameters characterize technological detectability and the
#' duration of the detectable phase.
#'
#' The equation may alternatively be represented as:
#'
#' \deqn{N = \Gamma_c L}
#'
#' where:
#'
#' \deqn{\Gamma_c = R f_p n_e f_l f_i f_c}
#'
#' Here, \eqn{\Gamma_c} represents the effective formation rate
#' of detectable technological civilizations per year.
#'
#' Under an approximately stationary population model, the product
#' of this formation rate and the mean duration of detectability
#' provides an estimate of the expected number of detectable
#' civilizations (Kipping and Lewis, 2025).
#'
#' @section Historical Background:
#'
#' The Drake equation was formulated by Frank Donald Drake in
#' 1961 during a scientific meeting at the National Radio Astronomy
#' Observatory in Green Bank, West Virginia, United States.
#'
#' Originally developed to organize discussions concerning the
#' search for extraterrestrial intelligence (SETI), the equation
#' provided a structured framework for examining the astronomical,
#' biological, and technological factors governing the potential
#' existence of detectable extraterrestrial civilizations.
#'
#' Drake subsequently presented the framework in his 1965
#' publication and revisited its scientific foundations and
#' historical development in 2013.
#'
#' Advances in observational astronomy, particularly the discovery
#' and characterization of extrasolar planets, have improved the
#' empirical basis of several astronomical parameters. However,
#' parameters associated with biological emergence, intelligence,
#' and technological longevity remain substantially uncertain.
#'
#' Molina Molina (2019) examined the need to standardize the Drake
#' equation and proposed a generalized mathematical formulation
#' incorporating the classical equation as a particular case.
#'
#' @section Assumptions:
#'
#' The classical Drake equation, as implemented in this function,
#' is interpreted under the following assumptions:
#'
#' \enumerate{
#'
#'   \item The astronomical and biological parameters represent
#'   population-level averages or representative values applicable
#'   to the astronomical system under consideration.
#'
#'   \item The formation rate of detectable technological
#'   civilizations is approximately stationary over the timescale
#'   relevant to their detectable lifetimes.
#'
#'   \item The emergence of life, intelligence, and detectable
#'   technology can be represented using successive conditional
#'   fractions.
#'
#'   \item The duration of technological detectability can be
#'   represented by a mean lifetime.
#'
#'   \item The multiplicative formulation provides an aggregate
#'   population-level expectation rather than an explicit
#'   representation of individual planetary histories.
#'
#' }
#'
#' The multiplicative structure does not, by itself, require the
#' biological transitions to be statistically independent because
#' the relevant fractions may represent conditional probabilities.
#'
#' These assumptions describe the interpretation adopted in the
#' present computational implementation and are consistent with
#' the classical formulation and subsequent mathematical analyses
#' (Drake, 2013; Molina Molina, 2019; Kipping and Lewis, 2025).
#'
#' @section Limitations:
#'
#' Although the Drake equation provides a systematic framework
#' for examining the prevalence of extraterrestrial technological
#' civilizations, its predictive capability is constrained by
#' uncertainties in several model parameters.
#'
#' \enumerate{
#'
#'   \item \strong{Biological uncertainty.}
#'   The frequency of abiogenesis and the probability of
#'   intelligent life emerging remain poorly constrained because
#'   independent extraterrestrial examples have not been confirmed.
#'
#'   \item \strong{Technological uncertainty.}
#'   The probability that intelligent life develops detectable
#'   technologies cannot presently be established from a
#'   representative extraterrestrial population.
#'
#'   \item \strong{Lifetime uncertainty.}
#'   The mean duration of technological detectability remains
#'   uncertain and can substantially influence the calculated
#'   number of civilizations (Drake, 2013).
#'
#'   \item \strong{Temporal simplification.}
#'   The classical formulation does not explicitly represent
#'   temporal variations in star formation, planetary evolution,
#'   biological emergence, or technological development.
#'
#'   \item \strong{Spatial simplification.}
#'   The model does not explicitly account for the spatial
#'   distribution of civilizations, interstellar distances,
#'   migration, or signal propagation.
#'
#'   \item \strong{Population constraints.}
#'   The classical equation does not explicitly impose a finite
#'   carrying capacity for technological populations
#'   (Kipping and Lewis, 2025).
#'
#'   \item \strong{Uncertainty propagation.}
#'   A deterministic evaluation using fixed parameter values
#'   does not provide a probability distribution, confidence
#'   interval, or credible interval for the resulting estimate.
#'
#' }
#'
#' Consequently, the calculated value should be interpreted as
#' a conditional mathematical expectation under the specified
#' parameter assumptions rather than an observationally established
#' population of extraterrestrial civilizations.
#'
#' @section Computational Details:
#'
#' The function evaluates the classical seven-parameter Drake
#' equation using double-precision numerical arithmetic.
#'
#' Input validation is performed through an internal validation
#' routine shared by the mathematical models implemented in the
#' extraterrestrial package.
#'
#' The following computational conditions apply:
#'
#' \enumerate{
#'
#'   \item All arguments must be non-empty, finite, real numeric
#'   vectors without dimensions or additional object classes.
#'
#'   \item All parameter values must be non-negative.
#'
#'   \item Fraction parameters \code{fp}, \code{fl}, \code{fi},
#'   and \code{fc} must fall within the closed interval [0, 1].
#'
#'   \item The parameters \code{R}, \code{Ne}, and \code{L}
#'   are not restricted to integer values.
#'
#'   \item Arguments must have a common vector length or
#'   length one.
#'
#'   \item Length-one arguments are recycled across multiple
#'   parameter scenarios.
#'
#'   \item Missing values, infinite values, complex numbers,
#'   and incompatible vector lengths generate an error.
#'
#'   \item A scenario containing any zero-valued multiplicative
#'   parameter returns zero.
#'
#'   \item Non-finite products arising from numerical overflow
#'   generate an error.
#'
#'   \item Extremely small positive products may underflow
#'   to zero because of finite numerical precision.
#'
#' }
#'
#' The function supports vectorized scenario analysis without
#' requiring explicit iteration by the user.
#'
#' The implementation is deterministic: identical valid input
#' parameters produce identical numerical results. It does not
#' internally generate random variables or estimate parameter
#' distributions.
#'
#' No external R package is required for the evaluation of
#' this mathematical model.
#'
#' @return
#' A numeric vector containing the expected number of detectable
#' extraterrestrial technological civilizations for each
#' parameter scenario.
#'
#' The returned value is dimensionless, non-negative, and may
#' be fractional because it represents a mathematical expectation
#' rather than an observed population count.
#'
#' A value below one does not necessarily imply the absence of
#' extraterrestrial civilizations. Similarly, a value above one
#' does not establish their existence.
#'
#' The calculated value is not a probability.
#'
#' @author
#' Chester C. Deocaris
#' (Scholarly synthesis, computational methodology,
#' R implementation, and scientific documentation).
#'
#' @references
#'
#' Drake, F. D. (1965).
#' The radio search for intelligent extraterrestrial life.
#' In G. Mamikunian and M. H. Briggs (Eds.),
#' \emph{Current Aspects of Exobiology} (pp. 323-345).
#' Pergamon Press.
#' \url{https://www.sciencedirect.com/book/9781483200477/current-aspects-of-exobiology}
#'
#' Drake, F. (2013).
#' Reflections on the Equation.
#' \emph{International Journal of Astrobiology}, 12(3), 173-176.
#' \doi{10.1017/S1473550413000207}
#'
#' Molina Molina, J. A. (2019).
#' Searching for a standard Drake equation.
#' \emph{Journal of the British Interplanetary Society},
#' 72(8), 259-265.
#' \url{https://bis-space.com/shop/product/searching-for-a-standard-drake-equation/}
#' Preprint: \doi{10.48550/arXiv.1912.01783}
#'
#' Kipping, D., and Lewis, G. (2025).
#' Do SETI optimists have a fine-tuning problem?
#' \emph{International Journal of Astrobiology}.
#' \doi{10.1017/S1473550424000235}
#'
#' @seealso
#' \code{\link{seager}},
#' \code{\link{fhlwb}}
#'
#' @examples
#'
#' # Example 1: Original package example
#' drake(
#'   R = 2,
#'   fp = 0.45,
#'   Ne = 0.5,
#'   fl = 0.2,
#'   fi = 0.05,
#'   fc = 0.5,
#'   L = 500
#' )
#'
#' # Example 2: Hypothetical low-emergence scenario
#' drake(
#'   R = 2,
#'   fp = 0.9,
#'   Ne = 0.2,
#'   fl = 0.01,
#'   fi = 0.01,
#'   fc = 0.1,
#'   L = 1000
#' )
#'
#' # Example 3: Hypothetical high-emergence scenario
#' drake(
#'   R = 2,
#'   fp = 0.9,
#'   Ne = 0.5,
#'   fl = 0.9,
#'   fi = 0.5,
#'   fc = 0.5,
#'   L = 10000
#' )
#'
#' # Example 4: Effect of technological lifetime
#' drake(
#'   R = 2,
#'   fp = 0.9,
#'   Ne = 0.2,
#'   fl = 0.5,
#'   fi = 0.1,
#'   fc = 0.5,
#'   L = c(100, 1000, 10000, 100000)
#' )
#'
#' # Example 5: Effect of the probability of abiogenesis
#' drake(
#'   R = 2,
#'   fp = 0.9,
#'   Ne = 0.2,
#'   fl = c(0.001, 0.01, 0.1, 1),
#'   fi = 0.1,
#'   fc = 0.5,
#'   L = 1000
#' )
#'
#' # Example 6: Zero-emergence boundary condition
#' drake(2, 0.9, 0.2, 0, 0.1, 0.5, 1000)
#'
#' @export

drake <- function(R, fp, Ne, fl, fi, fc, L) {

  args <- list(
    R = R,
    fp = fp,
    Ne = Ne,
    fl = fl,
    fi = fi,
    fc = fc,
    L = L
  )

  .validate_inputs(
    args,
    fractions = c("fp", "fl", "fi", "fc")
  )

  .model_product(args)
}
