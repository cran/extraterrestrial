#' @title The Foucher et al. Model of Extraterrestrial Life (2017)
#'
#' @description
#' Estimates the prevalence, abundance and characteristic spatial separation
#' of astronomical bodies associated with a specified category of life or
#' preserved evidence of life, following Foucher et al. (2017).
#'
#' @param pS Fraction of stellar systems with stars suitable for the specified
#'   life category. Dimensionless, between 0 and 1.
#' @param pB Fraction of those systems containing at least one eligible rocky
#'   body in an appropriate habitable environment. Between 0 and 1.
#' @param pC Fraction of eligible bodies with conditions compatible with the
#'   emergence of life. Between 0 and 1.
#' @param pL Conditional probability of abiogenesis on compatible bodies.
#'   Between 0 and 1.
#' @param pR Conditional probability of reaching the evolutionary stage of
#'   interest. Between 0 and 1.
#' @param pP Probability of persistence of the specified stage at the relevant
#'   epoch, or preservation of its traces for a past-life scenario.
#'   Between 0 and 1.
#' @param S Stellar population expressed in billions (10^9 stars).
#'   Must be non-negative.
#' @param V Modelled galactic volume in trillions of cubic light-years
#'   (10^12 cubic light-years). Must be strictly positive.
#'
#' @details
#' The model implements Equations 1, 2 and 4 of Foucher et al. (2017),
#' allowing the original stellar population and volume to be varied:
#'
#' \deqn{P_{Life} = p_S p_B p_C p_L p_R p_P}
#' \deqn{N_{Life} = P_{Life} S 10^9}
#' \deqn{D_{Life} = (V 10^{12}/N_{Life})^{1/3}}
#'
#' The returned proportion PL is expressed as a percentage, namely
#' \eqn{100 P_{Life}}, whereas the population calculation uses the
#' dimensionless fraction. The spacing is the cube root of the volume
#' per expected occupied system, or equivalently the inverse cube root
#' of its estimated number density.
#'
#' The same mathematical structure may be evaluated for different life
#' categories, but their input parameters need not be identical.
#' For a past-life scenario, the persistence term refers to remaining
#' evidence rather than necessarily living organisms.
#'
#' @section Historical Background:
#' Foucher, Hickman-Lewis, Westall and Brack (2017) introduced the model
#' as an outreach-oriented quantitative illustration of the relationship
#' between the occurrence of extraterrestrial life and its detectability.
#' Their worked scenarios distinguish microbial life, complex organisms,
#' civilizations and traces of former life. The framework extends the
#' question of prevalence beyond communicating technological populations
#' by including evolutionary and preservation criteria. This implementation
#' preserves their published algebra while exposing the galactic population
#' and volume as configurable parameters.
#'
#' @section Assumptions:
#' The following assumptions characterize the interpretation of this
#' implementation:
#' \enumerate{
#'   \item The fractions describe a consistent target population and
#'   successive conditional eligibility criteria. The product alone does
#'   not establish statistical independence of evolutionary events.
#'   \item Parameters are specific to the selected life category and epoch.
#'   Terrestrial evolutionary history is used as an analogy in the original
#'   model, not as a representative extraterrestrial sample.
#'   \item Conversion from stellar systems to bodies uses the original
#'   one-effective-body approximation and the stellar population as its proxy.
#'   \item The density-based spacing represents a homogeneous three-dimensional
#'   approximation at the scale of interest.
#'   \item Persistence or trace preservation is summarized by a single
#'   probability, without modelling its detailed temporal dynamics.
#' }
#'
#' @section Limitations:
#' \enumerate{
#'   \item \strong{Parameter identifiability.} A product of fractions cannot
#'   independently constrain its constituent factors. Different parameter
#'   combinations can produce identical estimates.
#'   \item \strong{Terrestrial analogy.} The evolutionary and chemical
#'   requirements inferred from Earth may not describe alternative pathways
#'   to life. The model does not resolve prebiotic reaction networks or
#'   quantify independent evidence of abiogenesis elsewhere.
#'   \item \strong{Population multiplicity.} Binary stars, multiple eligible
#'   planets and moons are not counted explicitly. The result is not a
#'   detailed inventory of individual inhabited planets.
#'   \item \strong{Spatial heterogeneity.} Galactic structure, boundaries,
#'   clustering and the observer's location are not represented in the
#'   spacing equation. The result is not a nearest-neighbour expectation
#'   or a prediction of the distance from Earth to an inhabited planet.
#'   When the inferred spacing is comparable to or larger than the
#'   dimensions of the modelled region, its geometric interpretation
#'   becomes especially limited.
#'   \item \strong{Detectability.} Occurrence or preservation does not imply
#'   observational confirmation. Signal strength, instrumental sensitivity,
#'   accessibility and false-positive rates require additional modelling.
#'   \item \strong{Uncertainty.} Fixed inputs give conditional point estimates,
#'   not confidence intervals, posterior distributions or the probability
#'   of at least one inhabited system in a galaxy.
#' }
#' These are limitations of the simplified model, rather than evidence
#' for or against the existence of extraterrestrial life.
#'
#' @section Computational Details:
#' The implementation uses base R and the package's shared internal
#' validation and multiplication routines. All arguments must be finite,
#' non-empty real numeric vectors without dimensions or additional classes.
#' Negative values are rejected. The six probability parameters must lie
#' in the closed interval [0, 1], and V must be strictly positive.
#'
#' Arguments must have a common length or length one; length-one values
#' are recycled across scenarios. Outputs are returned at the common
#' scenario length. Non-integer S values are allowed because S is scaled
#' in billions. Calculations use double-precision arithmetic. Non-finite
#' products trigger an error; extremely small positive products may
#' underflow to zero.
#'
#' The distance is evaluated as
#' \deqn{\exp\{[\log(V)+\log(10^{12})-\log(N_{Life})]/3\}}
#' to reduce intermediate overflow in the volume-to-population ratio.
#' If the calculated population is zero, the returned spacing is Inf:
#' this sentinel indicates that no finite spacing can be assigned, not
#' a physical infinite distance. An underflowed population is handled
#' in the same manner. If S is zero, the expected population is zero
#' but the returned conditional fraction still follows the input model.
#'
#' Original argument names, their order and the three output labels
#' are retained for compatibility. No external packages are required.
#'
#' @return
#' A named list of three numeric vectors, in the following order:
#' \enumerate{
#'   \item \code{Proportion of life-hosting star systems (PL, \%)}:
#'   model-estimated percentage, from 0 to 100.
#'   \item \code{Number of Planets with Life (NL)}:
#'   expected number under the original population approximation.
#'   The result can be fractional.
#'   \item \code{Distance between 2 life-hosting star systems (DL, light years)}:
#'   characteristic density-based spacing in light-years; Inf if NL is zero.
#' }
#' The legacy names are retained for both present-life and past-trace
#' scenarios. They do not imply confirmed observations or an exact census.
#'
#' @author
#' Chester C. Deocaris
#' (Scholarly synthesis, computational methodology,
#' R implementation, and scientific documentation).
#'
#' @references
#' Foucher, F., Hickman-Lewis, K., Westall, F., and Brack, A. (2017).
#' A statistical approach to illustrate the challenge of astrobiology
#' for public outreach. \emph{Life}, 7(4), 40.
#' \doi{10.3390/life7040040}
#'
#' @seealso
#' \code{\link{drake}}, \code{\link{seager}}
#'
#' @examples
#' # Published Table 1: prokaryote-like life (original package example)
#' fhlwb(pS = 1, pB = 1, pC = 0.22, pL = 0.17,
#'       pR = 1, pP = 0.9, S = 200, V = 47)
#'
#' # Published Table 1: macroscopic multicellular life
#' fhlwb(0.10, 0.22, 0.75, 0.94, 0.28, 0.16, 200, 47)
#'
#' # Published Table 1: present civilization
#' fhlwb(0.10, 0.22, 0.75, 0.94, 0.19, 0.00002, 200, 47)
#'
#' # Published Table 1: past macroscopic multicellular life
#' fhlwb(0.10, 0.22, 0.75, 0.94, 0.28, 0.56, 200, 47)
#'
#' # Published Table 1: past civilization
#' fhlwb(0.10, 0.22, 0.75, 0.94, 0.19, 0.50, 200, 47)
#'
#' # Vectorized persistence scenarios (illustrative)
#' fhlwb(0.10, 0.22, 0.75, 0.94, 0.19,
#'       c(0.00002, 0.01, 0.50), 200, 47)
#'
#' # Zero-population boundary (illustrative)
#' fhlwb(1, 1, 0.22, 0, 1, 0.9, 200, 47)
#'
#' @export
fhlwb <- function(pS, pB, pC, pL, pR, pP, S, V) {
  args <- list(pS = pS, pB = pB, pC = pC, pL = pL,
               pR = pR, pP = pP, S = S, V = V)
  .validate_inputs(args, fractions = names(args)[1:6], positive = "V")
  p <- .model_product(args[1:6])
  PL <- p * 100
  NL <- .model_product(list(p, S, 1e9))
  DL <- exp((log(V) + log(1e12) - log(NL)) / 3)
  n <- max(lengths(args))
  list("Proportion of life-hosting star systems (PL, %)" = rep_len(PL, n),
       "Number of Planets with Life (NL)" = rep_len(NL, n),
       "Distance between 2 life-hosting star systems (DL, light years)" =
         rep_len(DL, n))
}
