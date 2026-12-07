#' @title Dole-style human habitability estimator (experimental)
#'
#' @description Reduced probability-product implementation using user-supplied conditional habitability factors per stellar class. Does not reproduce Dole's original factor table or historical estimates.
#'
#' @param N_star Vector of stellar population sizes, one per matrix row.
#' @param factors Numeric matrix: rows are stellar classes, columns are successive conditional habitability probabilities.
#'
#' @details
#' For each stellar class j, \code{probability[j] = prod(factors[j,])} and \code{expected[j] = N_star[j]*probability[j]}; the total is the sum of class expectations.
#' The factors are dimensionless conditional probabilities supplied by the user. This is an experimental reduced framework inspired by Dole, not a reconstruction of his original numerical tables.
#'
#' @section Historical Background:
#' Dole's Habitable Planets for Man (1964), prepared within a RAND research
#' program, represents an early quantitative attempt to assess worlds suitable
#' for human habitation. Written before the observational establishment of
#' extrasolar planetary populations, it considered stellar and planetary
#' properties such as orbital conditions, atmospheric composition and surface
#' gravity. The historical objective was human habitability rather than the
#' occurrence of microbial life or communicating civilizations. This function
#' adopts a general conditional-probability framework inspired by that objective;
#' it does not reconstruct Dole's original factor definitions or numerical
#' tables.
#'
#' @section Assumptions:
#' The stellar classes are assumed mutually exclusive, with population sizes
#' expressed on a common basis. Each row of factors represents successive
#' conditional probabilities of satisfying the specified habitability criteria.
#' Multiplication is justified by the probability chain rule when factors are
#' conditioned on all preceding criteria; if marginal probabilities are supplied
#' instead, their multiplication requires independence. The implementation
#' represents a single eligible outcome per star and treats the supplied class
#' probabilities as fixed.
#'
#' @section Limitations:
#' Human habitability is substantially narrower than biological habitability.
#' Earth-derived physiological criteria may exclude environments capable of
#' supporting other forms of life. Historical stellar and planetary occurrence
#' estimates predate modern exoplanet surveys and should not be treated as
#' contemporary empirical constraints. The present framework does not represent
#' multiple suitable planets per stellar system, correlations unless encoded in
#' the conditional factors, or uncertainty in the supplied estimates. It is an
#' experimental adaptation, not a verified reproduction of Dole's historical
#' calculation.
#'
#' @section Computational Details:
#' The internal validator requires nonempty finite nonnegative stellar counts and
#' a numeric matrix with one row per count and at least one column; entries must
#' lie in [0,1]. Row-wise products are multiplied by corresponding stellar
#' counts, and the class expectations are summed. Zero factors yield zero
#' expected counts for that class. Computation is deterministic, requires no
#' sampling, and scales with the number of matrix entries. Very small products
#' may underflow in double precision. No factor names, uncertainties, or
#' empirical parameter values are inferred automatically.
#'
#' @return List of expected habitable populations by class and summed expected population.
#'
#' @examples
#' \dontrun{
#' dole(c(100,200),matrix(c(.1,.2,.5,.6),nrow=2))
#' }
#'
#' @references
#' Dole, S. H. (1964).
#' \emph{Habitable Planets for Man}.
#' Blaisdell Publishing Company.'
#'
#' @keywords internal
dole <- function(N_star,factors) {
  .et_num(N_star,"N_star")
  if(!is.matrix(factors) || nrow(factors)!=length(N_star) || ncol(factors)<1L)
    stop("factors must be a matrix with one row per stellar class",call.=FALSE)
  .et_num(as.vector(factors),"factors",upper=1)
  probability <- apply(factors,1,prod)
  expected <- N_star*probability
  list(by_class=data.frame(N_star=N_star,probability=probability,expected=expected),
       total=sum(expected))
}
