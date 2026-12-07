#' @title Grimaldi independent signal coverage model
#'
#' @description Calculates probability of at least one signal crossing Earth and expected count for independent emitters. Coverage probabilities are inputs; no telescope sensitivity or Galactic geometry is inferred.
#'
#' @param p Vector of individual signal-crossing probabilities.
#' @param N Optional integer number of identical independent emitters; requires scalar p.
#'
#' @details
#' For independent emitters, \code{p_none = prod(1-p)} and \code{p_any = 1-p_none}. The expected crossing count is \code{sum(p)} and variance is \code{sum(p*(1-p))}.
#' With N identical emitters the sums and product use N copies of p. Probabilities refer to signal coverage at Earth under the supplied assumptions, not instrumental detection. No signal propagation geometry is calculated.
#'
#' @section Historical Background:
#' Grimaldi (2017) developed a signal-coverage framework to distinguish the
#' existence of extraterrestrial emitters from the probability that their
#' electromagnetic signals intersect Earth. The original study related the
#' spatial regions occupied by propagating signals to detection probabilities and
#' expected numbers of intersecting signals. The function evaluates the
#' independent-emitter probability aggregation component of that framework,
#' conditional on externally calculated individual coverage probabilities; it
#' does not evaluate the spatial propagation model itself.
#'
#' @section Assumptions:
#' Each hypothetical emitter has a specified probability p of producing a signal
#' that crosses Earth under the chosen spatial and observational conditions. The
#' crossing indicators are independent Bernoulli variables. The probability of
#' zero crossings is the product of their failure probabilities, and the expected
#' count is the sum of their success probabilities. When all emitters have equal
#' p, the count is binomial; heterogeneous independent probabilities define a
#' Poisson-binomial count. Emitter probabilities are treated as fixed rather than
#' estimated by the function.
#'
#' @section Limitations:
#' Signal interception does not guarantee instrumental detection, recognition, or
#' communication. Coverage probabilities depend on Galactic geometry, finite
#' signal duration, propagation, directionality and the definition of the
#' observable region. These are not computed here. Telescope sensitivity,
#' frequency coverage, observing schedules and correlated emission behavior are
#' also omitted. If emitters have dependent crossing indicators, the product
#' expression and variance are not generally valid. The function neither infers
#' the number of civilizations from observations nor reproduces the full
#' geometric model of the publication.
#'
#' @section Computational Details:
#' The validator requires a finite nonempty vector of probabilities in [0,1].
#' Optional N must be a nonnegative integer scalar and can only be combined with
#' scalar p. Logarithms of failure probabilities are summed using log1p(-p); exp
#' and -expm1 recover the probabilities of zero and at least one crossing without
#' severe cancellation. Expected counts and variances are analytic sums, or N
#' times their single-emitter counterparts. The identical-emitter case is
#' computed without creating N copies. N=0 returns zero expected count and unit
#' probability of no crossing; p=1 yields certain crossing for a nonempty emitter
#' population.
#'
#' @return List giving expected count, probability of any crossing, probability of none, and variance.
#'
#' @examples
#' grimaldi(0.01, N=100)
#'
#' @references
#' Grimaldi, C. (2017). Signal coverage approach to the detection probability of hypothetical extraterrestrial emitters in the Milky Way. Scientific Reports, 7, 46273. \doi{10.1038/srep46273}.
#'
#' @export
grimaldi <- function(p,N=NULL) {
  .et_num(p,"p",upper=1)
  if (is.null(N)) {
    log_p0 <- sum(log1p(-p)); mean <- sum(p); variance <- sum(p*(1-p))
  } else {
    .et_num(N,"N",scalar=TRUE,integer=TRUE)
    if(length(p)!=1L) stop("N requires scalar p",call.=FALSE)
    log_p0 <- if(N==0) 0 else N*log1p(-p)
    mean <- N*p; variance <- N*p*(1-p)
  }
  list(mean=mean,p_any=-expm1(log_p0),p_none=exp(log_p0),variance=variance)
}
