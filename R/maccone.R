#' @title Statistical Drake equation
#'
#' @description Independent nonnegative uniform factors. Computes exact product moments and a moment-matched lognormal approximation (not an exact distribution for a finite product of uniforms).
#'
#' @param lower Seven lower bounds in Drake order R, fp, Ne, fl, fi, fc, L.
#' @param upper Seven corresponding upper bounds.
#' @param probs Probabilities for approximate quantiles.
#'
#' @details
#' For independent uniform factors with means m_i and variances v_i, the product mean is \code{prod(m_i)} and the product variance is \code{prod(v_i + m_i^2) - prod(m_i)^2}.
#' The first, third and seventh Drake factors represent the star formation rate, mean habitable planet count and communicative lifetime; other factors are fractions in [0,1]. R and L must have reciprocal time units. Independence is assumed.
#' The product moments are exact under the specified input distributions; quantiles use a moment-matched lognormal approximation, not the exact product distribution.
#'
#' @section Historical Background:
#' Maccone (2010) developed the Statistical Drake Equation to represent uncertain
#' Drake factors as random variables rather than fixed constants. The approach
#' exploits the behavior of products of random variables and the central limit
#' theorem applied to logarithms, motivating a lognormal approximation as factors
#' accumulate. The present implementation adopts independent uniform factor
#' distributions and computes exact first and second product moments; it then
#' fits a lognormal distribution by matching those moments. This is a particular
#' computational approximation, not an exact reconstruction of every
#' distributional result in the original paper.
#'
#' @section Assumptions:
#' The seven factors follow independent uniform distributions on user-specified
#' nonnegative intervals. Degenerate intervals represent fixed factors. The four
#' fractions have upper bounds of one, while the stellar formation rate, mean
#' planet count and lifetime need not be bounded by one. Independence permits
#' factorization of both first and second moments. The lognormal approximation is
#' defined by matching the mean and variance of the product, rather than by
#' assuming that the product of seven uniforms is exactly lognormal.
#'
#' @section Limitations:
#' Uniform priors are modeling choices, not empirically established uncertainty
#' distributions. Physical and biological factors may be correlated, and their
#' dependence would invalidate the factorized moment formulas. A lognormal
#' approximation has an unbounded upper tail, although the product of bounded
#' inputs is itself bounded; quantiles can therefore exceed the maximum
#' physically admissible product. Accuracy in tails or strongly asymmetric cases
#' must be checked by independent numerical integration or Monte Carlo
#' simulation. Reported quantiles express the assumed parameter uncertainty, not
#' observational confidence intervals.
#'
#' @section Computational Details:
#' Both bound vectors must have exactly seven finite nonnegative entries in Drake
#' order, with lower no greater than upper and fraction upper bounds no greater
#' than one. Quantile probabilities must lie in [0,1]. The uniform means and
#' squared coefficients of variation are used in log-space to compute the product
#' mean and variance, reducing cancellation. If any factor is identically zero
#' the product is returned as zero and lognormal parameters are undefined; if
#' variance is zero the quantiles equal the constant product. Otherwise
#' stats::qlnorm returns approximate quantiles, with endpoint values potentially
#' infinite. Extremely large or small products may overflow or underflow.
#'
#' @return List with exact mean, variance and SD; approximate lognormal parameters and quantiles (degenerate case handled).
#'
#' @examples
#' maccone(c(1,.2,.1,.1,.1,.1,100), c(2,.8,1,.9,.9,.9,1000))
#'
#' @references
#' Maccone, C. (2010). The Statistical Drake Equation. Acta Astronautica. \doi{10.1016/j.actaastro.2010.05.003}.
#'
#' @export
maccone <- function(lower,upper,probs=c(.025,.5,.975)) {
  .et_num(lower,"lower"); .et_num(upper,"upper"); .et_num(probs,"probs",upper=1)
  if (length(lower)!=7L || length(upper)!=7L || any(lower>upper) ||
      any(upper[c(2,4,5,6)]>1)) stop("Invalid seven Drake bounds",call.=FALSE)
  mu <- lower/2+upper/2
  if (any(mu==0)) return(list(mean=0,variance=0,sd=0,meanlog=NA_real_,
    sdlog=NA_real_,quantiles=stats::setNames(rep(0,length(probs)),probs)))
  log_mean <- sum(log(mu))
  cv2 <- ((upper-lower)/mu)^2/12
  v_log <- sum(log1p(cv2))
  mean <- exp(log_mean)
  variance <- if (v_log==0) 0 else exp(2*log_mean+log(expm1(v_log)))
  meanlog <- log_mean-v_log/2
  qs <- if (v_log==0) rep(mean,length(probs)) else
    stats::qlnorm(probs,meanlog,sqrt(v_log))
  list(mean=mean,variance=variance,sd=sqrt(variance),meanlog=meanlog,
       sdlog=sqrt(v_log),quantiles=stats::setNames(qs,probs))
}
