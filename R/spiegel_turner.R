#' @title Spiegel and Turner Bayesian abiogenesis model
#'
#' @description Conditional likelihood for a constant Poisson abiogenesis rate, with fixed time constraints and bounded uniform, log-uniform or inverse-uniform rate prior. Numerical midpoint integration in prior quantile space.
#'
#' @param t_obs Time from initial habitability to earliest observed life.
#' @param t_required Latest abiogenesis time compatible with observers; must be at least t_obs.
#' @param lambda_min Strictly positive lower rate bound.
#' @param lambda_max Upper rate bound greater than lambda_min.
#' @param prior One of log_uniform, uniform or inverse_uniform.
#' @param n Number of midpoint grid cells.
#'
#' @details
#' The likelihood is \code{(1-exp(-lambda*t_obs))/(1-exp(-lambda*t_required))}. The posterior is represented by normalized likelihoods on equal-prior-mass midpoint cells.
#' All time inputs must use the same units; the rate bounds are in inverse units of time. The prior is bounded and the time constraints are treated as fixed. This calculation does not marginalize uncertainty in those constraints.
#' All numerical arguments are scalar. Grid resolution and prior bounds affect inference.
#'
#' @section Historical Background:
#' Spiegel and Turner (2012) revisited the inference that life must be common
#' because it appeared relatively early on Earth, building on earlier work by
#' Lineweaver and Davis (2002). They formulated a continuous-time Bayesian model
#' with observer selection and demonstrated that a single terrestrial history
#' provides limited leverage over the unknown rate of abiogenesis. Their
#' comparison of different rate priors motivates the three bounded prior choices
#' exposed by this function.
#'
#' @section Assumptions:
#' Abiogenesis is represented by a homogeneous Poisson process with constant rate
#' lambda after the onset of habitability. The first event must occur by t_obs to
#' satisfy the geological observation and by t_required to allow the subsequent
#' evolution of observers. The likelihood is conditional on success by
#' t_required, assuming t_obs is no later than this deadline. Both times are
#' fixed and positive. The rate prior is uniform in lambda, log(lambda), or
#' 1/lambda within finite positive bounds. These are alternative modeling choices
#' rather than interchangeable parameterizations of the same prior.
#'
#' @section Limitations:
#' The posterior can depend strongly on prior bounds and prior shape because
#' there is only one observed inhabited planet. Geological constraints on the
#' onset of habitability and first life are uncertain, as is the time needed for
#' intelligence. A constant hazard may be inadequate for evolving planetary
#' chemistry and environmental conditions. The implementation does not
#' marginalize over timing uncertainties or model multiple environments or
#' independent origins. Its probability column represents life arising by t_obs
#' for each rate, not the posterior probability that any arbitrary exoplanet is
#' inhabited.
#'
#' @section Computational Details:
#' All time and rate arguments must be finite positive scalars, with t_obs no
#' greater than t_required and lambda_min strictly below lambda_max. n must be an
#' integer in [2,100000]. The function uses midpoint quadrature in prior quantile
#' space, so cells have equal prior mass even for nonuniform rate priors. The
#' conditional likelihood uses -expm1(-lambda*time) to avoid cancellation for
#' small rates. Normalized cell masses and their cumulative sum approximate the
#' posterior. Increasing n and varying prior bounds are recommended sensitivity
#' checks. Extremely small rate-time products may still underflow. When both time
#' limits coincide, the likelihood is one and the posterior retains the prior.
#'
#' @return Data frame of rates, likelihoods, posterior masses, CDF and predicted probability of life by t_obs.
#'
#' @examples
#' spiegel_turner(0.2, 1, 0.001, 100, n=1000)
#'
#' @references
#' Spiegel, D. S., and Turner, E. L. (2012). Bayesian analysis of the astrobiological implications of life's early emergence on Earth. PNAS. \doi{10.1073/pnas.1111694108}.
#'
#' Lineweaver, C. H., and Davis, T. M. (2002). Does the rapid appearance of life on Earth suggest that life is common in the universe? Astrobiology. \doi{10.1089/153110702762027871}.
#'
#' @export
spiegel_turner <- function(t_obs,t_required,lambda_min,lambda_max,
                           prior=c("log_uniform","uniform","inverse_uniform"),n=2000L) {
  prior <- match.arg(prior)
  for (nm in c("t_obs","t_required","lambda_min","lambda_max"))
    .et_num(get(nm),nm,positive=TRUE,scalar=TRUE)
  if (t_obs>t_required || lambda_min>=lambda_max)
    stop("Require t_obs <= t_required and lambda_min < lambda_max",call.=FALSE)
  .et_grid_n(n)
  u <- (seq_len(n)-0.5)/n
  lambda <- switch(prior,uniform=lambda_min+(lambda_max-lambda_min)*u,
    log_uniform=exp(log(lambda_min)+u*(log(lambda_max)-log(lambda_min))),
    inverse_uniform=1/((1-u)/lambda_min+u/lambda_max))
  p_obs <- .et_prob(lambda,t_obs)
  likelihood <- p_obs/.et_prob(lambda,t_required)
  mass <- .et_weights(likelihood)
  data.frame(lambda=lambda,likelihood=likelihood,posterior_mass=mass,
             cdf=cumsum(mass),p_life_by_t_obs=p_obs)
}
