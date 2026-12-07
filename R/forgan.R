#' @title Forgan-inspired planetary Monte Carlo testbed (experimental)
#'
#' @description Reduced catalog-based Monte Carlo framework; sequential life, intelligence and communication probabilities plus an independent terminal-destruction scenario. Does not reproduce Forgan's synthetic Galactic population, biological reset rules or panspermia scenarios.
#'
#' @param p_life Vector of planet-specific abiogenesis probabilities.
#' @param p_intelligence Conditional probability of intelligence, scalar or common length.
#' @param p_communication Conditional probability of communication, scalar or common length.
#' @param p_destroy Conditional probability of destruction after communication, scalar or common length.
#' @param nsim Positive integer number of independent realizations.
#'
#' @details
#' The expected surviving count is \code{sum(p_life*p_intelligence*p_communication*(1-p_destroy))}. Each simulated realization samples successive Bernoulli outcomes for each planet.
#' The probabilities are dimensionless and conditional on passing the preceding stage. Planet outcomes are independent under this reduced model. This is not a reproduction of the original synthetic Galaxy, biological reset processes or panspermia scenarios.
#' Use set.seed before calling the function for repeatable simulations. Probability inputs may be scalars or vectors of a common length.
#'
#' @section Historical Background:
#' Forgan (2009) proposed a Monte Carlo numerical testbed for evaluating
#' alternative hypotheses about extraterrestrial life and intelligence, motivated
#' by the limitations of single-valued Drake-equation estimates. The original
#' framework generated Galactic stellar and planetary populations and explored
#' alternative biological and civilization scenarios across realizations. Its
#' emphasis was on distributions of outcomes under competing assumptions rather
#' than one universal estimate. The current function is a deliberately simplified
#' catalog-based Bernoulli simulation inspired by that strategy.
#'
#' @section Assumptions:
#' A supplied population of planets is held fixed across realizations. Each
#' planet passes sequentially through life, intelligence, communication and
#' survival stages. The probabilities of downstream stages are conditional on
#' reaching the preceding stage. Independent uniform random draws implement the
#' Bernoulli transitions; outcomes across planets and realizations are assumed
#' independent. Destruction is modeled as a terminal binary event after
#' communication rather than a time-dependent hazard. Supplied probabilities are
#' fixed within each run.
#'
#' @section Limitations:
#' The original synthetic Galaxy, astrophysical population generation, biological
#' resets and panspermia scenarios are not implemented. The simulation does not
#' encode stellar or planetary age, spatial clustering, communication lifetimes
#' or interactions between civilizations. Consequently, surviving counts are not
#' estimates of currently observable civilizations unless additional timing and
#' detection assumptions are justified externally. Monte Carlo variability
#' represents stochastic outcomes under specified inputs, not uncertainty in
#' those inputs or model validity. The function remains experimental.
#'
#' @section Computational Details:
#' Finite probabilities in [0,1] are accepted as scalars or common-length
#' vectors. nsim must be a positive integer scalar no greater than 100000. Four
#' vectors of uniform random variates per realization generate nested logical
#' outcomes; counts are stored in an nsim-by-four table. Analytic expectations
#' are calculated as sums of the relevant conditional probability products. The
#' caller may use set.seed to reproduce results; the function changes the RNG
#' state and does not set its own seed. Time complexity is proportional to the
#' number of planets times nsim; no full planet-by-realization history is
#' retained.
#'
#' @return List with simulation counts and exact expected counts under the supplied simplified assumptions.
#'
#' @examples
#' \dontrun{
#' forgan(rep(.1,100),.2,.5,.1,nsim=10)
#' }
#'
#' @references
#' Forgan, D. (2009). A numerical testbed for hypotheses of extraterrestrial life and intelligence. International Journal of Astrobiology. \doi{10.1017/S1473550408004321}.
#'
#' @keywords internal
forgan <- function(p_life,p_intelligence,p_communication,p_destroy,nsim=100L) {
  d <- .et_args(list(p_life=p_life,p_intelligence=p_intelligence,
                     p_communication=p_communication,p_destroy=p_destroy),
                c("p_life","p_intelligence","p_communication","p_destroy"))
  .et_num(nsim,"nsim",positive=TRUE,scalar=TRUE,integer=TRUE,upper=100000)
  m <- nrow(d)
  sim <- t(vapply(seq_len(nsim),function(i) {
    life <- stats::runif(m)<d$p_life
    intelligence <- life & stats::runif(m)<d$p_intelligence
    communication <- intelligence & stats::runif(m)<d$p_communication
    surviving <- communication & stats::runif(m)>=d$p_destroy
    c(life=sum(life),intelligence=sum(intelligence),communication=sum(communication),
      surviving=sum(surviving))
  },numeric(4)))
  colnames(sim) <- c("life","intelligence","communication","surviving")
  list(simulations=as.data.frame(sim),expected=c(life=sum(d$p_life),
    intelligence=with(d,sum(p_life*p_intelligence)),
    communication=with(d,sum(p_life*p_intelligence*p_communication)),
    surviving=with(d,sum(p_life*p_intelligence*p_communication*(1-p_destroy)))))
}
