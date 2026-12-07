#' @title Scharf and Cronin abiogenesis equation
#'
#' @description Evaluates the constant-factor heuristic equation (1) for expected abiogenesis events.
#'
#' @param Nb Number of potential building blocks.
#' @param no Mean building blocks per biochemically significant system, strictly positive.
#' @param fc Fraction of building blocks available.
#' @param Pa Assembly rate per suitable set per unit time.
#' @param t Elapsed time in units reciprocal to Pa.
#'
#' @details
#' The constant-factor equation is \code{N_abiogenesis = (Nb / no) * fc * Pa * t}. The event rate is \code{lambda = (Nb / no) * fc * Pa}.
#' The model assumes that the factors remain constant over the specified time interval. Pa has inverse-time units; t must use the corresponding time unit. The result is an expected number, not a probability.
#' Inputs may be scalars or vectors of a common length.
#'
#' @section Historical Background:
#' Scharf and Cronin (2016) proposed a planetary-scale origin-of-life equation
#' that links abiogenesis to the abundance, accessibility and assembly of
#' chemical building blocks. The formulation adapts the factor-based reasoning of
#' the Drake equation to prebiotic chemical processes rather than civilization
#' abundance. It explicitly connects microscopic chemical organization with a
#' planetary event rate and discusses the possible influence of parallel chemical
#' environments and material exchange among planets. The function evaluates the
#' constant-factor baseline expression.
#'
#' @section Assumptions:
#' Nb and no refer to counts on a consistent definition of chemical building
#' blocks; no is a strictly positive representative count required for an
#' organism or other specified biochemically significant system. fc represents
#' the available fraction of the building blocks. Pa is an effective assembly
#' probability per unit time, treated computationally as a nonnegative rate. The
#' factors are held constant over t, so the integrated expected count is the
#' global effective rate multiplied by elapsed time. The equation is a
#' phenomenological scaling relation, not a detailed kinetic mechanism.
#'
#' @section Limitations:
#' Defining the relevant chemical units and the minimum viable organization
#' remains an unresolved origin-of-life problem. Availability depends on chemical
#' speciation, concentration, compartmentalization and environmental history; a
#' single fc cannot resolve these mechanisms. Pa is not known empirically for
#' planetary abiogenesis and may depend on the other factors. The baseline
#' expression excludes time dependence, reactant depletion, explicit parallel
#' chemistry and interplanetary exchange. The output can exceed one because it is
#' an expectation, not a probability; converting it to a probability requires an
#' additional event-count model.
#'
#' @section Computational Details:
#' The shared validator enforces finite nonnegative inputs, a strictly positive
#' no and fc in [0,1]. Scalar arguments are recycled only to a common vector
#' length. The rate lambda=(Nb/no)*fc*Pa is calculated first and multiplied by t;
#' Pa and t must use reciprocal time units. A zero building-block count,
#' availability, assembly rate or duration yields a zero expected count under
#' ordinary finite arithmetic. No numerical integration, kinetic fitting or
#' automatic unit conversion is performed. Very large intermediate ratios or
#' products can overflow; numerical scale should be checked before using extreme
#' parameter ranges.
#'
#' @return Data frame including planetary event rate lambda and expected events N_abiogenesis.
#'
#' @examples
#' scharf_cronin(1e30, 1e10, 0.01, 1e-20, 100)
#'
#' @references
#' Scharf, C., and Cronin, L. (2016). Quantifying the origins of life on a planetary scale. PNAS. \doi{10.1073/pnas.1523233113}.
#'
#' @export
scharf_cronin <- function(Nb, no, fc, Pa, t) {
  d <- .et_args(list(Nb=Nb, no=no, fc=fc, Pa=Pa, t=t), "fc", "no")
  d$lambda <- with(d, (Nb / no) * fc * Pa)
  d$N_abiogenesis <- d$lambda * d$t
  d
}
