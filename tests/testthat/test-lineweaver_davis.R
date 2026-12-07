# Base-R regression tests for lineweaver_davis().
library(extraterrestrial)

local({
  lineweaver_davis <- extraterrestrial::lineweaver_davis
  near <- function(x, y, tol = 1e-8) {
    stopifnot(isTRUE(all.equal(x, y, tolerance = tol)))
  }
  error <- function(expr) {
    stopifnot(inherits(try(force(expr), silent = TRUE), "try-error"))
  }

  # Lineweaver and Davis: one possible interval is uninformative.
  x <- lineweaver_davis(1,100)
  near(x$likelihood,rep(1,100)); near(x$posterior_mass,rep(.01,100))
  x <- lineweaver_davis(5,1000)
  near(sum(x$posterior_mass),1); stopifnot(all(diff(x$likelihood)>0))
  error(lineweaver_davis(0)); error(lineweaver_davis(2,1))

  # Additional validation and boundary checks.
  near(tail(x$cdf,1),1)
  error(lineweaver_davis(NA_real_))
  error(lineweaver_davis(2,2.5))

})
