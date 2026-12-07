# Base-R regression tests for carter().
library(extraterrestrial)

local({
  carter <- extraterrestrial::carter
  near <- function(x, y, tol = 1e-8) {
    stopifnot(isTRUE(all.equal(x, y, tolerance = tol)))
  }
  error <- function(expr) {
    stopifnot(inherits(try(force(expr), silent = TRUE), "try-error"))
  }

  # Carter: final-step CDF = (t/T)^n; expected time nT/(n+1).
  x <- carter(4,4,5,c(0,2.5,5))
  near(x$cdf,c(0,1/16,1)); near(x$expected_time,rep(4,3))
  error(carter(4,5,5,1)); error(carter(2.5,1,5,1))

  # Additional validation and boundary checks.
  near(carter(4,4,5,2.5)$cdf,x$cdf[2])
  error(carter(4,1,5,-1))
  error(carter(4,1,5,6))
  error(carter(NA_real_,1,5,1))

})
