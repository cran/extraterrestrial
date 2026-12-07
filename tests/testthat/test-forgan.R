# Base-R regression tests for forgan().
library(extraterrestrial)

local({
  forgan <- extraterrestrial:::forgan
  set.seed(42)
  near <- function(x, y, tol = 1e-8) {
    stopifnot(isTRUE(all.equal(x, y, tolerance = tol)))
  }
  error <- function(expr) {
    stopifnot(inherits(try(force(expr), silent = TRUE), "try-error"))
  }

  # Experimental Forgan: degenerate probabilities yield deterministic tests.
  x <- forgan(rep(1,10),1,1,0,nsim=3)
  stopifnot(all(x$simulations==10)); near(unname(x$expected),rep(10,4))
  x <- forgan(rep(1,10),1,1,1,nsim=3)
  stopifnot(all(x$simulations$surviving==0))
  error(forgan(1,1,1,1,nsim=0))

  # Additional validation and boundary checks.
  stopifnot(nrow(x$simulations)==3L)
  near(unname(forgan(0,1,1,0,nsim=2)$expected),rep(0,4))
  error(forgan(NA_real_,1,1,0))
  error(forgan(1,1,1,-.1))

})
