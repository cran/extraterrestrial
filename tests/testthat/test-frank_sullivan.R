# Base-R regression tests for frank_sullivan().
library(extraterrestrial)

local({
  frank_sullivan <- extraterrestrial::frank_sullivan
  near <- function(x, y, tol = 1e-8) {
    stopifnot(isTRUE(all.equal(x, y, tolerance = tol)))
  }
  error <- function(expr) {
    stopifnot(inherits(try(force(expr), silent = TRUE), "try-error"))
  }

  # Frank and Sullivan: historical expectation; scalar expansion and invalid fraction.
  x <- frank_sullivan(100,.5,2,c(0,.1,1))
  near(x$A,c(0,10,100)); near(x$fbt_one,rep(.01,3))
  stopifnot(is.na(frank_sullivan(0,.5,2,.1)$fbt_one))
  error(frank_sullivan(100,1.1,2,.1)); error(frank_sullivan(c(1,2),.5,1,rep(.1,3)))

  # Additional validation and boundary checks.
  stopifnot(identical(names(x), c("N_star","fp","ne","fbt","N_ast","A","fbt_one")))
  error(frank_sullivan(NA_real_, .5, 1, .1))
  error(frank_sullivan(-1,.5,1,.1))
  near(frank_sullivan(100,.5,2,.1)$A, x$A[2])

})
