# Base-R regression tests for dole().
library(extraterrestrial)

local({
  dole <- extraterrestrial:::dole
  near <- function(x, y, tol = 1e-8) {
    stopifnot(isTRUE(all.equal(x, y, tolerance = tol)))
  }
  error <- function(expr) {
    stopifnot(inherits(try(force(expr), silent = TRUE), "try-error"))
  }

  # Experimental Dole: user supplied class probabilities.
  x <- dole(c(100,200),matrix(c(.1,.2,.5,.6),nrow=2))
  near(x$total,29); near(x$by_class$probability,c(.05,.12));
  near(x$by_class$expected,c(5,24)); error(dole(100,matrix(1.1)))

  # Additional validation and boundary checks.
  stopifnot(identical(names(x),c("by_class","total")))
  near(dole(0,matrix(.5))$total,0)
  error(dole(c(1,2),matrix(.5)))
  error(dole(NA_real_,matrix(.5)))

})
