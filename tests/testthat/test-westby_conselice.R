# Base-R regression tests for westby_conselice().
library(extraterrestrial)

local({
  westby_conselice <- extraterrestrial::westby_conselice
  near <- function(x, y, tol = 1e-8) {
    stopifnot(isTRUE(all.equal(x, y, tolerance = tol)))
  }
  error <- function(expr) {
    stopifnot(inherits(try(force(expr), silent = TRUE), "try-error"))
  }

  # Westby and Conselice: algebraic benchmark (not paper calibration).
  x <- westby_conselice(1e11,.1,.2,.5,100,1e9)
  near(x$kappa,1); near(x$N,100)
  error(westby_conselice(100,.5,.5,.5,11,10))

  # Additional validation and boundary checks.
  near(westby_conselice(100,1,1,1,c(0,10),10)$N,c(0,100))
  error(westby_conselice(100,NA_real_,1,1,1,10))
  error(westby_conselice(100,1,1,1,1,0))

})
