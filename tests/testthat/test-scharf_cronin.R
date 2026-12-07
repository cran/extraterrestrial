# Base-R regression tests for scharf_cronin().
library(extraterrestrial)

local({
  scharf_cronin <- extraterrestrial::scharf_cronin
  near <- function(x, y, tol = 1e-8) {
    stopifnot(isTRUE(all.equal(x, y, tolerance = tol)))
  }
  error <- function(expr) {
    stopifnot(inherits(try(force(expr), silent = TRUE), "try-error"))
  }

  # Scharf and Cronin: 100/10 * 0.5 * 0.2 * 10 = 10.
  x <- scharf_cronin(100,10,.5,.2,c(0,10))
  near(x$lambda,c(1,1)); near(x$N_abiogenesis,c(0,10))
  error(scharf_cronin(100,0,.5,.2,10))

  # Additional validation and boundary checks.
  near(scharf_cronin(100,10,.5,.2,10)$N_abiogenesis,x$N_abiogenesis[2])
  error(scharf_cronin(100,10,1.1,.2,10))
  error(scharf_cronin(100,10,.5,NA_real_,10))
  error(scharf_cronin(100,10,.5,.2,-1))

})
