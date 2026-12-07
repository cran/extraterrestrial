# Base-R regression tests for spiegel_turner().
library(extraterrestrial)

local({
  spiegel_turner <- extraterrestrial::spiegel_turner
  near <- function(x, y, tol = 1e-8) {
    stopifnot(isTRUE(all.equal(x, y, tolerance = tol)))
  }
  error <- function(expr) {
    stopifnot(inherits(try(force(expr), silent = TRUE), "try-error"))
  }

  # Spiegel and Turner: equal observation and selection windows imply likelihood 1.
  for (prior in c('uniform','log_uniform','inverse_uniform')) {
    x <- spiegel_turner(1,1,.001,100,prior=prior,n=100)
    near(x$likelihood,rep(1,100)); near(sum(x$posterior_mass),1)
    stopifnot(all(diff(x$lambda)>0))
  }
  x <- spiegel_turner(.2,1,.001,100,n=100)
  stopifnot(all(x$likelihood>=.2 & x$likelihood<=1))
  error(spiegel_turner(2,1,.01,100))

  # Additional validation and boundary checks.
  near(sum(x$posterior_mass),1)
  near(tail(x$cdf,1),1)
  error(spiegel_turner(.2,1,0,100))
  error(spiegel_turner(.2,1,100,1))
  error(spiegel_turner(NA_real_,1,.01,100))

})
