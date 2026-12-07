# Base-R regression tests for maccone().
library(extraterrestrial)

local({
  maccone <- extraterrestrial::maccone
  near <- function(x, y, tol = 1e-8) {
    stopifnot(isTRUE(all.equal(x, y, tolerance = tol)))
  }
  error <- function(expr) {
    stopifnot(inherits(try(force(expr), silent = TRUE), "try-error"))
  }

  # Maccone: a single U(1,3) factor has mean 2 and variance 1/3.
  x <- maccone(rep(1,7),c(3,rep(1,6)))
  near(x$mean,2); near(x$variance,1/3)
  near(maccone(rep(1,7),rep(1,7))$variance,0)
  near(maccone(c(0,rep(1,6)),c(0,rep(1,6)))$mean,0)
  error(maccone(rep(1,6),rep(1,6)))

  # Additional validation and boundary checks.
  stopifnot(identical(names(x), c("mean","variance","sd","meanlog","sdlog","quantiles")))
  error(maccone(rep(NA_real_,7),rep(1,7)))
  error(maccone(rep(2,7),rep(1,7)))

})
