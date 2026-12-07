# Base-R regression tests for grimaldi().
library(extraterrestrial)

local({
  grimaldi <- extraterrestrial::grimaldi
  near <- function(x, y, tol = 1e-8) {
    stopifnot(isTRUE(all.equal(x, y, tolerance = tol)))
  }
  error <- function(expr) {
    stopifnot(inherits(try(force(expr), silent = TRUE), "try-error"))
  }

  # Grimaldi: independent probabilities .2 and .3 give 1-(.8*.7)=.44.
  x <- grimaldi(c(.2,.3)); near(x$p_any,.44); near(x$mean,.5)
  near(grimaldi(.2,3)$p_any,1-.8^3); near(grimaldi(1,0)$p_any,0)
  error(grimaldi(1.01)); error(grimaldi(.1,2.5))

  # Additional validation and boundary checks.
  near(x$p_any+x$p_none,1)
  near(grimaldi(0,100)$p_any,0)
  near(grimaldi(1,1)$p_any,1)
  error(grimaldi(NA_real_))
  error(grimaldi(c(.2,.3),N=2))

})
