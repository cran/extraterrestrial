# Base-R regression tests for glade_ballet_bastien().
library(extraterrestrial)

local({
  glade_ballet_bastien <- extraterrestrial::glade_ballet_bastien
  near <- function(x, y, tol = 1e-8) {
    stopifnot(isTRUE(all.equal(x, y, tolerance = tol)))
  }
  error <- function(expr) {
    stopifnot(inherits(try(force(expr), silent = TRUE), "try-error"))
  }

  # Glade et al.: fixed lifetime saturates at lambda*L; Poisson variance=mean.
  x <- glade_ballet_bastien(1,1,1,1,1,1,10,c(0,5,20))
  near(x$mean,c(0,5,10)); near(x$variance,x$mean)
  x <- glade_ballet_bastien(1,1,1,1,1,1,10,10,'exponential')
  near(x$mean,10*(1-exp(-1))); error(glade_ballet_bastien(1,1,1,1,1,1,0,1))

  # Additional validation and boundary checks.
  near(glade_ballet_bastien(1,1,1,1,1,1,10,0)$p_any,0)
  error(glade_ballet_bastien(1,1,1,1,1,1,10,-1))
  error(glade_ballet_bastien(1,1,1,NA_real_,1,1,10,1))

})
