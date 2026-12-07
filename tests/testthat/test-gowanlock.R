# Base-R regression tests for gowanlock().
library(extraterrestrial)

local({
  gowanlock <- extraterrestrial:::gowanlock
  near <- function(x, y, tol = 1e-8) {
    stopifnot(isTRUE(all.equal(x, y, tolerance = tol)))
  }
  error <- function(expr) {
    stopifnot(inherits(try(force(expr), silent = TRUE), "try-error"))
  }

  # Experimental Gowanlock: one planet recently reset; one unaffected.
  p <- data.frame(x=c(0,10),y=0,z=0,formation_time=0,eligible=TRUE)
  e <- data.frame(x=0,y=0,z=0,time=8,radius=1)
  x <- gowanlock(p,e,10,4)
  stopifnot(identical(x$planets$habitable,c(FALSE,TRUE))); near(x$fraction,.5)
  stopifnot(gowanlock(p,e[FALSE,],10,4)$n_habitable==2)
  error(gowanlock(p,e,10,-1))

  # Additional validation and boundary checks.
  stopifnot(identical(names(x),c("planets","n_habitable","fraction")))
  error(gowanlock(p,e,NA_real_,4))
  error(gowanlock(p,e,10,NA_real_))

})
