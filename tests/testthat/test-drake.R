# Base-R regression tests for drake().
library(extraterrestrial)

local({
  drake <- extraterrestrial::drake
  near <- function(x,y,tol=1e-8) {
    stopifnot(isTRUE(all.equal(x,y,tolerance=tol)))
  }
  error <- function(expr) {
    stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))
  }

  near(drake(2,.9,.2,.001,.1,.5,1000), .018)
  near(drake(2,.9,.2,c(.001,.01,.1,1),.1,.5,1000), c(.018,.18,1.8,18))
  near(drake(2,1,3,1,1,1,10),60)
  near(drake(2,1,3,0,1,1,10),0)
  near(drake(0,1,3,1,1,1,10),0)
  error(drake(-1,.9,.2,.001,.1,.5,1000))
  error(drake(2,1.1,.2,.001,.1,.5,1000))
  error(drake(2,.9,.2,NA_real_,.1,.5,1000))
  error(drake(2,.9,.2,.001,.1,.5,Inf))
  error(drake(c(1,2),.9,.2,c(.01,.1,1),.1,.5,1000))
})
