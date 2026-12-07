# Base-R regression tests for seager().
library(extraterrestrial)

local({
  seager <- extraterrestrial::seager
  near <- function(x,y,tol=1e-8) {
    stopifnot(isTRUE(all.equal(x,y,tolerance=tol)))
  }
  error <- function(expr) {
    stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))
  }

  near(seager(500,.5,.2,.05,.5,.45),.5625)
  near(seager(10000,.5,.2,.05,.01,.1),.05)
  near(seager(10000,.5,.2,.05,.9,.8),36)
  near(seager(c(100,1000,10000),.5,.2,.05,.5,.4),c(.1,1,10))
  near(seager(10000,.5,.2,.05,.5,c(.01,.1,.5,1)),c(.25,2.5,12.5,25))
  near(seager(100,1,1,1,1,1),100)
  near(seager(10000,.5,.2,.05,.5,0),0)
  near(seager(0,1,1,1,1,1),0)
  # Version 2 validation requirements (not present in version 0.1.0).
  error(seager(-1,.5,.2,.05,.5,.4))
  error(seager(500,NA_real_,.2,.05,.5,.4))
  error(seager(500,Inf,.2,.05,.5,.4))
  error(seager(c(100,200),.5,.2,.05,.5,c(.1,.2,.3)))
  for (nm in c("fQ","fHZ","fo","fL","fS")) {
    args <- list(Ns=500,fQ=.5,fHZ=.2,fo=.05,fL=.5,fS=.4)
    args[[nm]] <- 1.01
    error(do.call(seager,args))
    args[[nm]] <- -.01
    error(do.call(seager,args))
  }
})
