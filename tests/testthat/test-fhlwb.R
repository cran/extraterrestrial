# Base-R regression tests for fhlwb().
library(extraterrestrial)

local({
  fhlwb <- extraterrestrial::fhlwb
  near <- function(x,y,tol=1e-8) {
    stopifnot(isTRUE(all.equal(x,y,tolerance=tol)))
  }
  error <- function(expr) {
    stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))
  }

  # Five benchmark scenarios from the earlier Foucher regression script.
  p <- rbind(c(1,1,.22,.17,1,.9),
             c(.1,.22,.75,.94,.28,.16),
             c(.1,.22,.75,.94,.19,.00002),
             c(.1,.22,.75,.94,.28,.56),
             c(.1,.22,.75,.94,.19,.50))
  a <- fhlwb(p[,1],p[,2],p[,3],p[,4],p[,5],p[,6],200,47)
  expected_p <- c(.03366,.000694848,.000000058938,.002431968,.00147345)
  expected_n <- expected_p * 200e9
  near(a[[1]],100*expected_p,1e-12)
  near(a[[2]],expected_n,1e-12)
  near(a[[3]],(47e12/expected_n)^(1/3),1e-12)
  stopifnot(all(round(a[[3]])==c(19,70,1586,46,54)))
  stopifnot(identical(names(a),c(
    "Proportion of life-hosting star systems (PL, %)",
    "Number of Planets with Life (NL)",
    "Distance between 2 life-hosting star systems (DL, light years)")))
  for (i in seq_len(nrow(p))) {
    near(do.call(fhlwb,as.list(c(p[i,],200,47))),lapply(a,`[`,i))
  }
  z <- fhlwb(1,1,.22,0,1,.9,200,47)
  stopifnot(z[[1]]==0,z[[2]]==0,identical(z[[3]],Inf))
  v <- fhlwb(1,1,.22,.17,1,.9,200,c(47,376))
  # Version 2 requires scalar expansion across all output fields.
  stopifnot(all(lengths(v)==2L))
  near(v[[3]][2],2*v[[3]][1])
  error(fhlwb(1.1,1,.22,.17,1,.9,200,47))
  error(fhlwb(1,1,-.22,.17,1,.9,200,47))
  error(fhlwb(1,1,.22,NA_real_,1,.9,200,47))
  error(fhlwb(1,1,.22,.17,1,.9,-1,47))
  error(fhlwb(1,1,.22,.17,1,.9,200,0))
  error(fhlwb(1,1,.22,.17,1,.9,200,Inf))
  error(fhlwb(c(0,1),1,.22,c(.1,.2,.3),1,.9,200,47))
})
