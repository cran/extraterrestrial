# Base-R regression tests for kipping().
library(extraterrestrial)

local({
  kipping <- extraterrestrial::kipping
  near <- function(x, y, tol = 1e-8) {
    stopifnot(isTRUE(all.equal(x, y, tolerance = tol)))
  }
  error <- function(expr) {
    stopifnot(inherits(try(force(expr), silent = TRUE), "try-error"))
  }

  # Kipping: independent direct quadrature benchmark for selected rate pair.
  x <- kipping(.3,.6,1.5,n=4)
  near(sum(x$posterior_mass),1); stopifnot(all(x$likelihood>=0 & x$likelihood<=1))
  a <- x$lambda_life[1]; b <- x$lambda_intelligence[1]
  den <- stats::integrate(function(z) a*exp(-a*z)*(-expm1(-b*(1.5-z))),0,1.5)$value
  # Here tI+2*tL <= T: evidence rectangle is entirely feasible.
  num <- (-expm1(-a*.3))*exp(-b*.6)*(-expm1(-b*.3))
  near(x$likelihood[1],num/den,1e-6)
  y <- kipping(.6,.6,1.5,n=4)
  a <- y$lambda_life[1]; b <- y$lambda_intelligence[1]
  den <- stats::integrate(function(z) a*exp(-a*z)*(-expm1(-b*(1.5-z))),0,1.5)$value
  num <- stats::integrate(function(z) a*exp(-a*z)*exp(-b*.6)*
    (-expm1(-b*pmin(.6,1.5-z-.6))),0,.6,subdivisions=200L)$value
  near(y$likelihood[1],num/den,1e-6)
  error(kipping(.5,.8,1,n=4))

  # Additional validation and boundary checks.
  near(sum(y$posterior_mass),1)
  stopifnot(nrow(y)==16L, all(is.finite(y$likelihood)))
  error(kipping(NA_real_,.6,1.5,n=4))
  error(kipping(.3,.6,1.5,n=1))

})
