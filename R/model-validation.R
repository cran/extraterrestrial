# Internal helpers for the additional models; separate from validation.R.
.et_num <- function(x, name, lower = 0, upper = Inf, positive = FALSE,
                    scalar = FALSE, integer = FALSE) {
  if (!is.numeric(x) || is.complex(x) || !is.null(dim(x)) || !length(x) ||
      any(!is.finite(x)) || any(x < lower | x > upper) ||
      (positive && any(x <= 0)) || (scalar && length(x) != 1L) ||
      (integer && any(x != floor(x)))) {
    stop(sprintf("Invalid numeric input: %s", name), call. = FALSE)
  }
  invisible(x)
}
.et_args <- function(args, fractions = character(), positive = character()) {
  for (nm in names(args)) {
    .et_num(args[[nm]], nm, upper = if (nm %in% fractions) 1 else Inf,
            positive = nm %in% positive)
  }
  n <- max(lengths(args))
  if (any(!lengths(args) %in% c(1L, n)))
    stop("Inputs must be scalar or have a common length", call. = FALSE)
  as.data.frame(lapply(args, rep_len, length.out = n))
}
.et_weights <- function(x) {
  if (any(!is.finite(x)) || any(x < 0) || max(x) <= 0)
    stop("Cannot normalize posterior weights", call. = FALSE)
  x <- x / max(x)
  x / sum(x)
}
.et_grid_n <- function(n) .et_num(n, "n", lower = 2, upper = 100000,
                                  scalar = TRUE, integer = TRUE)
.et_prob <- function(rate, time) -expm1(-rate * time)
