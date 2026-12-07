# Internal input validation for Drake, Seager and FHLWB.
.validate_inputs <- function(args, fractions = character(),
                             positive = character()) {
  if (!is.list(args) || !length(args)) {
    stop("Inputs must be a non-empty list", call. = FALSE)
  }
  for (i in seq_along(args)) {
    x <- args[[i]]
    nm <- if (is.null(names(args))) as.character(i) else names(args)[i]
    if (!is.numeric(x) || is.complex(x) || is.object(x) ||
        !is.null(dim(x)) || !length(x) || any(!is.finite(x))) {
      stop(sprintf("%s must be a non-empty finite real numeric vector", nm),
           call. = FALSE)
    }
    if (any(x < 0)) {
      stop(sprintf("%s must be non-negative", nm), call. = FALSE)
    }
    if (nm %in% fractions && any(x > 1)) {
      stop(sprintf("%s must be between 0 and 1", nm), call. = FALSE)
    }
    if (nm %in% positive && any(x <= 0)) {
      stop(sprintf("%s must be strictly positive", nm), call. = FALSE)
    }
  }
  lens <- lengths(args)
  if (any(!lens %in% c(1L, max(lens)))) {
    stop("Inputs must be scalar or have a common length", call. = FALSE)
  }
  invisible(TRUE)
}

# Elementwise multiplication with scalar expansion and zero handling.
.model_product <- function(args) {
  .validate_inputs(args)
  n <- max(lengths(args))
  values <- lapply(args, rep_len, length.out = n)
  vapply(seq_len(n), function(i) {
    x <- vapply(values, function(v) v[[i]], numeric(1))
    if (any(x == 0)) return(0)
    result <- prod(x)
    if (!is.finite(result) || result == 0) {
      result <- exp(sum(log(x)))
    }
    if (!is.finite(result)) {
      stop("Numerical overflow in model product", call. = FALSE)
    }
    result
  }, numeric(1))
}
