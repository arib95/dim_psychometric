twonn_distance_size <- function(D, minimum_size = 0L) {
  n <- attr(D, "Size")
  if (!inherits(D, "dist") || !is.numeric(D) || length(n) != 1L ||
      !is.numeric(n) || !is.finite(n) || n != floor(n) || n < minimum_size ||
      length(D) != n * (n - 1) / 2 || any(!is.finite(D) | D < 0)) return(NULL)
  n
}

.twonn_nearest_from_valid_distance <- function(D, n) {
  if (n < 2L) return(list(d1 = numeric(0), d2 = numeric(0)))
  if (n == 2L) return(list(d1 = rep(as.numeric(D), 2L), d2 = rep(Inf, 2L)))
  M <- as.matrix(D)
  diag(M) <- Inf
  negative <- -M
  first <- cbind(seq_len(n), max.col(negative, ties.method = "first"))
  d1 <- M[first]
  negative[first] <- -Inf
  second <- cbind(seq_len(n), max.col(negative, ties.method = "first"))
  list(d1 = d1, d2 = M[second])
}

twonn_nearest_distances <- function(D) {
  n <- twonn_distance_size(D)
  if (is.null(n)) stop("TwoNN requires a finite, nonnegative dist object with a valid size.")
  .twonn_nearest_from_valid_distance(D, n)
}

twonn_estimate <- function(D, epsilon = 1e-8, trim = .02,
                           preserve_positive_ties = FALSE, diagnostics = FALSE) {
  if (length(epsilon) != 1L || !is.numeric(epsilon) || !is.finite(epsilon) || epsilon <= 0 ||
      length(trim) != 1L || !is.numeric(trim) || !is.finite(trim) || trim < 0 || trim >= .5 ||
      length(preserve_positive_ties) != 1L || !is.logical(preserve_positive_ties) || is.na(preserve_positive_ties) ||
      length(diagnostics) != 1L || !is.logical(diagnostics) || is.na(diagnostics)) {
    stop("Invalid TwoNN settings.")
  }
  n <- twonn_distance_size(D, minimum_size = 3L)
  result <- list(estimate = NA_real_, status = "invalid_distance",
    n = if (is.null(n)) NA_integer_ else n,
    zero_first_fraction = NA_real_, tied_neighbour_fraction = NA_real_, exact_tie_fraction = NA_real_,
    epsilon = epsilon, trim = trim, preserve_positive_ties = preserve_positive_ties,
    n_log_ratios = 0L)
  if (is.null(n)) return(if (diagnostics) result else result$estimate)
  if (!any(D > 0)) {
    result$status <- "zero_geometry"
    result$zero_first_fraction <- result$tied_neighbour_fraction <- result$exact_tie_fraction <- 1
    return(if (diagnostics) result else result$estimate)
  }
  neighbours <- .twonn_nearest_from_valid_distance(D, n)
  d1 <- neighbours$d1
  d2 <- neighbours$d2
  a <- pmax(d1, epsilon)
  b <- pmax(d2, a + epsilon)
  ratios <- b / a
  keep <- is.finite(ratios) & ratios > 1
  logs <- log(ratios)
  if (preserve_positive_ties) {
    positive_ties <- d1 > 0 & d2 == d1
    logs[positive_ties] <- 0
    keep <- is.finite(logs) & logs >= 0
  }
  logs <- sort(logs[keep])
  k <- floor(trim * length(logs))
  if (k > 0L && 2L * k < length(logs)) logs <- logs[(k + 1L):(length(logs) - k)]
  result$estimate <- if (length(logs)) 1 / mean(logs) else NA_real_
  result$status <- if (is.finite(result$estimate)) "finite" else "undefined"
  result$zero_first_fraction <- mean(d1 == 0)
  result$tied_neighbour_fraction <- mean(abs(d2 - d1) < 1e-12)
  result$exact_tie_fraction <- mean(d2 == d1)
  result$n_log_ratios <- length(logs)
  if (diagnostics) result else result$estimate
}
