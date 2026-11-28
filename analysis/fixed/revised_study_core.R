load_study_twonn_core <- function() {
  source_files <- vapply(sys.frames(), function(frame) {
    path <- get0("ofile", envir = frame, inherits = FALSE)
    if (is.character(path) && length(path) == 1L) path else NA_character_
  }, character(1L))
  candidates <- unique(stats::na.omit(c(
    file.path(dirname(source_files), "twonn_core.R"),
    file.path(getwd(), "tools", "twonn_core.R"),
    file.path(getwd(), "twonn_core.R"),
    file.path(getwd(), "dim_psychometric", "tools", "twonn_core.R")
  )))
  path <- candidates[file.exists(candidates)][1L]
  if (!length(path) || is.na(path)) stop("Cannot find tools/twonn_core.R")
  source(path, local = parent.frame(), chdir = FALSE)
  invisible(path)
}

load_study_twonn_core()

study_with_seed <- function(seed, fun) {
  kind <- RNGkind()
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) previous <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    do.call(RNGkind, as.list(kind))
    if (had_seed) assign(".Random.seed", previous, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
  })
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  set.seed(seed)
  fun()
}

study_response_matrix <- function(X, minimum_rows = 1L) {
  if (is.data.frame(X)) {
    X <- as.data.frame(lapply(X, function(x) {
      if (is.factor(x) || is.character(x)) suppressWarnings(as.numeric(as.character(x))) else x
    }), check.names = FALSE, row.names = rownames(X))
  }
  X <- as.matrix(X)
  if (!is.numeric(X) || nrow(X) < minimum_rows || ncol(X) < 2L || any(!is.finite(X)) || any(!X %in% 1:5)) {
    stop("Responses must contain complete items coded 1 to 5 and satisfy the required sample size.")
  }
  if (is.null(colnames(X)) || is.null(rownames(X)) || anyDuplicated(colnames(X)) || anyDuplicated(rownames(X))) {
    stop("Unique participant and item identifiers are required.")
  }
  X
}

study_partition <- function(X, seed = 20261002L, proportions = c(train = .6, validation = .2, test = .2)) {
  X <- study_response_matrix(X, minimum_rows = 3L)
  if (!identical(names(proportions), c("train", "validation", "test")) ||
      any(!is.finite(proportions) | proportions <= 0) || abs(sum(proportions) - 1) > 1e-12) {
    stop("Supply positive train, validation and test proportions summing to one.")
  }
  keys <- apply(X[, sort(colnames(X)), drop = FALSE], 1L, paste0, collapse = "")
  groups <- sort(unique(keys))
  if (length(groups) < 3L) stop("At least three distinct response profiles are required.")
  sizes <- tabulate(match(keys, groups), nbins = length(groups))
  order <- study_with_seed(seed, function() sample.int(length(groups)))
  midpoint <- (cumsum(sizes[order]) - sizes[order] / 2) / nrow(X)
  allocation <- names(proportions)[findInterval(midpoint, c(0, cumsum(proportions)), rightmost.closed = TRUE)]
  group_assignment <- stats::setNames(allocation, groups[order])
  partition <- unname(group_assignment[keys])
  if (!all(names(proportions) %in% partition)) stop("Profile groups are too imbalanced for three nonempty partitions.")
  rows <- lapply(names(proportions), function(s) which(partition == s))
  names(rows) <- names(proportions)
  list(indices = rows, assignment = data.frame(participant_id = rownames(X), partition = partition,
    profile_group = match(keys, groups)), target_proportions = proportions,
    achieved_proportions = vapply(rows, length, integer(1L)) / nrow(X),
    n_profiles = length(groups), n_repeated_rows = nrow(X) - length(groups), seed = seed)
}

study_weights <- function(X, weights) {
  if (is.null(names(weights)) || anyDuplicated(names(weights))) stop("Weights must have unique item names.")
  weights <- weights[colnames(X)]
  if (any(!is.finite(weights) | weights < 0) || sum(weights) <= 0) stop("Invalid item weights.")
  weights
}

study_distance <- function(X, weights = stats::setNames(rep(1, ncol(X)), colnames(X)),
                           geometry = c("ordinal", "nominal", "euclidean")) {
  geometry <- match.arg(geometry)
  X <- study_response_matrix(X)
  weights <- study_weights(X, weights)
  total <- numeric(nrow(X) * (nrow(X) - 1L) / 2L)
  for (j in which(weights > 0)) {
    d <- as.numeric(stats::dist(X[, j, drop = FALSE])) / 4
    if (geometry == "nominal") d <- as.numeric(d > 0)
    if (geometry == "euclidean") d <- d^2
    total <- total + weights[j] * d
  }
  total <- total / sum(weights)
  if (geometry == "euclidean") total <- sqrt(total)
  structure(total, Size = nrow(X), Labels = rownames(X), Diag = FALSE, Upper = FALSE, class = "dist")
}

study_geometry_cache <- function(X, geometry = c("ordinal", "nominal", "euclidean")) {
  geometry <- match.arg(geometry)
  X <- study_response_matrix(X)
  if (geometry == "nominal") {
    cache <- gower_opt_make_nominal_mismatch_cache(as.data.frame(lapply(as.data.frame(X), factor)))
  } else {
    components <- lapply(seq_len(ncol(X)), function(j) {
      d <- as.numeric(stats::dist(X[, j, drop = FALSE])) / 4
      if (geometry == "euclidean") d^2 else d
    })
    observed <- rep(1, length(components[[1L]]))
    cache <- list(N = components, S = rep(list(observed), ncol(X)), n = nrow(X), nominal_raw = FALSE)
  }
  cache$geometry <- geometry
  cache
}

study_twonn <- function(D, epsilon = 1e-8, trim = .02, preserve_positive_ties = FALSE,
                        diagnostics = FALSE) {
  twonn_estimate(D, epsilon = epsilon, trim = trim,
    preserve_positive_ties = preserve_positive_ties, diagnostics = diagnostics)
}

study_knee <- function(weights, w_min = .05, active_epsilon = 1e-8, kmin = NULL) {
  if (is.null(names(weights)) || any(!is.finite(weights))) stop("Invalid optimisation weights.")
  w <- pmax(w_min, weights)
  names(w) <- names(weights)
  w <- w[order(-w, names(w))]
  p <- length(w)
  plateau <- which(w >= .95)
  start <- if (!length(plateau) || max(plateau) == p) 1L else max(plateau)
  y <- w[start:p]
  spread <- max(y) - min(y)
  knee <- if (length(y) < 3L || spread <= .Machine$double.eps) length(y) else {
    which.max(abs((y - min(y)) / spread - (1 - (seq_along(y) - 1) / (length(y) - 1))))
  }
  if (is.null(kmin)) kmin <- max(30L, ceiling(.1 * p))
  cut <- min(p, max(start + knee - 1L, kmin))
  retained <- names(w)[seq_len(cut)]
  list(selected = retained, active = retained[w[retained] > w_min + active_epsilon], threshold = w[cut])
}

study_select <- function(X_train, geometry = c("ordinal", "nominal", "euclidean"),
                         runs = 20L, calibration_n = 250L, seed = 20261002L,
                         w_min = .05, min_prop = .35, max_iter = 1000L, eval_per_iter = 50L,
                         kmin = NULL, progress = NULL, run_cache = NULL,
                         calibration_policy = c("resampled", "fixed")) {
  geometry <- match.arg(geometry)
  calibration_policy <- match.arg(calibration_policy)
  X <- study_response_matrix(X_train, minimum_rows = 3L)
  X <- X[, sort(colnames(X)), drop = FALSE]
  if (runs < 1L || calibration_n < 3L || calibration_n > nrow(X)) stop("Invalid calibration size or run count.")
  if (min_prop <= 0 || min_prop > 1 || w_min <= 0 || w_min >= 1) stop("Invalid retention settings.")
  seeds <- study_with_seed(seed, function() sample.int(.Machine$integer.max - 1L, 2L * runs))
  run_results <- vector("list", runs)
  started <- proc.time()[["elapsed"]]
  for (r in seq_len(runs)) {
    sampling_seed <- seeds[if (calibration_policy == "fixed") 1L else r]
    compute_run <- function() {
    indices <- study_with_seed(sampling_seed, function() sample.int(nrow(X)))[seq_len(calibration_n)]
    cache <- study_geometry_cache(X[indices, , drop = FALSE], geometry)
    criterion <- function(D) {
      if (geometry == "euclidean") D[] <- sqrt(D)
      study_twonn(D)
    }
    fit <- study_with_seed(seeds[runs + r], function() {
      gower_opt_stochastic_weights(cache, colnames(X), stats::setNames(rep(1, ncol(X)), colnames(X)),
        id_fun = criterion, w_min = w_min, max_iter = max_iter, eval_per_iter = eval_per_iter)
    })
    fit$calibration_ids <- rownames(X)[indices]
    fit$retention <- study_knee(fit$weights, w_min = w_min, kmin = kmin)
    fit$sampling_seed <- sampling_seed
    fit$search_seed <- seeds[runs + r]
    fit
    }
    fit <- if (is.null(run_cache)) compute_run() else run_cache(r, compute_run)
    expected_ids <- rownames(X)[study_with_seed(sampling_seed, function() sample.int(nrow(X)))[seq_len(calibration_n)]]
    if (!identical(fit$calibration_ids, expected_ids) || !identical(names(fit$weights), colnames(X)) ||
        !identical(fit$sampling_seed, sampling_seed) || !identical(fit$search_seed, seeds[runs + r])) {
      stop("Cached selection run is inconsistent with its training sample or seeds.")
    }
    run_results[[r]] <- fit
    if (!is.null(progress)) progress(r, runs)
  }
  W <- vapply(run_results, function(z) z$weights[colnames(X)], numeric(ncol(X)))
  frequency <- stats::setNames(rowMeans(vapply(run_results,
    function(z) colnames(X) %in% z$retention$active, logical(ncol(X)))), colnames(X))
  means <- stats::setNames(rowMeans(W), colnames(X))
  maximum <- apply(W, 1L, max)
  selected <- colnames(X)[frequency >= min_prop & maximum > w_min + 1e-8]
  fallback <- !length(selected)
  if (fallback) {
    selected <- run_results[[1L]]$retention$active
    if (!length(selected)) selected <- run_results[[1L]]$retention$selected
  }
  final <- stats::setNames(pmax(0, means - w_min * (1 - frequency)), names(means))
  divisor <- max(final[selected])
  if (!is.finite(divisor) || divisor <= 0) divisor <- 1
  final <- final / divisor
  list(selected_items = selected, mean_weights = means, consensus_weights = final,
       survival_frequency = frequency, runs = run_results, fallback = fallback,
       training_ids = rownames(X), elapsed_seconds = proc.time()[["elapsed"]] - started,
       config = list(geometry = geometry, runs = runs, calibration_n = calibration_n, seed = seed,
         w_min = w_min, min_prop = min_prop, max_iter = max_iter, eval_per_iter = eval_per_iter,
         kmin = kmin, calibration_policy = calibration_policy,
         sampling = if (calibration_policy == "fixed") "one_permutation_of_training_rows_for_all_searches" else "independent_permutations_of_training_rows",
         tie_order = "item_identifier"))
}

study_fit_pca <- function(X_train, selected_items = colnames(X_train),
                          weights = stats::setNames(rep(1, ncol(X_train)), colnames(X_train)),
                          encoding = c("ordinal", "nominal"), rank = 10L) {
  encoding <- match.arg(encoding)
  X <- study_response_matrix(X_train, minimum_rows = 3L)
  prepared <- prepare_representation(as.data.frame(if (encoding == "ordinal") (X - 1) / 4 else X),
    nominal_items = if (encoding == "nominal") colnames(X) else NULL, cache_covariance = TRUE)
  zero_categories <- list()
  if (encoding == "nominal") {
    for (item in prepared$preprocess$item_names) {
      zero_categories[[item]] <- setdiff(as.character(1:5), prepared$preprocess$specs[[item]]$levels)
      prepared$preprocess$specs[[item]]$levels <- as.character(1:5)
      prepared$preprocess$specs[[item]]$columns <- paste0(item, "__level__", make.names(as.character(1:5)))
    }
  }
  fit <- fit_representation(selected_items = selected_items, item_weights = weights,
    prepared = prepared, rank = rank, decomp_method = "pca")
  fit$study_encoding <- encoding
  fit$unobserved_training_categories <- zero_categories
  fit$constant_training_items <- setdiff(colnames(X), prepared$preprocess$item_names)
  fit
}

study_project_pca <- function(fit, X_new) {
  X <- study_response_matrix(X_new)
  if (identical(fit$study_encoding, "ordinal")) X <- (X - 1) / 4
  apply_representation(fit, as.data.frame(X))
}

study_fit_readout <- function(scores_train, Y_train, scores_validation = NULL, Y_validation = NULL,
                              penalties = 10^(-4:4)) {
  X <- as.matrix(scores_train)
  Y <- as.matrix(Y_train)
  if (nrow(X) != nrow(Y) || nrow(X) < 3L || any(!is.finite(X)) || any(!is.finite(Y))) {
    stop("Readout training inputs must be finite and row-aligned.")
  }
  if (is.null(rownames(X)) || anyDuplicated(rownames(X)) || !identical(rownames(X), rownames(Y))) {
    stop("Readout participant identifiers must be unique and aligned.")
  }
  if (is.null(colnames(X)) || is.null(colnames(Y))) stop("Readout inputs need column names.")
  if (!length(penalties) || any(!is.finite(penalties) | penalties < 0)) stop("Invalid penalties.")
  center <- colMeans(X)
  scale <- apply(X, 2L, stats::sd)
  keep <- is.finite(scale) & scale > 1e-12
  if (!any(keep)) stop("No varying readout predictors.")
  X <- sweep(sweep(X[, keep, drop = FALSE], 2L, center[keep], "-"), 2L, scale[keep], "/")
  y_center <- colMeans(Y)
  Y0 <- sweep(Y, 2L, y_center, "-")
  decomp <- svd(X, nu = min(dim(X)), nv = min(dim(X)))
  coefficients <- function(lambda) {
    multiplier <- if (lambda == 0) ifelse(decomp$d > max(decomp$d) * 1e-10, 1 / decomp$d, 0) else {
      decomp$d / (decomp$d^2 + nrow(X) * lambda)
    }
    answer <- decomp$v %*% (multiplier * crossprod(decomp$u, Y0))
    dimnames(answer) <- list(colnames(X), colnames(Y))
    answer
  }
  if (length(penalties) > 1L) {
    V <- as.matrix(scores_validation)
    T <- as.matrix(Y_validation)
    if (is.null(rownames(V)) || anyDuplicated(rownames(V)) ||
        !identical(colnames(V), names(center)) || !identical(colnames(T), colnames(Y)) ||
        !identical(rownames(V), rownames(T)) || nrow(V) != nrow(T) || !nrow(V) ||
        any(!is.finite(V)) || any(!is.finite(T))) stop("Invalid validation inputs.")
    if (length(intersect(rownames(scores_train), rownames(V)))) stop("Training and validation participants overlap.")
    V <- sweep(sweep(V[, keep, drop = FALSE], 2L, center[keep], "-"), 2L, scale[keep], "/")
    error <- vapply(penalties, function(lambda) mean((sweep(V %*% coefficients(lambda), 2L, y_center, "+") - T)^2), numeric(1L))
    chosen <- which(error == min(error))
    lambda <- max(penalties[chosen])
  } else {
    error <- NA_real_
    lambda <- penalties[[1L]]
  }
  list(coefficients = coefficients(lambda), center = center[keep], scale = scale[keep],
       target_mean = y_center, penalty = lambda, validation_error = error, penalties = penalties,
       training_ids = rownames(scores_train), validation_ids = rownames(scores_validation),
       objective = "mean_squared_error_plus_lambda_squared_coefficient_norm")
}

study_predict_readout <- function(fit, scores) {
  X <- as.matrix(scores)
  if (!all(names(fit$center) %in% colnames(X)) || any(!is.finite(X))) stop("Invalid readout predictors.")
  X <- sweep(sweep(X[, names(fit$center), drop = FALSE], 2L, fit$center, "-"), 2L, fit$scale, "/")
  sweep(X %*% fit$coefficients, 2L, fit$target_mean, "+")
}

study_prediction_metrics <- function(predicted, target, training_mean) {
  predicted <- as.matrix(predicted)
  target <- as.matrix(target)
  if (!identical(dimnames(predicted), dimnames(target)) || !identical(dim(predicted), dim(target)) ||
      any(!is.finite(predicted)) || any(!is.finite(target))) stop("Prediction targets must be finite and aligned.")
  if (!all(colnames(target) %in% names(training_mean))) stop("Missing training target means.")
  squared_error <- colSums((target - predicted)^2)
  denominator <- colSums(sweep(target, 2L, training_mean[colnames(target)], "-")^2)
  data.frame(target = colnames(target), mse = squared_error / nrow(target),
    r2 = ifelse(denominator > 0, 1 - squared_error / denominator, NA_real_),
    n = nrow(target), denominator = denominator, row.names = NULL)
}
