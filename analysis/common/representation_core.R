representation_encoding_version <- function(preprocess) {
  kinds <- unique(vapply(preprocess$specs[preprocess$item_names], function(spec) spec$kind, character(1)))
  if (!length(kinds) || any(!kinds %in% c("numeric", "nominal"))) stop("Invalid representation item types.")
  if (identical(kinds, "numeric")) return("numeric_scored_v1")
  if (identical(kinds, "nominal")) return("nominal_full_v1")
  "mixed_full_v1"
}

representation_nominal_values <- function(v, na_level = NULL) {
  values <- as.character(v)
  if (!is.null(na_level)) values[is.na(values)] <- na_level
  values
}

representation_numeric_values <- function(v) {
  if (is.factor(v)) v <- as.character(v)
  suppressWarnings(as.numeric(v))
}

representation_encode <- function(X_raw, preprocess) {
  X <- as.data.frame(X_raw, check.names = FALSE)
  absent <- setdiff(preprocess$item_names, names(X))
  if (length(absent)) stop("Missing representation items: ", paste(absent, collapse = ", "))
  blocks <- lapply(preprocess$item_names, function(nm) {
    spec <- preprocess$specs[[nm]]
    v <- X[[nm]]
    if (identical(spec$kind, "nominal")) {
      v <- representation_nominal_values(v, spec$na_level)
      if (anyNA(v)) {
        if (is.null(spec$fill)) stop("Missing response in representation item: ", nm)
        v[is.na(v)] <- spec$fill
      }
      unseen <- setdiff(unique(v), spec$levels)
      if (length(unseen)) stop("Unseen response level in representation item ", nm, ": ", paste(unseen, collapse = ", "))
      out <- vapply(spec$levels, function(level) as.numeric(v == level), numeric(nrow(X)))
      if (is.null(dim(out))) out <- matrix(out, ncol = length(spec$levels))
    } else {
      v <- if (!is.null(spec$ordered_levels)) {
        match(as.character(v), spec$ordered_levels)
      } else representation_numeric_values(v)
      if (any(!is.finite(v))) {
        if (is.null(spec$fill)) stop("Nonfinite response in representation item: ", nm)
        v[!is.finite(v)] <- spec$fill
      }
      out <- matrix(v, ncol = 1L)
    }
    colnames(out) <- spec$columns
    out
  })
  encoded <- do.call(cbind, blocks)
  rownames(encoded) <- rownames(X)
  encoded[, preprocess$columns, drop = FALSE]
}

prepare_representation <- function(X_raw, nominal_items = NULL, missing = c("error", "mode"),
                                   treat_ordinals_as_nominal = TRUE, cache_covariance = FALSE) {
  missing <- match.arg(missing)
  X <- as.data.frame(X_raw, check.names = FALSE)
  if (nrow(X) < 3L || !ncol(X)) stop("Representation needs at least three rows and one item.")
  if (anyDuplicated(names(X)) || anyDuplicated(rownames(X))) stop("Representation item names and row IDs must be unique.")
  if (!is.null(nominal_items) && length(setdiff(nominal_items, names(X)))) stop("Unknown nominal item names.")
  specs <- list()
  varmap <- levelmap <- character()
  for (nm in names(X)) {
    v <- X[[nm]]
    nominal <- nm %in% nominal_items || is.character(v) || is.logical(v) ||
      (is.factor(v) && (!is.ordered(v) || isTRUE(treat_ordinals_as_nominal)))
    if (nominal) {
      na_level <- NULL
      if (is.factor(v) && anyNA(levels(v))) {
        na_level <- make.unique(c(as.character(stats::na.omit(levels(v))), ".NA_level."))[[length(levels(v))]]
      }
      values <- representation_nominal_values(v, na_level)
      if (anyNA(values) && missing == "error") stop("Missing response in representation item: ", nm)
      observed <- values[!is.na(values)]
      if (length(unique(observed)) < 2L) next
      lev <- if (is.factor(v)) representation_nominal_values(levels(droplevels(v)), na_level) else sort(unique(observed))
      lev <- lev[!is.na(lev) & lev %in% observed]
      fill <- if (missing == "mode") names(sort(table(observed), decreasing = TRUE))[[1L]] else NULL
      cols <- paste0(nm, "__level__", make.names(lev, unique = TRUE))
      specs[[nm]] <- list(kind = "nominal", levels = lev, fill = fill, na_level = na_level, columns = cols)
      varmap <- c(varmap, stats::setNames(rep(nm, length(cols)), cols))
      levelmap <- c(levelmap, stats::setNames(lev, cols))
    } else {
      ordered_levels <- if (is.ordered(v)) levels(v) else NULL
      values <- if (is.null(ordered_levels)) representation_numeric_values(v) else as.numeric(v)
      if (any(!is.finite(values)) && missing == "error") stop("Nonfinite response in representation item: ", nm)
      observed <- values[is.finite(values)]
      if (length(unique(observed)) < 2L) next
      fill <- if (missing == "mode") stats::median(observed) else NULL
      specs[[nm]] <- list(kind = "numeric", ordered_levels = ordered_levels, fill = fill, columns = nm)
      varmap <- c(varmap, stats::setNames(nm, nm))
      levelmap <- c(levelmap, stats::setNames(NA_character_, nm))
    }
  }
  if (!length(specs)) stop("No nonconstant representation items remain.")
  if (anyDuplicated(names(varmap))) stop("Encoded column names must be unique.")
  preprocess <- list(item_names = names(specs), specs = specs, columns = names(varmap),
                     varmap = varmap, levelmap = levelmap, missing = missing)
  encoded <- representation_encode(X, preprocess)
  center <- colMeans(encoded)
  sds <- apply(encoded, 2L, stats::sd)
  keep <- is.finite(sds) & sds > 1e-12
  if (!any(keep)) stop("No nonconstant encoded columns remain.")
  preprocess$columns <- colnames(encoded)[keep]
  preprocess$varmap <- varmap[keep]
  preprocess$levelmap <- levelmap[keep]
  preprocess$item_names <- unique(unname(varmap[keep]))
  preprocess$center <- center[keep]
  preprocess$scale <- sds[keep]
  Z <- sweep(sweep(encoded[, keep, drop = FALSE], 2L, preprocess$center, "-"), 2L, preprocess$scale, "/")
  attr(Z, "varmap") <- unname(preprocess$varmap)
  out <- list(X_std = Z, preprocess = preprocess)
  if (isTRUE(cache_covariance)) out$covariance <- crossprod(Z) / (nrow(Z) - 1L)
  out
}

fit_representation <- function(X_raw = NULL, selected_items, item_weights, decomp_method = "pca",
                               rank = 10L, prepared = NULL, nominal_items = NULL, missing = "error", seed = 42L) {
  if (is.null(prepared)) prepared <- prepare_representation(X_raw, nominal_items = nominal_items, missing = missing)
  method <- if (decomp_method == "robust_pca") "robpca" else decomp_method
  if (!method %in% c("pca", "robpca")) stop("Unknown decomposition: ", decomp_method)
  selected <- intersect(selected_items, prepared$preprocess$item_names)
  if (!length(selected)) stop("No selected nonconstant items remain.")
  if (is.null(names(item_weights))) stop("Item weights must be named.")
  w <- item_weights[selected]
  if (any(!is.finite(w) | w < 0)) stop("Selected item weights must be finite and nonnegative.")
  selected <- selected[w > 0]
  w <- w[selected]
  columns <- prepared$preprocess$columns[prepared$preprocess$varmap %in% selected]
  map <- prepared$preprocess$varmap[columns]
  w_enc <- stats::setNames(as.numeric(w[map] / table(map)[map]), columns)
  if (!length(columns) || sum(w_enc) <= 0) stop("No positively weighted representation columns remain.")
  totals <- tapply(w_enc, map, sum)
  if (max(abs(totals[names(w)] - w)) > 1e-10) stop("Encoded item weights do not sum to source weights.")
  k <- min(as.integer(rank), ncol(prepared$X_std[, columns, drop = FALSE]), nrow(prepared$X_std) - 1L)
  if (!is.finite(k) || k < 2L) stop("At least two feasible components are required.")
  Z <- sweep(prepared$X_std[, columns, drop = FALSE], 2L, sqrt(w_enc), "*")
  robust_eigenvalues <- NULL
  robust_configuration <- NULL
  if (method == "pca") {
    covariance <- if (!is.null(prepared$covariance)) {
      prepared$covariance[columns, columns, drop = FALSE] * outer(sqrt(w_enc), sqrt(w_enc))
    } else crossprod(Z) / (nrow(Z) - 1L)
    eig <- eigen(covariance, symmetric = TRUE)
    usable <- sum(eig$values > max(eig$values[1L], 1) * 1e-12)
    k <- min(k, usable)
    if (k < 2L) stop("The weighted representation has fewer than two nonzero components.")
    loadings <- eig$vectors[, seq_len(k), drop = FALSE]
    signs <- apply(loadings, 2L, function(v) if (v[which.max(abs(v))] < 0) -1 else 1)
    loadings <- sweep(loadings, 2L, signs, "*")
    center <- stats::setNames(rep(0, ncol(Z)), colnames(Z))
    scores <- Z %*% loadings
    model_eigenvalues <- eig$values[seq_len(k)]
  } else {
    had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
    on.exit(if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv) else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
    set.seed(as.integer(seed))
    robust_configuration <- list(
      implementation = "rrcov::PcaHubert",
      package_version = as.character(utils::packageVersion("rrcov")),
      arguments = list(k = k, kmax = k, scale = FALSE, signflip = TRUE),
      remaining_arguments = "defaults of the recorded rrcov version",
      rng_seed = as.integer(seed), rng_kind = RNGkind()
    )
    fit <- rrcov::PcaHubert(Z, k = k, kmax = k, scale = FALSE, signflip = TRUE)
    k <- min(k, ncol(fit@loadings), ncol(fit@scores))
    if (k < 2L) stop("ROBPCA returned fewer than two components.")
    loadings <- fit@loadings[, seq_len(k), drop = FALSE]
    center <- stats::setNames(as.numeric(fit@center), colnames(Z))
    scores <- sweep(Z, 2L, center, "-") %*% loadings
    robust_eigenvalues <- as.numeric(fit@eigenvalues[seq_len(k)])
    model_eigenvalues <- robust_eigenvalues
  }
  rownames(loadings) <- columns
  colnames(loadings) <- colnames(scores) <- paste0("b", seq_len(k))
  rownames(scores) <- rownames(prepared$X_std)
  spectrum <- as.numeric(apply(scores, 2L, stats::var))
  total <- sum(apply(Z, 2L, stats::var))
  if (!is.finite(total) || total <= 0) stop("Invalid total variance.")
  explained <- spectrum / total
  if (any(!is.finite(explained)) || sum(explained) > 1 + 1e-7) stop("Invalid projected explained variance.")
  prep <- prepared$preprocess
  prep$item_names <- selected
  prep$specs <- prep$specs[selected]
  prep$columns <- columns
  prep$varmap <- prep$varmap[columns]
  prep$levelmap <- prep$levelmap[columns]
  prep$center <- prep$center[columns]
  prep$scale <- prep$scale[columns]
  encoding <- representation_encoding_version(prep)
  list(scores = scores, pc_scores_2d = scores[, 1:2, drop = FALSE], loadings = loadings,
       component_center = center, spectrum = spectrum, explained_variance_ratio = explained,
       total_variance = total, robust_eigenvalues = robust_eigenvalues, model_eigenvalues = model_eigenvalues,
       robust_configuration = robust_configuration,
       preprocess = prep, selected_items = selected, weights = item_weights, encoded_weights = w_enc,
       rank = k, rank_limited = k < as.integer(rank), decomp_method = method, encoding_version = encoding, input_encoding = encoding,
       variance_definition = "empirical_projected_variance")
}

apply_representation <- function(fit, X_raw) {
  encoded <- representation_encode(X_raw, fit$preprocess)
  Z <- sweep(sweep(encoded, 2L, fit$preprocess$center, "-"), 2L, fit$preprocess$scale, "/")
  Z <- sweep(Z, 2L, sqrt(fit$encoded_weights), "*")
  scores <- sweep(Z, 2L, fit$component_center, "-") %*% fit$loadings
  rownames(scores) <- rownames(X_raw)
  colnames(scores) <- colnames(fit$loadings)
  scores
}
