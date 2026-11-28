reconstruction_input <- function(Z, varmap = attr(Z, "varmap")) {
  if (!is.matrix(Z) || !is.numeric(Z) || nrow(Z) < 2L || !ncol(Z) || any(!is.finite(Z))) {
    stop("Z must be a finite numeric training matrix with at least two rows.")
  }
  columns <- colnames(Z)
  if (is.null(columns) || anyNA(columns) || any(!nzchar(columns)) || anyDuplicated(columns)) {
    stop("Z must have unique, nonempty column IDs.")
  }
  if (is.null(varmap)) varmap <- stats::setNames(columns, columns)
  if (!is.null(names(varmap))) {
    if (anyDuplicated(names(varmap)) || !setequal(names(varmap), columns)) stop("Named varmap must identify every column exactly once.")
    varmap <- varmap[columns]
  }
  if (length(varmap) != ncol(Z) || anyNA(varmap) || any(!nzchar(as.character(varmap)))) {
    stop("varmap must assign one nonempty item ID to every column.")
  }
  varmap <- stats::setNames(as.character(varmap), columns)
  order_columns <- order(columns, method = "radix")
  Z <- Z[, order_columns, drop = FALSE]
  varmap <- varmap[order_columns]
  if (sum(Z * Z) <= 0) stop("Z must have positive total squared norm.")
  list(Z = Z, varmap = varmap, items = sort(unique(unname(varmap)), method = "radix"))
}

reconstruction_projection_error <- function(Z, selected_items, varmap = attr(Z, "varmap"),
                                            rank_tolerance = 1e-10) {
  input <- reconstruction_input(Z, varmap)
  if (anyDuplicated(selected_items) || any(!selected_items %in% input$items)) stop("Unknown or duplicate selected item IDs.")
  if (length(rank_tolerance) != 1L || !is.finite(rank_tolerance) || rank_tolerance <= 0 || rank_tolerance >= 1) {
    stop("rank_tolerance must lie strictly between zero and one.")
  }
  Z <- input$Z
  columns <- which(input$varmap %in% selected_items)
  if (!length(columns)) return(1)
  decomposition <- svd(Z[, columns, drop = FALSE], nu = min(nrow(Z), length(columns)), nv = 0L)
  keep <- decomposition$d > rank_tolerance * max(decomposition$d)
  if (!any(keep)) return(1)
  Q <- decomposition$u[, keep, drop = FALSE]
  sum((Z - Q %*% crossprod(Q, Z))^2) / sum(Z * Z)
}

# Z and its column-to-item map must be constructed using training data only.
select_reconstruction_items <- function(Z, k, varmap = attr(Z, "varmap"), seed = 42L,
                                        n_random_starts = 19L, max_swaps = 1000L,
                                        improvement_tolerance = 1e-8, rank_tolerance = 1e-10,
                                        verification_tolerance = 1e-7, tie_tolerance = 1e-12) {
  input <- reconstruction_input(Z, varmap)
  Z <- input$Z
  varmap <- input$varmap
  items <- input$items
  integer_scalar <- function(x, lower, upper = .Machine$integer.max) {
    length(x) == 1L && is.finite(x) && x == floor(x) && x >= lower && x <= upper
  }
  if (!integer_scalar(k, 1L, length(items))) stop("k must be an integer between one and the number of items.")
  if (!integer_scalar(n_random_starts, 0L)) stop("n_random_starts must be a nonnegative integer.")
  if (!integer_scalar(max_swaps, 0L, 1000L)) stop("max_swaps must be an integer between zero and 1000.")
  if (!integer_scalar(seed, 0L)) stop("seed must be a nonnegative integer.")
  tolerances <- c(improvement_tolerance, rank_tolerance, verification_tolerance, tie_tolerance)
  if (length(tolerances) != 4L || any(!is.finite(tolerances)) || any(tolerances <= 0) ||
      rank_tolerance >= 1 || tie_tolerance >= improvement_tolerance) stop("Invalid numerical tolerances.")
  k <- as.integer(k)
  n_random_starts <- as.integer(n_random_starts)
  max_swaps <- as.integer(max_swaps)
  started <- proc.time()[["elapsed"]]
  old_kind <- RNGkind()
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(as.integer(seed))

  G <- crossprod(Z)
  total <- sum(diag(G))
  blocks <- stats::setNames(lapply(items, function(item) which(varmap == item)), items)
  basis_blocks <- lapply(blocks, function(columns) {
    decomposition <- qr(Z[, columns, drop = FALSE], tol = rank_tolerance, LAPACK = FALSE)
    if (!decomposition$rank) return(integer())
    sort(columns[decomposition$pivot[seq_len(decomposition$rank)]])
  })
  evaluations <- 0L
  svd_fallbacks <- 0L
  canonical <- function(S) items[items %in% S]
  columns_for <- function(S) sort(as.integer(unlist(basis_blocks[S], use.names = FALSE)))
  valid_error <- function(error) {
    if (!is.finite(error) || error < -verification_tolerance || error > 1 + verification_tolerance) {
      stop("Numerically invalid reconstruction error; inspect matrix conditioning.")
    }
    min(1, max(0, error))
  }
  stable_chol <- function(A, scale) {
    if (!ncol(A)) return(NULL)
    factor <- tryCatch(chol(A), error = function(e) NULL)
    threshold <- max(rank_tolerance^2, 64 * .Machine$double.eps * ncol(A))
    if (is.null(factor) || rcond(A) <= threshold || min(diag(factor)^2) <= threshold * scale) return(NULL)
    factor
  }
  state <- function(S) {
    evaluations <<- evaluations + 1L
    S <- canonical(S)
    columns <- columns_for(S)
    if (!length(columns)) return(list(items = S, columns = columns, residual = G, inverse = NULL, error = 1, rank = 0L))
    A <- G[columns, columns, drop = FALSE]
    factor <- stable_chol(A, max(diag(A)))
    inverse <- NULL
    if (!is.null(factor)) {
      inverse <- chol2inv(factor)
      C <- backsolve(factor, G[columns, , drop = FALSE], transpose = TRUE)
      residual <- G - crossprod(C)
      rank <- length(columns)
    } else {
      svd_fallbacks <<- svd_fallbacks + 1L
      decomposition <- svd(Z[, columns, drop = FALSE], nu = min(nrow(Z), length(columns)), nv = 0L)
      keep <- decomposition$d > rank_tolerance * max(decomposition$d)
      rank <- sum(keep)
      C <- crossprod(decomposition$u[, keep, drop = FALSE], Z)
      residual <- G - crossprod(C)
    }
    residual <- (residual + t(residual)) / 2
    list(items = S, columns = columns, residual = residual, inverse = inverse,
         error = valid_error(sum(diag(residual)) / total), rank = rank)
  }
  remove_item <- function(current, item) {
    S <- setdiff(current$items, item)
    positions <- which(current$columns %in% basis_blocks[[item]])
    if (!length(positions)) return(list(items = S, residual = current$residual, error = current$error))
    if (is.null(current$inverse)) return(state(S))
    K <- current$inverse[positions, positions, drop = FALSE]
    V <- G[, current$columns, drop = FALSE] %*% current$inverse[, positions, drop = FALSE]
    factor <- stable_chol(K, max(diag(K)))
    if (is.null(factor)) return(state(S))
    C <- backsolve(factor, t(V), transpose = TRUE)
    residual <- current$residual + crossprod(C)
    list(items = S, residual = residual, error = valid_error(sum(diag(residual)) / total))
  }
  addition_error <- function(current, item) {
    evaluations <<- evaluations + 1L
    columns <- basis_blocks[[item]]
    if (!length(columns)) return(current$error)
    R <- current$residual
    factor <- stable_chol(R[columns, columns, drop = FALSE], max(diag(G)[columns]))
    if (is.null(factor)) return(state(c(current$items, item))$error)
    C <- backsolve(factor, R[columns, , drop = FALSE], transpose = TRUE)
    valid_error(current$error - sum(C * C) / total)
  }
  log_row <- function(start, phase, step, S, error, added = NA_character_, removed = NA_character_) {
    row <- data.frame(start = start, phase = phase, step = step, added_item = added,
                      removed_item = removed, error = error, stringsAsFactors = FALSE)
    row$selected_items <- I(list(canonical(S)))
    row
  }
  lexicographically_before <- function(a, b) {
    unequal <- which(a != b)
    length(unequal) && match(a[unequal[[1L]]], items) < match(b[unequal[[1L]]], items)
  }

  random_initial <- lapply(seq_len(n_random_starts), function(i) canonical(items[sample.int(length(items), k)]))
  summaries <- logs <- vector("list", n_random_starts + 1L)
  best <- NULL
  for (start in seq_len(n_random_starts + 1L)) {
    start_time <- proc.time()[["elapsed"]]
    start_evaluations <- evaluations
    start_fallbacks <- svd_fallbacks
    log <- list()
    if (start == 1L) {
      current <- state(character())
      log[[1L]] <- log_row(start, "forward", 0L, current$items, current$error)
      for (step in seq_len(k)) {
        candidate_best <- Inf
        chosen <- NULL
        for (item in setdiff(items, current$items)) {
          error <- addition_error(current, item)
          if (error < candidate_best - tie_tolerance) {
            candidate_best <- error
            chosen <- item
          }
        }
        previous <- current$error
        current <- state(c(current$items, chosen))
        if (current$error > previous + verification_tolerance || abs(current$error - candidate_best) > verification_tolerance) {
          stop("Forward reconstruction criterion failed its numerical consistency check.")
        }
        log[[length(log) + 1L]] <- log_row(start, "forward", step, current$items, current$error, added = chosen)
      }
      kind <- "forward"
    } else {
      current <- state(random_initial[[start - 1L]])
      kind <- "random"
    }
    initial_items <- current$items
    initial_error <- current$error
    log[[length(log) + 1L]] <- log_row(start, "swap", 0L, current$items, current$error)
    accepted <- 0L
    converged <- length(current$items) == length(items)
    while (!converged && accepted < max_swaps) {
      candidate_best <- current$error
      chosen_add <- chosen_remove <- NULL
      chosen_set <- current$items
      excluded <- setdiff(items, current$items)
      for (removed in current$items) {
        reduced <- remove_item(current, removed)
        for (added in excluded) {
          error <- addition_error(reduced, added)
          S <- canonical(c(reduced$items, added))
          if (error < candidate_best - tie_tolerance ||
              (abs(error - candidate_best) <= tie_tolerance && lexicographically_before(S, chosen_set))) {
            candidate_best <- error
            chosen_add <- added
            chosen_remove <- removed
            chosen_set <- S
          }
        }
      }
      if (current$error - candidate_best <= improvement_tolerance) {
        converged <- TRUE
        break
      }
      updated <- state(chosen_set)
      if (abs(updated$error - candidate_best) > verification_tolerance ||
          current$error - updated$error <= improvement_tolerance) {
        stop("Swap reconstruction criterion failed its numerical consistency check.")
      }
      current <- updated
      accepted <- accepted + 1L
      log[[length(log) + 1L]] <- log_row(start, "swap", accepted, current$items, current$error, chosen_add, chosen_remove)
    }
    direct <- reconstruction_projection_error(Z, current$items, varmap, rank_tolerance)
    discrepancy <- abs(direct - current$error)
    if (discrepancy > verification_tolerance) stop("Gram criterion disagrees with direct training-data SVD projection.")
    summary <- data.frame(start = start, initialisation = kind, initial_error = initial_error,
                          error = current$error, direct_error = direct, rank = current$rank,
                          accepted_swaps = accepted, converged = converged,
                          termination = if (converged) "local_optimum" else "swap_limit",
                          objective_evaluations = evaluations - start_evaluations,
                          svd_fallbacks = svd_fallbacks - start_fallbacks,
                          verification_difference = discrepancy,
                          elapsed_seconds = proc.time()[["elapsed"]] - start_time,
                          stringsAsFactors = FALSE)
    summary$initial_items <- I(list(initial_items))
    summary$selected_items <- I(list(current$items))
    summaries[[start]] <- summary
    logs[[start]] <- do.call(rbind, log)
    if (is.null(best) || direct < best$direct_error - tie_tolerance ||
        (abs(direct - best$direct_error) <= tie_tolerance && lexicographically_before(current$items, best$items))) {
      best <- list(start = start, items = current$items, error = current$error, direct_error = direct, rank = current$rank)
    }
  }
  list(selected_items = best$items, selected_columns = names(varmap)[varmap %in% best$items],
       criterion = best$error, direct_criterion = best$direct_error, rank = best$rank,
       best_start = best$start, starts = do.call(rbind, summaries), selection_log = do.call(rbind, logs),
       k = k, varmap = varmap, total_squared_norm = total,
       settings = list(seed = as.integer(seed), n_random_starts = n_random_starts, max_swaps = max_swaps,
                       improvement_tolerance = improvement_tolerance, rank_tolerance = rank_tolerance,
                       verification_tolerance = verification_tolerance, tie_tolerance = tie_tolerance,
                       rng_kind = c("Mersenne-Twister", "Inversion", "Rejection")),
       training_dimensions = dim(Z), objective_evaluations = evaluations, svd_fallbacks = svd_fallbacks,
       elapsed_seconds = proc.time()[["elapsed"]] - started,
       criterion_definition = "||Z - P(Z_S) Z||_F^2 / ||Z||_F^2")
}
