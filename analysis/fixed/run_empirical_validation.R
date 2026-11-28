empirical_arguments <- function(args) {
  approved <- "--execute-approved" %in% args
  reduced <- "--allow-reduced-workers" %in% args
  args <- args[!args %in% c("--execute-approved", "--allow-reduced-workers")]
  if (!approved) stop("Explicit user approval is required before launching R.")
  if (length(args) < 6L || length(args) %% 2L) {
    stop("Use --mode smoke|production --workers N --out DIRECTORY [--calibration-policy fixed|resampled].")
  }
  options <- stats::setNames(args[seq.int(2L, length(args), 2L)], args[seq.int(1L, length(args), 2L)])
  required <- c("--mode", "--workers", "--out")
  if (anyDuplicated(names(options)) || !all(required %in% names(options)) ||
      any(!names(options) %in% c(required, "--calibration-policy"))) stop("Unknown, missing or repeated option.")
  policy <- if ("--calibration-policy" %in% names(options)) options[["--calibration-policy"]] else "resampled"
  if (!options[["--mode"]] %in% c("smoke", "production") ||
      !grepl("^[1-9][0-9]*$", options[["--workers"]]) || !nzchar(options[["--out"]]) ||
      !policy %in% c("fixed", "resampled")) stop("Invalid options.")
  list(mode = options[["--mode"]], workers = as.integer(options[["--workers"]]),
       output = options[["--out"]], allow_reduced = reduced, calibration_policy = policy)
}

empirical_core <- function(root) {
  core <- new.env(parent = globalenv())
  sources <- c("runtime_resources.R", "gower_optimizer_core.R", "representation_core.R",
               "revised_study_core.R", "reconstruction_selector.R", "run_simulation_pilot.R")
  for (file in sources) source(file.path(root, "tools", file), local = core)
  core
}

empirical_worker <- function(root) {
  empirical_core(root)$configure_worker_threads()
}

empirical_data <- function(paths, smoke, core) {
  if (smoke) {
    items <- sprintf("I%02d", seq_len(64L))
    partition <- rep(c("train", "validation", "test"), c(240L, 100L, 100L))
    ids <- sprintf("smoke-%03d", seq_along(partition))
    key <- data.frame(item_id = items, scale_name = rep(LETTERS[1:16], each = 4L),
                      keyed_sign = rep(c(1L, 1L, -1L, -1L), 16L))
    X <- core$study_with_seed(20261112L, function() {
      common <- stats::rnorm(length(ids))
      latent <- matrix(stats::rnorm(length(ids) * 16L), ncol = 16L)
      errors <- matrix(stats::rnorm(length(ids) * length(items)), ncol = length(items))
      scores <- sweep(latent[, rep(seq_len(16L), each = 4L)] + common, 2L, key$keyed_sign, "*") + errors
      X <- matrix(findInterval(scores, c(-1.2, -.4, .4, 1.2)) + 1L, ncol = length(items),
                  dimnames = list(ids, items))
      X[partition == "train" & X[, 1L] <= 2L, 1L] <- 3L
      X[1:2, 1L] <- 1:2
      X
    })
  } else {
    manifest <- readRDS(paths[["design"]])
    if (!identical(manifest$validation_scope, "internal_partition_of_previously_explored_dataset") ||
        !identical(manifest$test_evaluation_started, FALSE)) stop("Unexpected design manifest.")
    expected <- manifest$signature$hashes
    expected <- expected[basename(names(expected)) == basename(paths[["data"]])]
    if (!identical(unname(expected), unname(tools::md5sum(paths[["data"]])))) {
      stop("The archived data do not match the saved partition design.")
    }
    raw <- utils::read.csv2(paths[["data"]], check.names = FALSE, stringsAsFactors = FALSE,
                           colClasses = c("character", rep("numeric", 163L)))
    if (names(raw)[1L] != "participant_id" || ncol(raw) != 164L || nrow(raw) != 35381L) {
      stop("Unexpected complete-case archive.")
    }
    X <- as.matrix(raw[-1L])
    rownames(X) <- raw$participant_id
    ids <- rownames(X)
    assignment <- manifest$partition$assignment
    if (anyDuplicated(assignment$participant_id) || !setequal(ids, assignment$participant_id) ||
        anyNA(assignment$profile_group) ||
        any(vapply(split(assignment$partition, assignment$profile_group), function(x) length(unique(x)) != 1L, logical(1L)))) {
      stop("Invalid participant partition or a profile group spans partitions.")
    }
    partition <- as.character(assignment$partition[match(ids, assignment$participant_id)])
    key <- manifest$item_key[c("item_id", "scale_name", "keyed_sign")]
  }
  X <- core$study_response_matrix(X, minimum_rows = 3L)
  if (anyNA(ids) || any(!nzchar(ids)) || anyNA(partition) ||
      !setequal(partition, c("train", "validation", "test")) ||
      anyDuplicated(key$item_id) || !setequal(key$item_id, colnames(X)) ||
      length(unique(key$scale_name)) != 16L || anyNA(key) || any(!key$keyed_sign %in% c(-1L, 1L))) {
    stop("Invalid data, scale key or participant split.")
  }
  key <- key[match(colnames(X), key$item_id), , drop = FALSE]
  splits <- c("train", "validation", "test")
  responses <- stats::setNames(lapply(splits, function(split) X[partition == split, , drop = FALSE]), splits)
  scale_key <- split(key, key$scale_name)
  scores <- lapply(responses, function(M) {
    values <- vapply(scale_key, function(spec) {
      answers <- M[, spec$item_id, drop = FALSE]
      negative <- spec$keyed_sign == -1L
      answers[, negative] <- 6 - answers[, negative, drop = FALSE]
      rowMeans(answers)
    }, numeric(nrow(M)))
    rownames(values) <- rownames(M)
    values
  })
  list(responses = responses, scores = scores, key = key)
}

empirical_category_map <- function(train, minimum_proportion) {
  proportions <- vapply(seq_len(ncol(train)), function(j) tabulate(train[, j], nbins = 5L) / nrow(train), numeric(5L))
  mapped <- vapply(seq_len(ncol(train)), function(j) {
    answer <- seq_len(5L)
    rare <- which(proportions[, j] < minimum_proportion)
    if (length(rare)) answer[rare] <- rare[1L]
    answer
  }, integer(5L))
  dimnames(mapped) <- dimnames(proportions) <- list(as.character(1:5), colnames(train))
  list(mapped = mapped, proportions = proportions)
}

empirical_map_categories <- function(X, mapped) {
  M <- X
  for (j in seq_len(ncol(X))) M[, j] <- mapped[X[, j], colnames(X)[j]]
  M
}

empirical_checkpoint <- function(path, signature, compute, core) {
  if (file.exists(path)) {
    checkpoint <- readRDS(path)
    if (!identical(checkpoint$signature, signature)) stop("Checkpoint signature mismatch: ", path)
    return(checkpoint$value)
  }
  value <- compute()
  core$.simulation_pilot_atomic_rds(list(signature = signature, value = value), path)
  value
}

empirical_arms <- function(selection, reconstruction, key, random_draws, seed, core) {
  items <- names(selection$mean_weights)
  selected <- selection$selected_items
  uniform <- stats::setNames(rep(1, length(items)), items)
  arm <- function(name, chosen, weights = uniform, scheme = NA_character_, draw = NA_integer_) {
    list(name = name, items = sort(chosen, method = "radix"), weights = weights,
         random_scheme = scheme, random_draw = draw)
  }
  quota <- table(key$scale_name[match(selected, key$item_id)])
  random <- core$study_with_seed(seed, function() lapply(seq_len(random_draws), function(draw) {
    simple <- items[sample.int(length(items), length(selected))]
    stratified <- unlist(lapply(names(quota), function(scale) {
      pool <- key$item_id[key$scale_name == scale & key$item_id %in% items]
      pool[sample.int(length(pool), quota[[scale]])]
    }), use.names = FALSE)
    list(arm(sprintf("random_unrestricted_%03d", draw), simple, scheme = "unrestricted", draw = draw),
         arm(sprintf("random_domain_matched_%03d", draw), stratified, scheme = "domain_matched", draw = draw))
  }))
  c(list(arm("all_uniform", items), arm("all_mean_weights", items, selection$mean_weights),
         arm("selected_uniform", selected), arm("selected_mean_weights", selected, selection$mean_weights),
         arm("selected_consensus_weights", selected, selection$consensus_weights),
         arm("reconstruction_uniform", reconstruction$selected_items)), unlist(random, recursive = FALSE))
}

empirical_neighbours <- function(distance, k) {
  values <- as.matrix(distance)
  ids <- rownames(values)
  diag(values) <- Inf
  neighbours <- lapply(seq_len(nrow(values)), function(i) {
    row <- values[i, ]
    ordered <- order(row, ids, method = "radix")
    nearest <- ordered[seq_len(k)]
    boundary <- row[nearest[k]]
    tied <- row[ordered[k + 1L]] == boundary
    if (!tied) return(list(nearest = nearest, eligible = nearest, probability = rep(1, k), tied = FALSE))
    closer <- which(row < boundary)
    equal <- which(row == boundary)
    probability <- c(rep(1, length(closer)), rep((k - length(closer)) / length(equal), length(equal)))
    list(nearest = nearest, eligible = c(closer, equal), probability = probability, tied = TRUE)
  })
  list(rows = neighbours, boundary_tie_fraction = mean(vapply(neighbours, `[[`, logical(1L), "tied")))
}

empirical_geometry <- function(distance, k) {
  list(ranks = rank(as.numeric(distance), ties.method = "average"), neighbours = empirical_neighbours(distance, k),
       n = attr(distance, "Size"))
}

empirical_compare_geometry <- function(scores, references, k) {
  observed <- empirical_geometry(stats::dist(scores), k)
  do.call(rbind, lapply(names(references), function(name) {
    ref <- references[[name]]
    overlap <- vapply(seq_len(observed$n), function(i) {
      sum(observed$neighbours$rows[[i]]$nearest %in% ref$neighbours$rows[[i]]$nearest) / k
    }, numeric(1L))
    expected_overlap <- vapply(seq_len(observed$n), function(i) {
      map <- observed$neighbours$rows[[i]]
      reference <- ref$neighbours$rows[[i]]
      indices <- match(map$eligible, reference$eligible)
      shared <- !is.na(indices)
      sum(map$probability[shared] * reference$probability[indices[shared]]) / k
    }, numeric(1L))
    data.frame(reference = name, panel_n = ref$n, n_pairs = length(ref$ranks), neighbours = k,
      distance_spearman = stats::cor(observed$ranks, ref$ranks),
      mean_neighbour_overlap = mean(overlap),
      expected_neighbour_overlap = mean(expected_overlap),
      map_boundary_tie_fraction = observed$neighbours$boundary_tie_fraction,
      reference_boundary_tie_fraction = ref$neighbours$boundary_tie_fraction)
  }))
}

empirical_evaluate <- function(method, context, core) {
  fit <- core$fit_representation(prepared = context$prepared, selected_items = method$items,
                                 item_weights = method$weights, rank = max(context$dimensions))
  if (!setequal(fit$selected_items, method$items) || fit$rank < max(context$dimensions)) {
    stop("The fitted representation changed the item budget or did not achieve the requested rank.")
  }
  predictors <- c(list(train = fit$scores), lapply(context$responses[-1L], function(M) {
    core$apply_representation(fit, M)
  }))
  keep_model <- is.na(method$random_draw)
  metric <- function(scores, Y, type) {
    readout <- core$study_fit_readout(scores$train, Y$train, scores$validation, Y$validation)
    evaluation <- core$study_prediction_metrics(core$study_predict_readout(readout, scores$test), Y$test, readout$target_mean)
    list(metrics = data.frame(target_type = type, penalty = readout$penalty, evaluation),
         model = if (keep_model) readout[c("coefficients", "center", "scale", "target_mean", "penalty")] else NULL)
  }
  evaluations <- lapply(context$dimensions, function(d) {
    scores <- lapply(predictors, function(M) M[, seq_len(d), drop = FALSE])
    if (is.null(context$references)) {
      prediction <- list(scale_strict_loso = metric(scores, context$scale_scores, "scale_strict_loso"))
      geometry <- NULL
    } else {
      prediction <- list(scale_direct = metric(scores, context$scale_scores, "scale_direct"),
                         item_reconstruction = metric(scores, context$standardized, "item_reconstruction"))
      geometry <- data.frame(dimension = d,
        empirical_compare_geometry(scores$test[context$panel, , drop = FALSE], context$references, context$k_neighbours))
    }
    list(prediction = data.frame(dimension = d,
      training_variance_share = sum(fit$explained_variance_ratio[seq_len(d)]),
      do.call(rbind, lapply(prediction, `[[`, "metrics"))),
      readouts = lapply(prediction, `[[`, "model"), geometry = geometry)
  })
  coordinates <- if (keep_model && !is.null(context$references)) predictors$test[context$panel, , drop = FALSE] else NULL
  attach_method <- function(result) {
    if (is.null(result)) return(NULL)
    data.frame(arm = method$name, random_scheme = method$random_scheme, random_draw = method$random_draw,
               n_items = length(fit$selected_items), result)
  }
  list(prediction = attach_method(do.call(rbind, lapply(evaluations, `[[`, "prediction"))),
       geometry = attach_method(do.call(rbind, lapply(evaluations, `[[`, "geometry"))),
       coordinates = coordinates,
       models = if (keep_model) {
         fit[c("scores", "pc_scores_2d")] <- NULL
         list(representation = fit, readouts = stats::setNames(lapply(evaluations, `[[`, "readouts"), context$dimensions))
       } else NULL)
}

empirical_twonn <- function(methods, X, blocks, geometry, core) {
  rows <- lapply(blocks, function(indices) {
    values <- X[indices, , drop = FALSE]
    lapply(methods, function(method) {
      items <- method$items
      distance <- core$study_distance(values[, items, drop = FALSE], method$weights, geometry = geometry)
      sensitivity <- expand.grid(epsilon = c(1e-6, 1e-8, 1e-10), trim = c(.02, 0, .05),
                                 preserve_positive_ties = c(FALSE, TRUE))
      do.call(rbind, lapply(seq_len(nrow(sensitivity)), function(i) {
        settings <- sensitivity[i, , drop = FALSE]
        details <- do.call(core$study_twonn, c(list(D = distance, diagnostics = TRUE), as.list(settings)))
        data.frame(arm = method$name, n_items = length(items),
                   settings, as.data.frame(details[setdiff(names(details), names(settings))]))
      }))
    })
  })
  do.call(rbind, lapply(names(rows), function(block) {
    data.frame(block = block, do.call(rbind, rows[[block]]))
  }))
}

empirical_workflow <- function(task, cfg, input, root, signature) {
  core <- empirical_core(root)
  threads <- core$configure_worker_threads()
  work_dir <- file.path(cfg$output, "checkpoints", task$id)
  checkpoint <- function(name, fun) empirical_checkpoint(file.path(work_dir, paste0(name, ".rds")), signature, fun, core)
  checkpoint("workflow", function() {
    started <- proc.time()[["elapsed"]]
    message("Starting ", task$id)
    all_items <- colnames(input$responses$train)
    key <- input$key
    items <- if (is.na(task$scale)) all_items else setdiff(all_items, key$item_id[key$scale_name == task$scale])
    X <- lapply(input$responses, function(M) M[, items, drop = FALSE])
    Y <- if (is.na(task$scale)) input$scores else lapply(input$scores, function(M) M[, task$scale, drop = FALSE])
    category_map <- empirical_category_map(X$train, if (task$geometry == "nominal") .01 else 0)
    geometry_train <- empirical_map_categories(X$train, category_map$mapped)
    selection <- checkpoint("selection", function() {
      core$study_select(geometry_train, geometry = task$geometry, runs = cfg$selection_runs,
        calibration_n = cfg$calibration_n, seed = cfg$selection_seed,
        max_iter = cfg$max_iter, eval_per_iter = cfg$eval_per_iter, calibration_policy = cfg$calibration_policy,
        run_cache = function(i, compute) checkpoint(sprintf("search_%03d", i), compute),
        progress = function(i, total) message(task$id, " search ", i, "/", total))
    })
    if (!identical(selection$training_ids, rownames(X$train)) ||
        !setequal(names(selection$mean_weights), items)) stop("The selector used unexpected rows or columns.")
    prepared <- core$prepare_representation(X$train, cache_covariance = TRUE)
    if (!setequal(prepared$preprocess$item_names, items)) stop("A training item is constant or was dropped.")
    reconstruction <- checkpoint("reconstruction", function() {
      core$select_reconstruction_items(prepared$X_std, length(selection$selected_items),
        seed = cfg$reconstruction_seed, n_random_starts = cfg$reconstruction_random_starts,
        max_swaps = cfg$reconstruction_max_swaps)
    })
    arms <- empirical_arms(selection, reconstruction, key, cfg$random_draws, cfg$random_seed, core)
    refs <- standardized <- panel <- blocks <- NULL
    if (is.na(task$scale)) {
      panel <- core$study_with_seed(cfg$panel_seed, function() sort(sample.int(nrow(X$test), cfg$panel_n)))
      refs <- stats::setNames(lapply(c("ordinal", "nominal"), function(geometry) {
        empirical_geometry(core$study_distance(X$test[panel, , drop = FALSE], geometry = geometry), cfg$neighbours)
      }), c("raw_ordinal_all_items", "raw_nominal_all_items"))
      standardized <- lapply(X, function(M) {
        sweep(sweep(M, 2L, prepared$preprocess$center, "-"), 2L, prepared$preprocess$scale, "/")
      })
      blocks <- core$.simulation_pilot_blocks(rownames(X$test), cfg$calibration_n, core, cfg$blocks_seed)
    }
    context <- list(prepared = prepared, responses = X, scale_scores = Y, standardized = standardized,
                    references = refs, panel = panel, k_neighbours = cfg$neighbours, dimensions = cfg$dimensions)
    evaluation <- lapply(seq_along(arms), function(i) {
      method <- arms[[i]]
      if (i == 1L || i %% 25L == 0L || i == length(arms)) {
        message(task$id, " evaluating arm ", i, "/", length(arms))
      }
      checkpoint(method$name, function() empirical_evaluate(method, context, core))
    })
    bind <- function(name) do.call(rbind, lapply(evaluation, `[[`, name))
    add_task <- function(value) {
      if (is.null(value)) return(NULL)
      data.frame(workflow = task$id, selection_geometry = task$geometry, excluded_scale = task$scale,
                 calibration_policy = cfg$calibration_policy, value)
    }
    map_coordinates <- lapply(seq_along(evaluation), function(i) {
      M <- evaluation[[i]]$coordinates
      if (is.null(M)) return(NULL)
      data.frame(arm = arms[[i]]$name, participant_id = rownames(M), M)
    })
    twonn <- if (!is.null(blocks)) checkpoint("twonn_test", function() {
      test_geometry <- empirical_map_categories(X$test, category_map$mapped)
      empirical_twonn(arms[seq_len(6L)], test_geometry, blocks$indices, task$geometry, core)
    }) else NULL
    selected <- selection$selected_items
    list(prediction = add_task(bind("prediction")), geometry = add_task(bind("geometry")),
         coordinates = add_task(do.call(rbind, map_coordinates)), twonn = add_task(twonn),
         item_selection = add_task(data.frame(item_id = items, selected_twonn = items %in% selected,
           selected_reconstruction = items %in% reconstruction$selected_items,
           survival_frequency = unname(selection$survival_frequency[items]),
           mean_weight = unname(selection$mean_weights[items]), consensus_weight = unname(selection$consensus_weights[items]))),
         calibration = add_task(do.call(rbind, lapply(seq_along(selection$runs), function(i) {
           run <- selection$runs[[i]]
           data.frame(run = i, initial_twonn = run$history$ID[1L], final_twonn = run$final_ID,
                      calibration_n = length(run$calibration_ids), retained_items = length(run$retention$active),
                      sampling_seed = run$sampling_seed, search_seed = run$search_seed)
         }))),
         category_map = add_task(data.frame(item_id = rep(items, each = 5L), raw_category = rep(1:5, length(items)),
           training_proportion = as.vector(category_map$proportions), mapped_category = as.vector(category_map$mapped))),
         metadata = list(task = task, arms = arms, training_ids = rownames(X$train), validation_ids = rownames(X$validation),
           test_ids = rownames(X$test), panel_ids = rownames(X$test)[panel], twonn_blocks = blocks,
           worker = threads,
           selection_fallback = selection$fallback, selection_seconds = selection$elapsed_seconds,
           reconstruction_seconds = reconstruction$elapsed_seconds,
           workflow_seconds = proc.time()[["elapsed"]] - started))
  })
}

empirical_main <- function(args = commandArgs(trailingOnly = TRUE)) {
  cfg <- empirical_arguments(args)
  flag <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(flag) != 1L) stop("Use Rscript to launch this runner.")
  script <- normalizePath(sub("^--file=", "", flag), mustWork = TRUE)
  root <- dirname(dirname(script))
  core <- empirical_core(root)
  cfg$workers <- core$resolve_worker_count(cfg$workers, allow_reduced = cfg$allow_reduced)
  cfg$output <- normalizePath(cfg$output, mustWork = FALSE)
  dir.create(cfg$output, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(cfg$output)) stop("Cannot create output directory.")
  lock <- file.path(cfg$output, ".running")
  if (!dir.create(lock, showWarnings = FALSE)) stop("Output is locked. Check for an active process before resuming.")
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  writeLines(as.character(Sys.getpid()), file.path(lock, "pid"))
  smoke <- cfg$mode == "smoke"
  cfg <- c(cfg, list(
    dimensions = c(2L, 3L, 5L, 10L), selection_runs = if (smoke) 2L else 20L,
    calibration_n = if (smoke) 30L else 250L, max_iter = if (smoke) 2L else 1000L,
    eval_per_iter = if (smoke) 3L else 50L, reconstruction_random_starts = if (smoke) 1L else 19L,
    reconstruction_max_swaps = if (smoke) 2L else 1000L, random_draws = if (smoke) 2L else 100L,
    panel_n = if (smoke) 80L else 2000L, neighbours = 15L, selection_seed = 20261002L,
    reconstruction_seed = 20261003L, random_seed = 20261004L, panel_seed = 20261005L,
    blocks_seed = 20261006L))
  sources <- file.path(root, "tools", c("runtime_resources.R", "gower_optimizer_core.R", "representation_core.R",
    "revised_study_core.R", "twonn_core.R", "reconstruction_selector.R", "run_simulation_pilot.R"))
  paths <- if (smoke) character() else c(data = file.path(root, "artifacts_10052026", "data", "psychometric_matrix_without_missings.csv"),
    design = file.path(root, "out", "revised_16pf_design_20261006", "design_manifest.rds"))
  if (!all(file.exists(c(sources, paths)))) stop("Required input or source file missing.")
  threads <- core$configure_worker_threads()
  signature <- list(config = cfg[setdiff(names(cfg), c("workers", "allow_reduced", "output"))],
    hashes = tools::md5sum(c(script, sources, paths)), R_version = R.version.string, BLAS = sessionInfo()$BLAS)
  manifest_path <- file.path(cfg$output, "manifest.rds")
  if (file.exists(manifest_path)) {
    manifest <- readRDS(manifest_path)
    if (!identical(manifest$signature, signature)) stop("Output belongs to different inputs, settings or code.")
    if (identical(manifest$status, "complete")) stop("This run is already complete.")
  } else if (length(setdiff(list.files(cfg$output, all.files = TRUE, no.. = TRUE), ".running"))) {
    stop("Choose an empty output directory.")
  }
  status <- function(state, failure = NULL) {
    core$.simulation_pilot_atomic_rds(list(status = state, signature = signature, config = cfg,
      coordinator = threads, failure = failure, updated_at = Sys.time(),
      validation_scope = if (smoke) "synthetic_smoke_excluded" else "internal_split_previously_explored_cohort"),
      manifest_path)
  }
  status("running")
  result <- tryCatch({
    input <- empirical_data(paths, smoke, core)
    tasks <- c(list(list(id = "full_nominal", geometry = "nominal", scale = NA_character_),
                    list(id = "full_ordinal", geometry = "ordinal", scale = NA_character_)),
      lapply(sort(names(split(input$key$item_id, input$key$scale_name)), method = "radix"), function(scale) {
        list(id = paste0("loso_", match(scale, colnames(input$scores$train))), geometry = "nominal", scale = scale)
      }))
    cluster <- parallel::makePSOCKcluster(cfg$workers, outfile = file.path(cfg$output, "workers.log"),
                                         rscript_args = "--vanilla")
    on.exit(if (!is.null(cluster)) try(parallel::stopCluster(cluster), silent = TRUE), add = TRUE, after = FALSE)
    parallel::clusterExport(cluster,
      c("empirical_core", "empirical_category_map", "empirical_map_categories", "empirical_checkpoint",
        "empirical_arms", "empirical_neighbours", "empirical_geometry", "empirical_compare_geometry",
        "empirical_evaluate", "empirical_twonn", "empirical_workflow"), envir = environment(empirical_main))
    worker_threads <- parallel::clusterCall(cluster, empirical_worker, root)
    worker_pids <- vapply(worker_threads, `[[`, integer(1L), "pid")
    if (length(unique(worker_pids)) != cfg$workers || any(worker_pids == Sys.getpid())) {
      stop("The requested worker count was not provisioned.")
    }
    core$.simulation_pilot_atomic_rds(worker_threads, file.path(cfg$output, "worker_configuration.rds"))
    stop_workers <- function(error) {
      tools::pskill(worker_pids)
      stop(error)
    }
    completed <- tryCatch(parallel::parLapplyLB(cluster, tasks, empirical_workflow,
      cfg = cfg, input = input, root = root, signature = signature, chunk.size = 1L),
      error = stop_workers, interrupt = stop_workers)
    parallel::stopCluster(cluster)
    cluster <- NULL
    for (name in setdiff(names(completed[[1L]]), "metadata")) {
      rows <- do.call(rbind, lapply(completed, `[[`, name))
      if (!is.null(rows)) core$.simulation_pilot_atomic_csv(rows, file.path(cfg$output, paste0(name, ".csv")))
    }
    core$.simulation_pilot_atomic_rds(lapply(completed, `[[`, "metadata"), file.path(cfg$output, "workflows.rds"))
    if (!identical(signature$hashes, tools::md5sum(names(signature$hashes)))) stop("Inputs or code changed during execution.")
    status("complete")
    invisible(cfg$output)
  }, error = function(error) {
    status("failed", conditionMessage(error))
    stop(error)
  })
  result
}

if (sys.nframe() == 0L) empirical_main()
