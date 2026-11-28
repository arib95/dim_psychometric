.simulation_pilot_script <- local({
  from_source <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (is.null(from_source)) {
    argument <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
    from_source <- if (length(argument)) sub("^--file=", "", argument[[1L]]) else "tools/run_simulation_pilot.R"
  }
  normalizePath(from_source, mustWork = FALSE)
})

simulation_pilot_config <- function(mode = c("validation", "pilot", "smoke", "benchmark", "focused"),
                                    scenario = "S6", replicate = 1L,
                                    calibration_n = NULL, output_dir = NULL, protocol_path = NULL,
                                    root_dir = dirname(dirname(.simulation_pilot_script))) {
  mode <- match.arg(mode)
  scenarios <- c("N0", paste0("S", 1:6))
  if (length(scenario) != 1L || !scenario %in% scenarios) stop("Unknown simulation scenario.")
  if (length(replicate) != 1L || !is.finite(replicate) || replicate != floor(replicate) || replicate < 1 || replicate > 10000) {
    stop("replicate must be an integer from 1 to 10000.")
  }
  batch <- mode %in% c("smoke", "benchmark", "focused")
  small <- mode %in% c("validation", "smoke")
  if (is.null(calibration_n)) calibration_n <- if (small) 30L else 250L
  allowed <- if (small) 30L else if (batch) 250L else c(250L, 1000L)
  if (length(calibration_n) != 1L || !calibration_n %in% allowed) stop("Invalid calibration size for this mode.")
  root_dir <- normalizePath(root_dir, mustWork = TRUE)
  if (is.null(output_dir)) output_dir <- file.path(root_dir, "out", sprintf(
    "simulation_v2_%s_%s_rep%04d_cal%04d", mode, scenario, replicate, calibration_n))
  seed_offset <- switch(mode, smoke = 10000000L, benchmark = 20000000L, focused = 30000000L, 0L)
  base_seed <- 20261005L + seed_offset + match(scenario, scenarios) * 1000000L + as.integer(replicate) * 20L
  list(schema = if (batch) "simulation_focused_v1" else "simulation_pilot_v2",
       mode = mode, scenario = scenario, replicate = as.integer(replicate),
       root_dir = root_dir, output_dir = normalizePath(output_dir, mustWork = FALSE),
       protocol_path = if (is.null(protocol_path)) NA_character_ else normalizePath(protocol_path, mustWork = TRUE),
       sample_sizes = if (small) c(train = 80L, validation = 40L, test = 60L) else c(train = 2000L, validation = 1000L, test = 2000L),
       calibration_n = as.integer(calibration_n), selection_runs = if (small) 2L else 20L,
       max_iter = if (small) 3L else 1000L, eval_per_iter = if (small) 3L else 50L,
       reconstruction_random_starts = if (small) 2L else 19L, reconstruction_max_swaps = if (small) 5L else 1000L,
       random_subsets_per_scheme = if (small || batch) 2L else 100L,
       seeds = stats::setNames(base_seed + 1:6, c("generation", "selection", "reconstruction", "random_subsets", "panel", "test_blocks")),
       geometry = if (batch) "nominal" else "ordinal", encoding = "ordinal",
       dimensions = c(2L, 3L, 5L, 10L),
       blas_threads = 1L, omp_threads = 1L,
       maximum_panel_n = if (batch) 500L else 2000L, neighbours = 15L, twonn_epsilon = c(1e-6, 1e-8, 1e-10),
       production = mode == "focused", excluded_from_production = mode != "focused",
       analysis_unit = "independently_generated_dataset")
}

.simulation_pilot_atomic_rds <- function(object, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  temporary <- tempfile(pattern = ".pending_", tmpdir = dirname(path))
  on.exit(unlink(temporary), add = TRUE)
  saveRDS(object, temporary)
  if (!file.rename(temporary, path)) stop("Cannot write ", path)
  invisible(path)
}

.simulation_pilot_atomic_csv <- function(object, path) {
  temporary <- tempfile(pattern = ".pending_", tmpdir = dirname(path))
  on.exit(unlink(temporary), add = TRUE)
  if (endsWith(path, ".gz")) {
    output <- gzfile(temporary, open = "wt")
    tryCatch(utils::write.csv(object, output, row.names = FALSE, na = ""), finally = close(output))
  } else {
    utils::write.csv(object, temporary, row.names = FALSE, na = "")
  }
  if (!file.rename(temporary, path)) stop("Cannot write ", path)
  invisible(path)
}

.simulation_pilot_hash <- function(object) {
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  saveRDS(object, path, version = 3)
  unname(tools::md5sum(path))
}

.simulation_pilot_polynomial <- function(scores) {
  scores <- as.matrix(scores)
  squared <- scores^2
  colnames(squared) <- paste0("square_", colnames(scores))
  interactions <- lapply(seq_len(ncol(scores) - 1L), function(i) {
    columns <- (i + 1L):ncol(scores)
    values <- scores[, columns, drop = FALSE] * scores[, i]
    colnames(values) <- paste0("product_", colnames(scores)[i], "_", colnames(scores)[columns])
    values
  })
  answer <- do.call(cbind, c(list(scores, squared), interactions))
  rownames(answer) <- rownames(scores)
  answer
}

.simulation_pilot_neighbours <- function(distance, k) {
  M <- as.matrix(distance)
  ids <- rownames(M)
  if (is.null(ids) || anyDuplicated(ids)) stop("Neighbour comparisons require unique participant IDs.")
  diag(M) <- Inf
  k <- min(k, nrow(M) - 1L)
  t(vapply(seq_len(nrow(M)), function(i) order(M[i, ], ids, method = "radix")[seq_len(k)], integer(k)))
}

.simulation_pilot_blocks <- function(ids, calibration_n, core, seed, maximum_blocks = NULL) {
  ordered <- core$study_with_seed(seed, function() sample.int(length(ids)))
  blocks <- list()
  if (is.null(maximum_blocks) && length(ordered) >= 1000L) {
    blocks[["n1000_b01"]] <- ordered[1:1000]
    ordered <- ordered[-(1:1000)]
  }
  block_n <- if (!is.null(maximum_blocks) || length(ids) < 250L) calibration_n else 250L
  count <- length(ordered) %/% block_n
  if (!is.null(maximum_blocks)) count <- min(count, maximum_blocks)
  for (i in seq_len(count)) {
    blocks[[sprintf("n%04d_b%02d", block_n, i)]] <- ordered[(i - 1L) * block_n + seq_len(block_n)]
  }
  flat <- unlist(blocks, use.names = FALSE)
  if (anyDuplicated(flat)) stop("TwoNN test blocks overlap.")
  list(indices = blocks, participant_ids = lapply(blocks, function(x) ids[x]),
       requested_sizes = if (is.null(maximum_blocks)) unique(c(250L, 1000L, calibration_n)) else calibration_n,
       available_sizes = sort(unique(lengths(blocks))), unused_ids = setdiff(ids, ids[flat]),
       rule = if (is.null(maximum_blocks)) "one_1000_block_then_disjoint_250_blocks; calibration_sized_blocks_for_small_validation_only"
              else "disjoint_calibration_sized_blocks")
}

.simulation_pilot_random_summary <- function(metrics, requested) {
  random <- metrics[!is.na(metrics$random_draw), , drop = FALSE]
  if (!nrow(random)) return(data.frame())
  fields <- setdiff(names(random), c("arm", "random_draw", "value", "status"))
  key <- do.call(paste, c(lapply(random[fields], function(x) ifelse(is.na(x), "<NA>", x)), sep = "\034"))
  groups <- split(seq_len(nrow(random)), key)
  do.call(rbind, lapply(groups, function(rows) {
    result <- random[rows[1L], fields, drop = FALSE]
    values <- random$value[rows]
    finite <- values[is.finite(values)]
    result$subsets_requested <- requested
    result$subsets_recorded <- length(unique(random$random_draw[rows]))
    result$subsets_finite <- length(finite)
    result$value_mean <- if (length(finite)) mean(finite) else NA_real_
    result$value_median <- if (length(finite)) stats::median(finite) else NA_real_
    result$value_p025 <- if (length(finite)) unname(stats::quantile(finite, .025)) else NA_real_
    result$value_p975 <- if (length(finite)) unname(stats::quantile(finite, .975)) else NA_real_
    result$summary_unit <- "random_subsets_within_one_generated_dataset"
    result
  }))
}

run_simulation_pilot <- function(config) {
  required <- names(simulation_pilot_config())
  if (!is.list(config) || !all(required %in% names(config)) ||
      !config$mode %in% c("validation", "pilot", "smoke", "benchmark", "focused") ||
      !identical(config$production, config$mode == "focused") ||
      !identical(config$excluded_from_production, config$mode != "focused")) {
    stop("Use simulation_pilot_config() to configure the run.")
  }
  cfg <- config
  batch <- cfg$mode %in% c("smoke", "benchmark", "focused")
  runtime <- new.env(parent = baseenv())
  sys.source(file.path(cfg$root_dir, "tools/runtime_resources.R"), envir = runtime)
  runtime$configure_worker_threads(cfg$blas_threads, cfg$omp_threads)
  output <- cfg$output_dir
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  source_names <- c("simulation_generator.R", "representation_core.R", "gower_optimizer_core.R",
                    "revised_study_core.R", "reconstruction_selector.R", "twonn_core.R",
                    "runtime_resources.R", "run_simulation_pilot.R")
  sources <- stats::setNames(file.path(cfg$root_dir, "tools", source_names), source_names)
  protocol <- cfg$protocol_path
  paths <- if (is.na(protocol)) sources else c(sources, protocol = protocol)
  if (!all(file.exists(paths))) stop("Missing source code or the requested simulation protocol.")
  hashes <- tools::md5sum(paths)
  provenance <- list(config = cfg, source_hashes = hashes, R_version = R.version.string,
                     runtime = utils::sessionInfo(), protocol = protocol)
  fingerprint <- .simulation_pilot_hash(list(config = cfg, source_hashes = hashes, R_version = R.version.string))
  manifest_path <- file.path(output, "manifest.rds")
  if (file.exists(manifest_path)) {
    previous <- readRDS(manifest_path)
    if (!identical(previous$fingerprint, fingerprint)) stop("Existing output has different configuration or code; use a new output directory.")
  } else .simulation_pilot_atomic_rds(c(provenance, list(fingerprint = fingerprint)), manifest_path)
  complete_path <- file.path(output, "complete.rds")
  remove_batch_scratch <- function() {
    if (!batch) return(invisible(NULL))
    unlink(c(file.path(output, c("responses.rds", "truth.rds")),
      list.files(file.path(output, "checkpoints"),
        pattern = "^(pca_|evaluation_|07_common_distance_references[.]rds$)", full.names = TRUE)))
  }
  if (batch && file.exists(complete_path)) {
    previous <- readRDS(complete_path)
    if (!identical(previous$fingerprint, fingerprint) ||
        !identical(previous$metrics_md5, unname(tools::md5sum(previous$metrics_path)))) {
      stop("Completed simulation output does not match its recorded provenance.")
    }
    remove_batch_scratch()
    return(previous)
  }
  failure_path <- file.path(output, "failures.csv")
  failures <- if (file.exists(failure_path)) utils::read.csv(failure_path, stringsAsFactors = FALSE) else data.frame(
    phase = character(), arm = character(), dimension = integer(), message = character(), stringsAsFactors = FALSE)
  record_failure <- function(phase, arm, dimension, error) {
    failure <- data.frame(phase = phase, arm = arm, dimension = dimension, message = conditionMessage(error), stringsAsFactors = FALSE)
    failures <<- unique(rbind(failures, failure))
    .simulation_pilot_atomic_csv(failures, failure_path)
  }
  .simulation_pilot_atomic_csv(failures, failure_path)
  checkpoint <- function(phase, fun) {
    path <- file.path(output, "checkpoints", paste0(phase, ".rds"))
    if (file.exists(path)) {
      saved <- readRDS(path)
      if (!identical(saved$fingerprint, fingerprint)) stop("Checkpoint provenance mismatch: ", phase)
      return(saved$value)
    }
    start <- proc.time()[["elapsed"]]
    value <- fun()
    .simulation_pilot_atomic_rds(list(fingerprint = fingerprint, phase = phase, value = value,
      elapsed_seconds = proc.time()[["elapsed"]] - start, completed_at = format(Sys.time(), tz = "UTC", usetz = TRUE)), path)
    value
  }
  safe <- function(phase, arm, dimension = NA_integer_, fun) {
    tryCatch(fun(), error = function(e) {
      record_failure(phase, arm, dimension, e)
      if (batch) stop(e)
      NULL
    })
  }
  core <- new.env(parent = globalenv())
  for (file in sources[names(sources) != "run_simulation_pilot.R"]) sys.source(file, envir = core)
  start_time <- Sys.time()
  .simulation_pilot_atomic_rds(list(status = "running", started_at = start_time, fingerprint = fingerprint), file.path(output, "status.rds"))

  main <- function() {
    generation <- checkpoint("01_generation", function() {
      generated <- core$generate_simulation(cfg$scenario, cfg$seeds[["generation"]],
        n_train = cfg$sample_sizes[["train"]], n_validation = cfg$sample_sizes[["validation"]], n_test = cfg$sample_sizes[["test"]])
      .simulation_pilot_atomic_rds(generated$responses, file.path(output, "responses.rds"))
      .simulation_pilot_atomic_rds(generated$truth, file.path(output, "truth.rds"))
      list(metadata = generated$metadata, data_hashes = tools::md5sum(file.path(output, c("responses.rds", "truth.rds"))))
    })
    if (!identical(unname(tools::md5sum(names(generation$data_hashes))), unname(generation$data_hashes))) stop("Generated data files no longer match their hashes.")
    responses <- readRDS(file.path(output, "responses.rds"))
    X <- lapply(responses, core$study_response_matrix)
    all_ids <- unlist(lapply(X, rownames), use.names = FALSE)
    if (anyDuplicated(all_ids)) stop("Generated participant partitions overlap.")
    standardization <- checkpoint("02_training_standardization", function() {
      center <- colMeans(X$train)
      sds <- apply(X$train, 2L, stats::sd)
      scale <- sds
      scale[!is.finite(scale) | scale <= 1e-12] <- 1
      list(center = center, scale = scale, original_scale = sds,
        constant_items = names(sds)[sds <= 1e-12], constant_scale_policy = "unit_scale_with_training_mean_retained",
        training_ids = rownames(X$train))
    })
    standardized <- lapply(X, function(M) sweep(sweep(M, 2L, standardization$center, "-"), 2L, standardization$scale, "/"))
    selection <- checkpoint("03_twonn_selection", function() {
      core$study_select(X$train, geometry = cfg$geometry, runs = cfg$selection_runs,
        calibration_n = cfg$calibration_n, seed = cfg$seeds[["selection"]],
        max_iter = cfg$max_iter, eval_per_iter = cfg$eval_per_iter,
        run_cache = function(run, compute) checkpoint(sprintf("03_twonn_run_%03d", run), compute),
        progress = function(i, total) message("Selection run ", i, "/", total))
    })
    if (!identical(selection$training_ids, rownames(X$train))) stop("Selection training IDs changed.")
    selected <- selection$selected_items
    k <- length(selected)
    reconstruction <- checkpoint("04_reconstruction_selection", function() {
      core$select_reconstruction_items(standardized$train, k, seed = cfg$seeds[["reconstruction"]],
        n_random_starts = cfg$reconstruction_random_starts, max_swaps = cfg$reconstruction_max_swaps)
    })
    truth <- readRDS(file.path(output, "truth.rds"))
    item_truth <- truth$items[colnames(X$train), , drop = FALSE]
    if (!identical(item_truth$item_id, colnames(X$train))) stop("Item truth is not aligned.")
    q <- ncol(truth$splits$train$factors)
    dimensions <- sort(unique(c(cfg$dimensions, if (q) q else 6L)))
    uniform <- stats::setNames(rep(1, ncol(X$train)), colnames(X$train))
    arms <- checkpoint("05_arms", function() {
      arm <- function(id, family, chosen, weights = uniform, scheme = NA_character_, draw = NA_integer_) {
        list(id = id, family = family, selected_items = sort(chosen), weights = weights,
             random_scheme = scheme, random_draw = draw)
      }
      result <- list(
        arm("all_uniform", "ablation", colnames(X$train)),
        arm("all_mean_weights", "ablation", colnames(X$train), selection$mean_weights),
        arm("selected_uniform", "ablation", selected),
        arm("selected_mean_weights", "ablation", selected, selection$mean_weights),
        arm("selected_consensus_weights", "ablation", selected, selection$consensus_weights),
        arm("reconstruction_uniform", "reconstruction", reconstruction$selected_items))
      domains <- stats::setNames(ifelse(is.na(item_truth$domain), "__no_substantive_domain__", item_truth$domain), item_truth$item_id)
      quotas <- table(domains[selected])
      draws <- core$study_with_seed(cfg$seeds[["random_subsets"]], function() {
        values <- list()
        for (i in seq_len(cfg$random_subsets_per_scheme)) {
          simple <- colnames(X$train)[sample.int(ncol(X$train), k)]
          stratified <- unlist(lapply(names(quotas), function(domain) {
            pool <- names(domains)[domains == domain]
            pool[sample.int(length(pool), as.integer(quotas[[domain]]))]
          }), use.names = FALSE)
          values[[length(values) + 1L]] <- arm(sprintf("random_simple_%03d", i), "random", simple, scheme = "simple", draw = i)
          values[[length(values) + 1L]] <- arm(sprintf("random_stratified_%03d", i), "random", stratified, scheme = "stratified", draw = i)
        }
        values
      })
      result <- c(result, draws)
      names(result) <- vapply(result, `[[`, character(1L), "id")
      list(methods = result, stratification_quotas = quotas, stratification_domains = domains,
           domain_information_used_only_for_stratified_control = TRUE)
    })
    panel <- checkpoint("06_test_panel_and_blocks", function() {
      indices <- core$study_with_seed(cfg$seeds[["panel"]], function() sample.int(nrow(X$test), min(cfg$maximum_panel_n, nrow(X$test))))
      list(panel_indices = indices, panel_ids = rownames(X$test)[indices],
           blocks = .simulation_pilot_blocks(rownames(X$test), cfg$calibration_n, core,
             cfg$seeds[["test_blocks"]], maximum_blocks = if (batch) 4L else NULL))
    })
    references <- checkpoint("07_common_distance_references", function() {
      values <- list(observed_ordinal_all_items = core$study_distance(X$test[panel$panel_indices, , drop = FALSE], geometry = "ordinal"))
      if (q) values$substantive_factors_equal_weight <- core$simulation_substantive_distance(truth$splits$test$factors, panel$panel_indices)
      lapply(values, function(distance) list(distance = distance, ranks = rank(as.numeric(distance), ties.method = "average"),
        neighbours = .simulation_pilot_neighbours(distance, cfg$neighbours),
        tied_pair_fraction = 1 - length(unique(as.numeric(distance))) / length(distance)))
    })
    target_groups <- list(observed_items = standardized)
    if (q) {
      target_groups$factors <- lapply(truth$splits, `[[`, "factors")
      keyed_center <- standardization$center
      negative <- item_truth$orientation == -1L
      keyed_center[negative] <- 6 - keyed_center[negative]
      target_groups$expected_substantive_items <- lapply(truth$splits, function(split) {
        sweep(sweep(split$expected_substantive_responses, 2L, keyed_center, "-"), 2L, standardization$scale, "/")
      })
    }
    if (cfg$scenario %in% c("S5", "S6")) target_groups$response_style <- lapply(truth$splits, `[[`, "response_styles")
    .simulation_pilot_atomic_rds(list(standardization = standardization,
      observed_target = "all_120_raw_responses_standardized_by_training_mean_and_sd",
      expected_target = "keyed_style_free_expectations_scaled_by_observed_training_sd",
      prediction_denominator = "test_squared_deviation_from_training_target_mean",
      regression = "OLS_with_intercept_fitted_on_training_participants_only",
      primary_factor_dimension = if (q) q else NA_integer_, dimensions = dimensions,
      validation_role = "generated_and_projected_but_not_used_for_OLS_tuning",
      random_reference_unit = "subsets_within_this_generated_dataset"), file.path(output, "evaluation_definition.rds"))
    item_table <- item_truth
    item_table$survival_frequency <- selection$survival_frequency[item_table$item_id]
    item_table$mean_weight <- selection$mean_weights[item_table$item_id]
    item_table$consensus_weight <- selection$consensus_weights[item_table$item_id]
    item_table$selected_twonn <- item_table$item_id %in% selected
    item_table$selected_reconstruction <- item_table$item_id %in% reconstruction$selected_items
    .simulation_pilot_atomic_csv(item_table, file.path(output, "item_selection.csv"))
    calibration <- do.call(rbind, lapply(seq_along(selection$runs), function(i) {
      run <- selection$runs[[i]]
      data.frame(run = i, calibration_n = length(run$calibration_ids), sampling_seed = run$sampling_seed,
        search_seed = run$search_seed, initial_twonn = run$history$ID[1L], final_twonn = run$final_ID,
        accepted_changes = nrow(run$history) - 1L, retained_items = length(run$retention$active))
    }))
    .simulation_pilot_atomic_csv(calibration, file.path(output, "calibration_searches.csv"))
    block_table <- do.call(rbind, lapply(names(panel$blocks$participant_ids), function(name) {
      data.frame(block_id = name, block_n = length(panel$blocks$participant_ids[[name]]), participant_id = panel$blocks$participant_ids[[name]])
    }))
    .simulation_pilot_atomic_csv(block_table, file.path(output, "twonn_test_blocks.csv"))
    .simulation_pilot_atomic_csv(data.frame(requested_n = panel$blocks$requested_sizes,
      available = panel$blocks$requested_sizes %in% panel$blocks$available_sizes), file.path(output, "twonn_block_availability.csv"))
    caches <- new.env(parent = emptyenv())
    cache_for <- function(block) {
      if (!exists(block, envir = caches, inherits = FALSE)) {
        assign(block, core$study_geometry_cache(X$test[panel$blocks$indices[[block]], , drop = FALSE],
          cfg$geometry), envir = caches)
      }
      get(block, envir = caches, inherits = FALSE)
    }
    metrics_by_arm <- vector("list", length(arms$methods))
    names(metrics_by_arm) <- names(arms$methods)
    for (method in arms$methods) {
      message("Evaluating ", method$id)
      model <- safe("pca_fit", method$id, fun = function() checkpoint(paste0("pca_", method$id), function() {
        fit <- core$study_fit_pca(X$train, method$selected_items, method$weights,
          encoding = cfg$encoding, rank = max(dimensions))
        list(fit = fit, projected = list(train = fit$scores,
          validation = core$study_project_pca(fit, X$validation), test = core$study_project_pca(fit, X$test)),
          training_ids = rownames(X$train), selected_items = method$selected_items, weights = method$weights)
      }))
      result <- safe("evaluation", method$id, fun = function() checkpoint(paste0("evaluation_", method$id), function() {
        rows <- list()
        readouts <- list()
        append_metric <- function(stage, dimension, family, target, metric, value, n, status = "finite",
                                  block = NA_character_, block_n = NA_integer_, epsilon = NA_real_, preserve_ties = NA,
                                  n_pairs = NA_real_, predictor_count = dimension) {
          if (!is.finite(value) && identical(status, "finite")) status <- "undefined"
          rows[[length(rows) + 1L]] <<- data.frame(scenario = cfg$scenario, replicate = cfg$replicate,
            mode = cfg$mode, calibration_n = cfg$calibration_n, generation_seed = cfg$seeds[["generation"]],
            arm = method$id, method_family = method$family, random_scheme = method$random_scheme, random_draw = method$random_draw,
            stage = stage, dimension = dimension, predictor_count = predictor_count, generating_factors = q,
            primary_factor_dimension = q > 0 && stage == "pca" && dimension == q,
            target_family = family, target = target, metric = metric, value = value, status = status,
            n_people = n, n_pairs = n_pairs, selected_items = length(method$selected_items),
            block_id = block, block_n = block_n, epsilon = epsilon, preserve_positive_ties = preserve_ties,
            stringsAsFactors = FALSE)
        }
        evaluate_readout <- function(predictors, stage, dimension, family, targets, polynomial = FALSE) {
          safe(paste0("readout_", stage, "_", family, if (polynomial) "_quadratic" else ""), method$id, dimension, function() {
            if (polynomial) predictors <- lapply(predictors, .simulation_pilot_polynomial)
            fit <- core$study_fit_readout(predictors$train, targets$train, penalties = 0)
            predicted <- core$study_predict_readout(fit, predictors$test)
            table <- core$study_prediction_metrics(predicted, targets$test, fit$target_mean)
            label <- if (polynomial) paste0(family, "_quadratic") else family
            key <- paste(stage, dimension, label, sep = "_")
            readouts[[key]] <<- fit
            for (i in seq_len(nrow(table))) {
              for (metric in c("r2", "mse")) append_metric(stage, dimension, label, table$target[i], metric, table[[metric]][i], nrow(targets$test), predictor_count = ncol(predictors$train))
            }
            valid <- table$r2[is.finite(table$r2)]
            append_metric(stage, dimension, label, "all_targets", "mean_r2", if (length(valid)) mean(valid) else NA_real_, nrow(targets$test), predictor_count = ncol(predictors$train))
            append_metric(stage, dimension, label, "all_targets", "worst_r2", if (length(valid)) min(valid) else NA_real_, nrow(targets$test), predictor_count = ncol(predictors$train))
            denominator <- sum(table$denominator)
            append_metric(stage, dimension, label, "all_targets", "normalized_squared_error",
              if (denominator > 0) sum(table$mse * table$n) / denominator else NA_real_, nrow(targets$test), predictor_count = ncol(predictors$train))
            if (family %in% c("observed_items", "expected_substantive_items")) {
              domains <- ifelse(is.na(item_truth$domain), "__no_substantive_domain__", item_truth$domain)
              for (domain in unique(domains)) {
                part <- table[domains == domain, ]
                append_metric(stage, dimension, label, paste0("domain:", domain), "mean_r2",
                  if (any(is.finite(part$r2))) mean(part$r2[is.finite(part$r2)]) else NA_real_, nrow(targets$test), predictor_count = ncol(predictors$train))
              }
            }
            invisible(NULL)
          })
        }
        raw <- lapply(standardized, function(M) M[, method$selected_items, drop = FALSE])
        raw_targets <- if (batch) names(target_groups) else setdiff(names(target_groups), "response_style")
        for (family in raw_targets) evaluate_readout(raw, "selected_responses", 0L, family, target_groups[[family]])
        if (!is.null(model)) {
          for (dimension in dimensions) {
            if (dimension > ncol(model$projected$train)) {
              append_metric("pca", dimension, "representation", "available_rank", "rank", ncol(model$projected$train), nrow(X$train), status = "requested_dimension_unavailable")
              next
            }
            scores <- lapply(model$projected, function(M) M[, seq_len(dimension), drop = FALSE])
            append_metric("pca", dimension, "representation", "training_matrix", "explained_variance_ratio",
              sum(model$fit$explained_variance_ratio[seq_len(dimension)]), nrow(X$train))
            for (family in names(target_groups)) evaluate_readout(scores, "pca", dimension, family, target_groups[[family]])
            if (cfg$scenario == "S6") evaluate_readout(scores, "pca", dimension, "response_style", target_groups$response_style, polynomial = TRUE)
            safe("distance", method$id, dimension, function() {
              distance <- stats::dist(scores$test[panel$panel_indices, , drop = FALSE]) / sqrt(dimension)
              ranks <- rank(as.numeric(distance), ties.method = "average")
              neighbours <- .simulation_pilot_neighbours(distance, cfg$neighbours)
              for (reference_name in names(references)) {
                reference <- references[[reference_name]]
                correlation <- if (stats::sd(ranks) > 0 && stats::sd(reference$ranks) > 0) stats::cor(ranks, reference$ranks) else NA_real_
                overlap <- mean(vapply(seq_len(nrow(neighbours)), function(i) {
                  length(intersect(neighbours[i, ], reference$neighbours[i, ])) / ncol(neighbours)
                }, numeric(1L)))
                append_metric("pca", dimension, "common_distance", reference_name, "spearman", correlation, length(panel$panel_indices), n_pairs = length(distance))
                append_metric("pca", dimension, "common_distance", reference_name, "neighbour_overlap_15", overlap, length(panel$panel_indices), n_pairs = length(distance))
              }
              append_metric("pca", dimension, "distance_diagnostics", "projected_test_panel", "tied_pair_fraction",
                1 - length(unique(as.numeric(distance))) / length(distance), length(panel$panel_indices), n_pairs = length(distance))
            })
          }
        }
        metric_weights <- stats::setNames(rep(0, ncol(X$test)), colnames(X$test))
        metric_weights[method$selected_items] <- method$weights[method$selected_items]
        for (block in names(panel$blocks$indices)) safe("twonn", method$id, fun = function() {
          cache <- cache_for(block)
          weighted <- core$gower_opt_initial_state(cache, metric_weights)
          distance <- core$gower_opt_dist_from_num_den(weighted$num, weighted$den, cache$n)
          for (epsilon in cfg$twonn_epsilon) for (ties in c(FALSE, TRUE)) {
            diagnostic <- core$study_twonn(distance, epsilon = epsilon, preserve_positive_ties = ties, diagnostics = TRUE)
            values <- c(estimate = diagnostic$estimate, tied_neighbour_fraction = diagnostic$tied_neighbour_fraction,
              exact_tie_fraction = diagnostic$exact_tie_fraction, zero_first_fraction = diagnostic$zero_first_fraction,
              nonfinite_distance_fraction = mean(!is.finite(distance)), n_log_ratios = diagnostic$n_log_ratios)
            for (metric in names(values)) append_metric("item_geometry", 0L, "intrinsic_dimension", paste0(cfg$geometry, "_item_distance"),
              metric, values[[metric]], cache$n, status = diagnostic$status, block = block, block_n = cache$n,
              epsilon = epsilon, preserve_ties = ties, n_pairs = length(distance), predictor_count = length(method$selected_items))
          }
        })
        list(metrics = if (length(rows)) do.call(rbind, rows) else data.frame(), readouts = readouts,
             selected_items = method$selected_items, weights = method$weights,
             training_ids = rownames(X$train), test_ids = rownames(X$test))
      }))
      if (!is.null(result)) metrics_by_arm[[method$id]] <- result$metrics
      .simulation_pilot_atomic_rds(list(status = "running", fingerprint = fingerprint,
        completed_arms = names(metrics_by_arm)[!vapply(metrics_by_arm, is.null, logical(1L))],
        requested_arms = names(arms$methods), started_at = start_time), file.path(output, "status.rds"))
    }
    present <- Filter(function(x) !is.null(x) && nrow(x), metrics_by_arm)
    if (!length(present)) stop("No evaluation metrics were produced.")
    metrics <- do.call(rbind, present)
    rownames(metrics) <- NULL
    metrics_path <- file.path(output, if (batch) "metrics_long.csv.gz" else "metrics_long.csv")
    .simulation_pilot_atomic_csv(metrics, metrics_path)
    random_summary <- .simulation_pilot_random_summary(metrics, cfg$random_subsets_per_scheme)
    .simulation_pilot_atomic_csv(random_summary, file.path(output, "random_reference_summary.csv"))
    reference_table <- do.call(rbind, lapply(names(references), function(name) {
      data.frame(reference = name, panel_n = length(panel$panel_indices), pairs = length(references[[name]]$distance),
        tied_pair_fraction = references[[name]]$tied_pair_fraction, neighbour_tie_break = "participant_identifier")
    }))
    .simulation_pilot_atomic_csv(reference_table, file.path(output, "common_distance_reference_diagnostics.csv"))
    completed <- list(status = if (!batch && nrow(failures)) "completed_with_failures" else "complete",
      fingerprint = fingerprint, mode = cfg$mode, scenario = cfg$scenario, replicate = cfg$replicate,
      analysis_unit = cfg$analysis_unit, excluded_from_production = cfg$excluded_from_production,
      calibration_n = cfg$calibration_n, selected_items = k, generating_factors = q,
      metric_rows = nrow(metrics), failures = nrow(failures), arms_requested = length(arms$methods), arms_evaluated = length(present),
      started_at = start_time, completed_at = Sys.time(), elapsed_seconds = as.numeric(difftime(Sys.time(), start_time, units = "secs")),
      metrics_path = metrics_path, random_summary_path = file.path(output, "random_reference_summary.csv"))
    if (batch) {
      completed$metrics_md5 <- unname(tools::md5sum(metrics_path))
      completed$primary_endpoints <- metrics[metrics$primary_factor_dimension &
        metrics$arm %in% c("selected_uniform", "reconstruction_uniform") &
        ((metrics$target_family == "factors" & metrics$metric == "worst_r2") |
        (metrics$target_family == "common_distance" & metrics$target == "substantive_factors_equal_weight" &
          metrics$metric == "spearman")), c("scenario", "replicate", "arm", "dimension", "metric", "value")]
    }
    .simulation_pilot_atomic_rds(completed, complete_path)
    .simulation_pilot_atomic_rds(completed, file.path(output, "status.rds"))
    remove_batch_scratch()
    completed
  }
  tryCatch(main(), error = function(e) {
    record_failure("run", NA_character_, NA_integer_, e)
    .simulation_pilot_atomic_rds(list(status = "failed", fingerprint = fingerprint, message = conditionMessage(e),
      started_at = start_time, stopped_at = Sys.time()), file.path(output, "status.rds"))
    stop(e)
  })
}

.simulation_batch_worker <- function(path, root) {
  setwd(root)
  source(path, local = .GlobalEnv)
  runtime <- new.env(parent = baseenv())
  sys.source(file.path(root, "tools/runtime_resources.R"), envir = runtime)
  runtime$configure_worker_threads()
  Sys.getpid()
}

.simulation_batch_job <- function(config) {
  tryCatch(run_simulation_pilot(config), error = function(e) {
    list(status = "failed", scenario = config$scenario, replicate = config$replicate,
         elapsed_seconds = NA_real_, message = conditionMessage(e))
  })
}

.simulation_batch_precision <- function(completions, stage) {
  endpoints <- do.call(rbind, lapply(completions, `[[`, "primary_endpoints"))
  selector <- endpoints[endpoints$arm == "selected_uniform", ]
  comparator <- endpoints[endpoints$arm == "reconstruction_uniform", ]
  keys <- c("scenario", "replicate", "dimension", "metric")
  pairs <- merge(selector, comparator, by = keys, suffixes = c("_selected", "_reconstruction"))
  if (anyDuplicated(pairs[keys]) || nrow(pairs) != 2L * length(completions) ||
      !all(is.finite(pairs$value_selected) & is.finite(pairs$value_reconstruction))) {
    stop("Each dataset must provide both finite paired endpoints.")
  }
  pairs$difference <- pairs$value_selected - pairs$value_reconstruction
  groups <- split(pairs, list(pairs$scenario, pairs$metric), drop = TRUE)
  do.call(rbind, lapply(groups, function(group) {
    n <- nrow(group)
    metric <- group$metric[[1L]]
    mcse <- stats::sd(group$difference) / sqrt(n)
    threshold <- if (metric == "worst_r2") .005 else .01
    data.frame(stage = stage, scenario = group$scenario[[1L]], dimension = group$dimension[[1L]],
      metric = metric, replications = n, mean_difference = mean(group$difference), mcse = mcse,
      precision_threshold = threshold, precision_reached = is.finite(mcse) && mcse <= threshold)
  }))
}

run_simulation_batch <- function(mode, workers, output_dir = NULL, protocol_path = NULL,
                                 root_dir = dirname(dirname(.simulation_pilot_script)),
                                 allow_reduced_workers = FALSE) {
  if (!mode %in% c("smoke", "benchmark", "focused")) stop("Invalid simulation batch mode.")
  root <- normalizePath(root_dir, mustWork = TRUE)
  if (is.null(output_dir)) output_dir <- file.path(root, "out", paste0("simulation_batch_", mode))
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  output_dir <- normalizePath(output_dir, mustWork = TRUE)
  lock <- file.path(output_dir, ".running")
  if (!dir.create(lock, showWarnings = FALSE)) stop("The simulation batch output is locked: ", output_dir)
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  if (!is.null(protocol_path)) protocol_path <- normalizePath(protocol_path, mustWork = TRUE)
  runtime <- new.env(parent = baseenv())
  sys.source(file.path(root, "tools/runtime_resources.R"), envir = runtime)
  workers <- runtime$resolve_worker_count(workers, allow_reduced = allow_reduced_workers)
  runtime$configure_worker_threads()
  old_directory <- setwd(root)
  on.exit(setwd(old_directory), add = TRUE)
  scenarios <- paste0("S", 2:6)
  requested <- stats::setNames(switch(mode, smoke = c(2L, 3L, 2L, 2L, 2L),
    benchmark = rep(1L, length(scenarios)), focused = rep(100L, length(scenarios))), scenarios)
  definition <- list(mode = mode, scenarios = scenarios, initial_counts = requested,
    maximum_per_scenario = if (mode == "focused") 200L else max(requested),
    increment = if (mode == "focused") 50L else 0L, protocol = protocol_path)
  definition_path <- file.path(output_dir, "batch_definition.rds")
  if (file.exists(definition_path)) {
    if (!identical(readRDS(definition_path), definition)) stop("Existing output has a different simulation design.")
  } else .simulation_pilot_atomic_rds(definition, definition_path)

  cluster <- NULL
  worker_pids <- Sys.getpid()
  if (workers > 1L) {
    cluster <- parallel::makePSOCKcluster(workers, outfile = file.path(output_dir, "workers.log"))
    on.exit(try(parallel::stopCluster(cluster), silent = TRUE), add = TRUE, after = FALSE)
    worker_pids <- unlist(parallel::clusterCall(cluster, .simulation_batch_worker,
      file.path(root, "tools", "run_simulation_pilot.R"), root), use.names = FALSE)
    if (length(unique(worker_pids)) != workers) stop("The requested simulation worker count was not provisioned.")
  }
  .simulation_pilot_atomic_rds(list(coordinator = Sys.getpid(), workers = worker_pids,
    blas_threads = 1L, omp_threads = 1L, started_at = Sys.time()), file.path(output_dir, "runtime.rds"))
  message("Simulation ", mode, ": ", workers, " workers, one numerical thread per worker.")
  done <- stats::setNames(integer(length(scenarios)), scenarios)
  completions <- list()
  precision_history <- list()
  stop_workers <- function(e) {
    tools::pskill(worker_pids)
    stop(e)
  }
  repeat {
    scenarios_to_run <- names(requested)[requested > done]
    configs <- unlist(lapply(scenarios_to_run, function(scenario) {
      lapply(seq.int(done[[scenario]] + 1L, requested[[scenario]]), function(replicate) {
        path <- file.path(output_dir, sprintf("%s_rep%04d", scenario, replicate))
        simulation_pilot_config(mode, scenario, replicate, output_dir = path,
          protocol_path = protocol_path, root_dir = root)
      })
    }), recursive = FALSE)
    message("Processing ", length(configs), " independent datasets.")
    results <- if (is.null(cluster)) lapply(configs, .simulation_batch_job) else tryCatch(
      parallel::parLapplyLB(cluster, configs, .simulation_batch_job, chunk.size = 1L),
      error = stop_workers, interrupt = stop_workers)
    completions <- c(completions, results)
    job_table <- do.call(rbind, lapply(completions, function(result) {
      data.frame(scenario = result$scenario, replicate = result$replicate, status = result$status,
        elapsed_seconds = result$elapsed_seconds,
        message = if (is.null(result$message)) "" else result$message)
    }))
    .simulation_pilot_atomic_csv(job_table, file.path(output_dir, "batch_jobs.csv"))
    if (any(job_table$status != "complete")) stop("One or more datasets failed. See batch_jobs.csv.")
    done <- requested
    precision <- .simulation_batch_precision(completions, length(precision_history) + 1L)
    precision_history[[length(precision_history) + 1L]] <- precision
    .simulation_pilot_atomic_csv(do.call(rbind, precision_history), file.path(output_dir, "monte_carlo_summary.csv"))
    if (mode != "focused") break
    extend <- unique(precision$scenario[!precision$precision_reached])
    requested[extend] <- pmin(definition$maximum_per_scenario, done[extend] + definition$increment)
    if (identical(done, requested)) break
  }
  invisible(job_table)
}

simulation_pilot_main <- function(args = commandArgs(trailingOnly = TRUE)) {
  options <- list()
  positional <- args[!startsWith(args, "--")]
  named <- args[startsWith(args, "--")]
  if (length(positional) > 4L) stop("Use [mode scenario replicate calibration_n] or --name=value arguments.")
  if (length(positional)) names(positional) <- c("mode", "scenario", "replicate", "calibration_n")[seq_along(positional)]
  for (name in names(positional)) options[[name]] <- positional[[name]]
  for (argument in named) {
    parts <- strsplit(sub("^--", "", argument), "=", fixed = TRUE)[[1L]]
    if (length(parts) != 2L) stop("Named arguments must use --name=value.")
    name <- gsub("-", "_", parts[[1L]], fixed = TRUE)
    if (!name %in% c("mode", "scenario", "replicate", "calibration_n", "output_dir", "root_dir",
                      "protocol_path", "workers", "allow_reduced_workers")) stop("Unknown argument: ", name)
    options[[name]] <- parts[[2L]]
  }
  if (!is.null(options$mode) && options$mode %in% c("smoke", "benchmark", "focused")) {
    if (is.null(options$workers) || !grepl("^[1-9][0-9]*$", options$workers) ||
        any(c("scenario", "replicate", "calibration_n") %in% names(options))) {
      stop("Batch modes require --workers=N and use fixed scenarios, replicate counts and calibration sizes.")
    }
    options$workers <- as.numeric(options$workers)
    if (!is.null(options$allow_reduced_workers)) {
      if (!options$allow_reduced_workers %in% c("true", "false")) stop("Use --allow-reduced-workers=true or false.")
      options$allow_reduced_workers <- options$allow_reduced_workers == "true"
    }
    return(invisible(do.call(run_simulation_batch, options)))
  }
  if (any(c("workers", "allow_reduced_workers") %in% names(options))) {
    stop("Use smoke, benchmark, or focused for a parallel simulation batch.")
  }
  for (name in intersect(c("replicate", "calibration_n"), names(options))) options[[name]] <- as.numeric(options[[name]])
  config <- do.call(simulation_pilot_config, options)
  result <- run_simulation_pilot(config)
  print(result)
  invisible(result)
}

if (sys.nframe() == 0L) simulation_pilot_main()
