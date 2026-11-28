prepare_worker <- function(root) {
  common <- file.path(root, "analysis", "common")
  old_dir <- setwd(common)
  on.exit(setwd(old_dir), add = TRUE)
  source(file.path(common, "runtime_resources.R"), local = .GlobalEnv)
  source(file.path(common, "gower_optimizer_core.R"), local = .GlobalEnv)
  source(file.path(root, "analysis", "fixed", "revised_study_core.R"), local = .GlobalEnv)
  configure_worker_threads()
}

evaluate_block <- function(task, weights) {
  components <- study_geometry_cache(task$responses, "ordinal")$N
  item_distances <- do.call(cbind, components)
  weighted_sums <- item_distances %*% weights
  estimates <- vapply(seq_len(ncol(weights)), function(j) {
    gower_opt_calc_id(weighted_sums[, j], sum(weights[, j]), nrow(task$responses), study_twonn)
  }, numeric(1L))
  data.frame(sample = task$sample, block = task$block, n = nrow(task$responses),
             arm = colnames(weights), estimate = estimates)
}

assert_match <- function(observed, expected, label) {
  if (!length(observed) || length(observed) != length(expected) ||
      any(!is.finite(c(observed, expected))) || any(abs(observed - expected) > 1e-6)) {
    stop("Failed to reproduce ", label)
  }
}

main <- function(args) {
  if (length(args) != 3L) stop("Usage: Rscript SCRIPT PROJECT_ROOT OUTPUT_CSV WORKERS")
  root <- normalizePath(args[[1L]], mustWork = TRUE)
  output <- args[[2L]]
  if (file.exists(output) || !dir.exists(dirname(output))) stop("Choose a new CSV in an existing directory.")
  fixed <- file.path(root, "out", "epm_empirical_fixed_20261111")
  diagnostics <- file.path(root, "out", "epm_ordinal_weight_diagnostic_20261124")
  prepare_worker(root)
  workers <- resolve_worker_count(as.integer(args[[3L]]))

  controls <- c("all_uniform", "selected_uniform", "selected_consensus_weights")
  weight_names <- c(sprintf("search_%03d", seq_len(20L)), controls)
  weight_table <- utils::read.csv(file.path(diagnostics, "search_weights.csv"), check.names = FALSE,
    colClasses = c("character", rep("numeric", length(weight_names))))
  stopifnot(identical(names(weight_table), c("item_id", weight_names)),
            nrow(weight_table) == 163L, !anyNA(weight_table$item_id), !anyDuplicated(weight_table$item_id))
  items <- weight_table$item_id
  weights <- as.matrix(weight_table[weight_names])
  rownames(weights) <- items
  stopifnot(all(is.finite(weights)), all(weights >= 0), all(colSums(weights) > 0),
            all(weights[, "all_uniform"] == 1), all(weights[, "selected_uniform"] %in% 0:1),
            sum(weights[, "selected_uniform"]) == 113L,
            identical(weights[, "selected_uniform"] > 0, weights[, "selected_consensus_weights"] > 0))

  roster <- utils::read.csv(file.path(diagnostics, "block_participants.csv"),
    colClasses = c("character", "character", "integer", "character"))
  block_names <- c("calibration", sprintf("n0250_b%02d", seq_len(24L)))
  stopifnot(identical(names(roster), c("sample", "block", "position", "participant_id")),
            !anyNA(roster), !anyDuplicated(roster$participant_id),
            identical(unique(roster$block), block_names),
            all(roster$sample == ifelse(roster$block == "calibration", "calibration", "test")))
  blocks <- split(roster$participant_id, factor(roster$block, levels = block_names))
  stopifnot(all(lengths(blocks) == 250L), identical(roster$position, rep(seq_len(250L), length(blocks))))

  input_file <- file.path(root, "artifacts_10052026", "data", "psychometric_matrix_without_missings.csv")
  if (!identical(unname(tools::md5sum(input_file)), "27d3ee39f009beb3310dbd7454160e57")) {
    stop("The response matrix differs from the one used in the fixed-calibration analysis.")
  }
  raw <- utils::read.csv2(input_file, check.names = FALSE, colClasses = c("character", rep("integer", 163L)))
  stopifnot(names(raw)[1L] == "participant_id", setequal(names(raw)[-1L], items), !anyDuplicated(raw$participant_id),
            all(roster$participant_id %in% raw$participant_id))
  tasks <- lapply(names(blocks), function(b) {
    rows <- match(blocks[[b]], raw$participant_id)
    X <- as.matrix(raw[rows, items, drop = FALSE])
    rownames(X) <- blocks[[b]]
    list(block = b, sample = if (b == "calibration") "calibration" else "test", responses = X)
  })
  rm(raw)
  cluster <- parallel::makePSOCKcluster(workers, rscript_args = "--vanilla")
  on.exit(parallel::stopCluster(cluster), add = TRUE)
  parallel::clusterCall(cluster, prepare_worker, root)
  values <- parallel::parLapplyLB(cluster, tasks, evaluate_block, weights = weights, chunk.size = 1L)
  result <- do.call(rbind, values)
  stopifnot(nrow(result) == 25L * 23L, all(is.finite(result$estimate)), !anyDuplicated(result[c("block", "arm")]))
  training <- subset(read.csv(file.path(fixed, "calibration.csv")), workflow == "full_ordinal" & calibration_policy == "fixed")
  calculated <- result[result$sample == "calibration", ]
  search <- match(sprintf("search_%03d", training$run), calculated$arm)
  stopifnot(nrow(training) == 20L, !anyNA(search), !anyDuplicated(search))
  assert_match(calculated$estimate[search], training$final_twonn, "the 20 optimised endpoints")
  assert_match(rep(calculated$estimate[calculated$arm == "all_uniform"], nrow(training)),
               training$initial_twonn, "the training baseline")
  reference <- subset(read.csv(file.path(fixed, "twonn.csv")),
    workflow == "full_ordinal" & calibration_policy == "fixed" & n == 250L & epsilon == 1e-8 &
    trim == .02 & !preserve_positive_ties & arm %in% c("all_uniform", "selected_uniform", "selected_consensus_weights"))
  controls <- merge(reference[c("block", "arm", "estimate")], result[result$sample == "test", ],
                    by = c("block", "arm"), suffixes = c("_saved", "_recomputed"))
  stopifnot(nrow(reference) == 72L, nrow(controls) == nrow(reference))
  assert_match(controls$estimate_recomputed, controls$estimate_saved, "the 72 published test estimates")
  candidate <- tempfile(tmpdir = dirname(output))
  on.exit(unlink(candidate), add = TRUE)
  utils::write.csv(result, candidate, row.names = FALSE)
  if (!file.rename(candidate, output)) stop("Could not save the verified estimates.")
  message("Verified 20 search endpoints and 72 test estimates. Wrote ", output)
}

main(commandArgs(trailingOnly = TRUE))
