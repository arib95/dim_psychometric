default_run_cfg <- list(
  root_dir = NULL,
  out_dir = "out/method_sensitivity_16pf/pca_uniform",
  weighting_mode = "uniform",
  decomp_method = "pca",
  psych_csv = "data/psychometric_matrix.csv",
  diag_csv = "data/wide_diagnoses.csv",
  setup_script = "0_setup.R",
  main_script = "1_dimension_psychometric.R",
  bam_threads = 1L,
  ncores_par = "all_but_one",
  allow_reduced_workers = FALSE,
  omp_threads = 1L,
  blas_threads = 1L,
  representation_encoding = "nominal",
  seed = 42L,
  spectrum_rank = 10L,
  optimisation_subsample_n = NULL,
  optimisation_w_min = NULL,
  optimisation_multi_runs = NULL,
  optimisation_multi_enable = TRUE,
  optimisation_fixed_subset = TRUE,
  optimisation_multi_min_prop = NULL,
  optimisation_step_grid = NULL,
  optimisation_batch_k = NULL,
  optimisation_batch_factor = NULL,
  optimisation_max_iter = NULL,
  optimisation_eval_per_iter = NULL,
  run_residual_diagnostics = FALSE
)

`%||%` <- function(x, y) if (is.null(x)) y else x

infer_root_dir <- function() {
  cwd <- normalizePath(".", mustWork = TRUE)
  if (file.exists(file.path(cwd, "0_setup.R")) &&
      file.exists(file.path(cwd, "1_dimension_psychometric.R"))) {
    return(cwd)
  }
  if (basename(cwd) == "tools" &&
      file.exists(file.path(cwd, "..", "0_setup.R")) &&
      file.exists(file.path(cwd, "..", "1_dimension_psychometric.R"))) {
    return(normalizePath(file.path(cwd, ".."), mustWork = TRUE))
  }
  stop("Run from the project root or pass root_dir explicitly.")
}

normalise_path <- function(path, root_dir, must_work = TRUE) {
  if (!grepl("^(/|~|[A-Za-z]:)", path)) {
    path <- file.path(root_dir, path)
  }
  normalizePath(path, mustWork = must_work)
}

normalise_decomp_method <- function(x) {
  x <- tolower(x)
  if (identical(x, "robpca")) return("robust_pca")
  x
}

variant_manifest <- function(cfg, root_dir) {
  cfg <- utils::modifyList(default_run_cfg, cfg)
  sources <- c(cfg$setup_script, cfg$main_script,
               "tools/run_dimension_variant.R", "tools/gower_optimizer_core.R",
               "tools/representation_core.R", "tools/twonn_core.R",
               "tools/runtime_resources.R")
  paths <- vapply(c(sources, cfg$psych_csv, cfg$diag_csv), normalise_path,
                  character(1), root_dir = root_dir, must_work = FALSE)
  paths <- unique(paths[file.exists(paths)])
  list(config = cfg, files = tools::md5sum(paths))
}

run_dimension_variant_main <- function(cfg = default_run_cfg) {
  cfg <- utils::modifyList(default_run_cfg, cfg)
  cfg$weighting_mode <- tolower(cfg$weighting_mode)
  cfg$decomp_method <- normalise_decomp_method(cfg$decomp_method)
  cfg$representation_encoding <- match.arg(cfg$representation_encoding, c("nominal", "numeric"))

  if (!cfg$weighting_mode %in% c("uniform", "id_guided")) {
    stop("Unknown weighting_mode: ", cfg$weighting_mode)
  }
  if (!cfg$decomp_method %in% c("pca", "robust_pca")) {
    stop("Unknown decomp_method: ", cfg$decomp_method)
  }

  root_dir <- normalizePath(cfg$root_dir %||% infer_root_dir(), mustWork = TRUE)
  setup_path <- normalise_path(cfg$setup_script, root_dir, must_work = TRUE)
  main_path <- normalise_path(cfg$main_script, root_dir, must_work = TRUE)
  out_dir <- normalise_path(cfg$out_dir, root_dir, must_work = FALSE)
  psych_csv <- normalise_path(cfg$psych_csv, root_dir, must_work = TRUE)
  diag_csv <- normalise_path(cfg$diag_csv, root_dir, must_work = FALSE)

  SETUP_CFG <- list(
    BAM_THREADS = cfg$bam_threads,
    NCORES_PAR = cfg$ncores_par,
    ALLOW_REDUCED_WORKERS = cfg$allow_reduced_workers,
    OMP_THREADS = cfg$omp_threads,
    BLAS_THREADS = cfg$blas_threads
  )
  METHOD_ROOT_DIR <- root_dir
  previous_plan <- future::plan("list")
  on.exit(future::plan(previous_plan), add = TRUE)
  source(setup_path, chdir = TRUE, local = TRUE)

  OUTPUTS_DIR <- out_dir
  METHOD_REPRESENTATION_ENCODING <- cfg$representation_encoding
  WEIGHTING_MODE <- cfg$weighting_mode
  BASE_DECOMP_METHOD <- cfg$decomp_method
  PSY_CSV <- psych_csv
  DIAG_CSV <- diag_csv
  METHOD_SPECTRUM_RANK <- as.integer(cfg$spectrum_rank)
  SEED_GLOBAL <- as.integer(cfg$seed)
  SEED <- SEED_PRED <- SEED_JITTER <- SEED_BOOT <- BUNDLE_SEED <- OOF_SEED <- SEED_GLOBAL
  set.seed(SEED_GLOBAL, kind = RNG_KIND)
  GOWER_MULTI_ENABLE <- isTRUE(cfg$optimisation_multi_enable)
  FIX_REP_SUBSET <- isTRUE(cfg$optimisation_fixed_subset)
  integer_overrides <- c(
    optimisation_subsample_n = "N_ROWS_SUB",
    optimisation_multi_runs = "GOWER_MULTI_RUNS",
    optimisation_batch_k = "W_BATCH_K",
    optimisation_max_iter = "W_MAX_ITERS",
    optimisation_eval_per_iter = "W_EVAL_PER_ITER"
  )
  numeric_overrides <- c(
    optimisation_w_min = "W_MIN",
    optimisation_multi_min_prop = "GOWER_MULTI_MIN_PROP",
    optimisation_step_grid = "W_STEP_GRID",
    optimisation_batch_factor = "W_BATCH_FACTOR"
  )
  for (nm in names(integer_overrides)) {
    if (!is.null(cfg[[nm]])) {
      assign(integer_overrides[[nm]], as.integer(cfg[[nm]]), envir = environment())
    }
  }
  for (nm in names(numeric_overrides)) {
    if (!is.null(cfg[[nm]])) {
      assign(numeric_overrides[[nm]], as.numeric(cfg[[nm]]), envir = environment())
    }
  }
  RUN_RESIDUAL_DIAGNOSTICS <- isTRUE(cfg$run_residual_diagnostics)
  dir.create(OUTPUTS_DIR, recursive = TRUE, showWarnings = FALSE)

  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(OUTPUTS_DIR)

  message(sprintf(
    "[run_dimension_variant] out=%s | weighting=%s | decomp=%s | n_sub=%d | diag_n=%d | residuals=%s | bam_threads=%d | workers=%d",
    OUTPUTS_DIR,
    WEIGHTING_MODE,
    BASE_DECOMP_METHOD,
    N_ROWS_SUB,
    N_ROWS_SUB,
    RUN_RESIDUAL_DIAGNOSTICS,
    BAM_THREADS,
    NWORKERS
  ))

  signature <- variant_manifest(cfg, root_dir)
  provenance_path <- file.path(OUTPUTS_DIR, "run_provenance.rds")
  if (file.exists(provenance_path) && unlink(provenance_path) != 0L) {
    stop("Cannot invalidate the previous fit provenance.")
  }
  source(main_path, chdir = FALSE, local = TRUE)
  if (!identical(signature, variant_manifest(cfg, root_dir))) {
    stop("Fit inputs or source files changed during execution.")
  }
  base::saveRDS(list(signature = signature,
                    effective = list(multi_enable = GOWER_MULTI_ENABLE,
                      multi_runs = GOWER_MULTI_RUNS, fixed_subset = FIX_REP_SUBSET,
                      subsample_n = N_ROWS_SUB, spectrum_rank = METHOD_SPECTRUM_RANK,
                      representation_encoding = METHOD_REPRESENTATION_ENCODING,
                      seed = SEED_GLOBAL, workers = future::nbrOfWorkers()), session = utils::sessionInfo()),
                provenance_path)
  invisible(OUTPUTS_DIR)
}
