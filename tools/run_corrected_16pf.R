args <- commandArgs(trailingOnly=TRUE)
options(warn=1)
if (!length(args) %in% c(4L, 5L) || !grepl("^--workers=[1-9][0-9]*$", args[[4L]]) ||
    (length(args) == 5L && args[[5L]] != "--allow-reduced-workers")) {
  stop("Use: Rscript tools/run_corrected_16pf.R MODE STAGE ENCODING --workers=N [--allow-reduced-workers]")
}
mode <- match.arg(args[[1L]], c("validation", "production"))
stage <- match.arg(args[[2L]], c("all", "fits", "summary"))
encoding <- match.arg(args[[3L]], c("numeric", "nominal"))
root <- normalizePath(if (file.exists("0_setup.R")) "." else "dim_psychometric")
setwd(root)
source(file.path(root, "tools/runtime_resources.R"))
allow_reduced <- length(args) == 5L
workers <- resolve_worker_count(as.numeric(sub("^--workers=", "", args[[4L]])),
                                allow_reduced = allow_reduced)
configure_worker_threads()
source(file.path(root, "2_method_sensitivity_16pf.R"))
data_dir <- file.path(root, "data")
if (!file.exists(file.path(data_dir, "psychometric_matrix_without_missings.csv"))) {
  data_dir <- file.path(root, "artifacts_10052026", "data")
}
cfg <- utils::modifyList(default_method_sensitivity_cfg, list(
  root_dir=root,
  out_dir=file.path(root,"out",paste("method_sensitivity_16pf_v3",encoding,mode,sep="_")),
  data_path=file.path(data_dir,"psychometric_matrix_without_missings.csv"),
  qbank_path=file.path(data_dir,"QBank.csv"),
  scale_spec_path=file.path(data_dir,"16pf_scale_spec.csv"),
  diag_path=file.path(data_dir,"wide_diagnoses.csv"),
  bam_threads=1L, ncores_par=workers, allow_reduced_workers=allow_reduced,
  omp_threads=1L, blas_threads=1L, representation_encoding=encoding,
  optimisation_multi_enable=TRUE, optimisation_fixed_subset=TRUE,
  spectrum_rank=10L
))
cfg$run_fits <- stage != "summary"
cfg$run_post <- stage != "fits"
dir.create(cfg$out_dir, recursive=TRUE, showWarnings=FALSE)
if (mode == "validation") {
  x <- readr::read_csv2(cfg$data_path, show_col_types=FALSE, progress=FALSE)
  cfg$data_path <- file.path(cfg$out_dir,"validation_input.csv")
  readr::write_csv2(head(x,600L),cfg$data_path)
  cfg <- utils::modifyList(cfg,list(optimisation_subsample_n=60L,
    optimisation_multi_runs=2L,selection_stability_optimisation_multi_runs=2L,
    optimisation_max_iter=15L,optimisation_eval_per_iter=12L,
    stability_reps=2L,stability_fixed_selection_reps=2L,baseline_reps=2L,
    distance_eval_n=100L,save_plots=FALSE))
}
started <- Sys.time()
complete_path <- file.path(cfg$out_dir,paste0("execution_complete_",stage,".rds"))
if (file.exists(complete_path) && unlink(complete_path) != 0L) stop("Cannot invalidate the previous completion record.")
base::saveRDS(list(config=cfg,started=started),file.path(cfg$out_dir,paste0("execution_request_",stage,".rds")))
run_method_sensitivity_16pf(cfg)
base::saveRDS(list(config=cfg,started=started,finished=Sys.time(),session=sessionInfo()),
              complete_path)
