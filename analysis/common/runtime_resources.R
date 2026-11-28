runtime_available_cores <- function() {
  cores <- parallelly::availableCores(omit = 0L, which = "all")
  cores <- cores[!names(cores) %in% c("mc.cores", "mc.cores+1")]
  if (!length(cores)) stop("Could not determine the available core count.")
  min(cores)
}

resolve_worker_count <- function(requested = "all_but_one", allow_reduced = FALSE,
                                 available_cores = runtime_available_cores()) {
  if (!is.numeric(available_cores) || length(available_cores) != 1L ||
      !is.finite(available_cores) || available_cores < 2 ||
      available_cores != floor(available_cores)) {
    stop("At least two available cores are required to leave one core free.")
  }
  maximum <- as.integer(available_cores) - 1L
  if (identical(requested, "all_but_one")) return(maximum)
  if (!is.numeric(requested) || length(requested) != 1L || !is.finite(requested) ||
      requested != floor(requested) || requested < 1L || requested > maximum) {
    stop("Worker count must be an integer from 1 to ", maximum, ".")
  }
  if (requested < maximum && !isTRUE(allow_reduced)) {
    stop("A reduced worker count requires explicit approval and allow_reduced_workers = TRUE.")
  }
  as.integer(requested)
}

configure_worker_threads <- function(blas_threads = 1L, omp_threads = 1L) {
  one <- function(x) is.numeric(x) && length(x) == 1L && isTRUE(x == 1)
  if (!one(blas_threads) || !one(omp_threads)) {
    stop("BLAS and OpenMP must each use one thread per process.")
  }
  Sys.setenv(OMP_NUM_THREADS = "1", OMP_THREAD_LIMIT = "1",
    OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
    VECLIB_MAXIMUM_THREADS = "1", BLIS_NUM_THREADS = "1", BLAS_NUM_THREADS = "1",
    RCPP_PARALLEL_NUM_THREADS = "1", R_DATATABLE_NUM_THREADS = "1")
  options(mc.cores = 1L)
  RhpcBLASctl::blas_set_num_threads(1L)
  RhpcBLASctl::omp_set_num_threads(1L)
  if ("data.table" %in% loadedNamespaces()) data.table::setDTthreads(1L)
  blas <- RhpcBLASctl::blas_get_num_procs()
  omp <- RhpcBLASctl::omp_get_max_threads()
  if (!isTRUE(blas == 1L) || (!is.na(omp) && omp != 1L)) {
    stop("The process could not be limited to one BLAS/OpenMP thread.")
  }
  invisible(list(pid = Sys.getpid(), blas_threads_reported = blas,
    omp_threads_reported = omp, environment_threads = 1L))
}

configure_future_plan <- function(workers) {
  if (workers == 1L) {
    future::plan(future::sequential)
  } else {
    previous_options <- options(mc.cores = workers)
    on.exit(options(previous_options))
    future::plan(list(future::tweak(future::multisession, workers = workers),
                      future::sequential))
  }
  if (!isTRUE(future::nbrOfWorkers() == workers)) {
    stop("The future plan did not provision the requested worker count.")
  }
  invisible(workers)
}
