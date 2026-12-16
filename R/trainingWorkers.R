canForkWorkers <- function() {
  .Platform$OS.type == "unix" && !interactive() && .Platform$GUI != "AQUA"
}

# Only the implicit default is adjusted. Existing callers may explicitly
# request any supported worker count within their allocation.
defaultWorkers <- function(limit, can.fork = canForkWorkers(),
                           slots = Sys.getenv("NSLOTS"),
                           cpus = Sys.getenv("SLURM_CPUS_PER_TASK"),
                           scheduled = nzchar(Sys.getenv("SLURM_JOB_ID")) ||
                             nzchar(Sys.getenv("SGE_TASK_ID")) ||
                             (nzchar(Sys.getenv("SGE_ROOT")) && nzchar(Sys.getenv("JOB_ID")))) {
  if (!can.fork) return(1L)
  allocation <- c(slots, cpus)
  allocation <- allocation[nzchar(allocation)]
  if (!length(allocation)) return(if (scheduled) 1L else limit)
  if (any(!grepl("^[1-9][0-9]*$", allocation))) return(1L)
  as.integer(min(limit, as.numeric(allocation)))
}

trainingWorkers <- function(workers, seed) {
  workers <- validateWorkers(workers)
  if (workers > 1L && is.null(seed)) {
    stop("Parallel training requires a fixed seed.", call. = FALSE)
  }
  workers
}

validateWorkers <- function(workers) {
  if (!is.numeric(workers) || length(workers) != 1L || !is.finite(workers) ||
      workers < 1 || workers > .Machine$integer.max || workers != floor(workers)) {
    stop("workers must be a positive integer.", call. = FALSE)
  }
  if (workers > 1L && !canForkWorkers()) {
    stop("Use workers = 1 or run from Rscript on macOS or Linux.", call. = FALSE)
  }
  as.integer(workers)
}

trainingMap <- function(values, workers, fn) {
  workerMap(values, workers, fn, "Training")
}

workerMap <- function(values, workers, fn, stage) {
  cores <- min(length(values), workers)
  if (cores < 2L) return(lapply(values, fn))
  # Training supplies explicit seeds and reporting is deterministic.
  out <- parallel::mclapply(values, fn, mc.cores = cores, mc.set.seed = FALSE,
                            mc.allow.recursive = FALSE)
  for (i in seq_along(out)) {
    if (inherits(out[[i]], "try-error") || is.null(out[[i]])) {
      stop(stage, " worker failed for ", values[i], ": ",
           if (is.null(out[[i]])) "no result" else as.character(out[[i]]),
           call. = FALSE)
    }
  }
  out
}
