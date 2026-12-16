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
  if (workers > 1L) {
    if (.Platform$OS.type != "unix" || interactive() || .Platform$GUI == "AQUA") {
      stop("Use workers = 1 or run from Rscript on macOS or Linux.", call. = FALSE)
    }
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
