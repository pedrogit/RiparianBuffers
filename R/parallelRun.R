# Run jobs in separate R processes: packSpat/unpackSpat prepare terra objects for
# transfer, while runJobs starts workers, assigns jobs, handles errors, and cleans
# up. These helpers stay together so objects reach workers safely and only the
# main R process handles results.

# -----------------------------------------------------------------------------
#' Convert terra objects inside a list so they can be saved and sent to workers
#'
#' terra vectors and rasters refer to data held outside R and cannot be saved
#' directly. `terra::wrap` makes them safe to save. Lists, including lists inside
#' other lists, are processed the same way; other objects are returned unchanged.
#'
#' @param x Required object to prepare for transfer. SpatVector/SpatRaster objects
#'   are wrapped; lists other than data frames are processed at every level.
#'   Other objects are unchanged.
# -----------------------------------------------------------------------------
packSpat <- function(x) {
  # Wrap spatial objects, then apply the same conversion inside nested lists.
  # The recursive call visits list contents; data frames and ordinary values
  # are left alone so their structure is not changed during transfer.
  if (inherits(x, c("SpatVector", "SpatRaster"))) {
    return(terra::wrap(x))
  }
  if (is.list(x) && !is.data.frame(x)) {
    return(lapply(x, packSpat))
  }
  x
}

# -----------------------------------------------------------------------------
#' Undo `packSpat` (runs inside the workers)
#'
#' @param x Required object to unpack; PackedSpatVector/PackedSpatRaster objects
#'   are restored; lists other than data frames are processed at every level.
#'   Other objects are unchanged.
# -----------------------------------------------------------------------------
unpackSpat <- function(x) {
  # Restore spatial objects, including those held inside nested lists.
  # This reverses packing after a worker reads the saved shared inputs; the
  # recursive call follows the same list structure without changing data frames.
  if (inherits(x, c("PackedSpatVector", "PackedSpatRaster"))) {
    return(terra::unwrap(x))
  }
  if (is.list(x) && !is.data.frame(x)) {
    return(lapply(x, unpackSpat))
  }
  x
}

# -----------------------------------------------------------------------------
#' Run a list of independent jobs, in this process or in separate R processes
#'
#' Each job is run as `run(ctx, job)`. With `workers = 1` the jobs run here, one
#' after the other. With more workers, that many background R processes are
#' started (package callr). Each worker reads `ctx` once from a file, so the
#' large inputs are not sent again with every job, and the next job goes to
#' whichever worker is free first. Results are handed to `onResult(i, value)` in
#' this process, in the order they finish (not in job order); `onResult` is the
#' only place where shared output, such as the raster file, is written.
#'
#' `helpers` names the module functions that `run` calls; they are copied to
#' the workers, which do not load the module. If a job fails, or a worker
#' process dies, every worker is stopped and the error names the job.
#' Workers use a subdirectory of `tmpDir`, which is removed afterwards.
#'
#' @param jobs Required list describing independent jobs; an empty list
#'   returns invisibly without starting workers or calling onResult.
#'
#' @param run Required function taking (ctx, job) and returning one job's result.
#'   With multiple workers, its environment is set to the worker global environment.
#'
#' @param ctx Required shared inputs, passed directly when using one worker or
#'   prepared for transfer and saved once for each worker to load.
#'
#' @param helpers Character vector of helper function names to copy from the
#'   module environment (also searching enclosing environments); defaults to character().
#'   unpackSpat is always included when workers are started.
#'
#' @param workers Worker count, converted to integer and limited to length(jobs);
#'   defaults to 1L. Values at most one run jobs here; larger values require callr.
#'
#' @param tmpDir Required directory path for a disposable worker subdirectory and
#'   shared-input RDS file; created if needed and unused with one worker. Only the
#'   disposable subdirectory is removed afterwards, not tmpDir itself.
#'
#' @param onResult Required function run in the main R process, taking (i, value),
#'   where i is the job's position starting at 1. Called in job order with one
#'   worker, and in completion order with multiple workers.
#'
#' @param what Character label used with a job index in worker failure messages;
#'   defaults to "job".
# -----------------------------------------------------------------------------
runJobs <- function(
  jobs,
  run,
  ctx,
  helpers = character(),
  workers = 1L,
  tmpDir,
  onResult,
  what = "job"
) {
  # Overall sequence: use the current process for serial work, or prepare shared
  # inputs and functions, start workers, then dispatch and collect their jobs.
  # Only this process calls onResult, including when jobs finish out of order.
  # Skip empty job lists; with one worker, run and collect each result here.
  n <- length(jobs)
  if (!n) {
    return(invisible(NULL))
  }
  workers <- min(as.integer(workers), n)
  if (workers <= 1L) {
    for (i in seq_len(n)) {
      onResult(i, run(ctx, jobs[[i]]))
    }
    return(invisible(NULL))
  }
  if (!requireNamespace("callr", quietly = TRUE)) {
    stop("Running with workers > 1 requires package 'callr'.")
  }
  # Workers do not load the module, so copy the functions they need. Reset each
  # function environment to avoid also sending all its surrounding objects.
  # Named helpers are looked up where runJobs was defined, including enclosing
  # environments; unpackSpat is needed even if the caller named no helpers.
  fns <- mget(unique(c(helpers, "unpackSpat")), envir = environment(runJobs), inherits = TRUE)
  fns <- lapply(fns, function(f) {
    environment(f) <- globalenv()
    f
  })
  runFn <- run
  environment(runFn) <- globalenv()
  # The next two functions are worker entry points defined here for later calls.
  # Defining them does not start a worker or run a job.
  # -----------------------------------------------------------------------------
  #' Set up one worker's helper functions and shared inputs
  #'
  #' @param ctxFile Required path to the shared-input RDS prepared by runJobs.
  #'
  #' @param fns Required named list of functions installed in the worker's global
  #'   environment, including unpackSpat.
  #'
  #' @param runFn Required job function installed as .rb_run; receives (ctx, job).
  # -----------------------------------------------------------------------------
  startFn <- function(ctxFile, fns, runFn) {
    # Install helper functions and the job function, then restore shared inputs.
    # Each worker reads the same saved context once and keeps its own copy for
    # later jobs; the job function finds both inputs and helpers in globalenv().
    list2env(fns, globalenv())
    assign(".rb_run", runFn, globalenv())
    assign(".rb_ctx", unpackSpat(readRDS(ctxFile)), globalenv())
    invisible(TRUE)
  }
  # -----------------------------------------------------------------------------
  #' Run a job using the inputs already loaded by the worker
  #'
  #' @param job Required description of one job, passed unchanged to .rb_run
  #'   with the worker's shared inputs in .rb_ctx.
  # -----------------------------------------------------------------------------
  jobFn <- function(job) {
    # Look up the worker's installed function and context, then pass this job to it.
    get(".rb_run", globalenv())(get(".rb_ctx", globalenv()), job)
  }
  # End of these worker entry-point definitions. Setting their environments
  # keeps their transfer independent of this function's surrounding state.
  environment(startFn) <- globalenv()
  environment(jobFn) <- globalenv()

  # Give workers their own temporary directory and remove it after stopping them.
  dir.create(tmpDir, recursive = TRUE, showWarnings = FALSE)
  work <- tempfile("riparian_workers_", tmpdir = tmpDir)
  dir.create(work)
  sessions <- list()
  # Register cleanup before starting sessions, so errors during startup or jobs
  # still stop any sessions already created and remove their temporary directory.
  on.exit(
    {
      for (s in sessions) {
        try(s$kill(), silent = TRUE)
      }
      unlink(work, recursive = TRUE)
    },
    add = TRUE
  )
  # Save shared inputs once and direct each worker's temporary files here.
  # packSpat makes terra objects safe for RDS; workers unwrap them at startup,
  # rather than repeatedly sending large spatial inputs with each job.
  ctxFile <- file.path(work, "ctx.rds")
  saveRDS(packSpat(ctx), ctxFile)
  options <- callr::r_session_options(
    env = c(callr::rcmd_safe_env(), TEMP = work, TMP = work, TMPDIR = work)
  )
  # Define an error-reporting helper for startup and job responses; it is called
  # below only if a worker reports failure, not when this definition is reached.
  # -----------------------------------------------------------------------------
  #' Raise a labelled error from an unsuccessful worker response
  #'
  #' @param r Required response list from a callr session's read method; its error
  #'   object (preferably its parent error) or message supplies the failure reason.
  #'
  #' @param label Required character prefix identifying the worker and startup
  #'   step or job number; placed before the reason without showing the R call.
  # -----------------------------------------------------------------------------
  failure <- function(r, label) {
    # Prefer the underlying error message when callr provides one.
    e <- r$error
    reason <- if (!is.null(e$parent)) {
      conditionMessage(e$parent)
    } else if (!is.null(e)) {
      conditionMessage(e)
    } else {
      r$message
    }
    stop(label, ": ", reason, call. = FALSE)
  }
  for (w in seq_len(workers)) {
    # callr waits only 3 s by default for a worker to start, which is too short
    # on a busy machine or with many workers.
    sessions[[w]] <- callr::r_session$new(options, wait = TRUE, wait_timeout = 120000)
    # This calls the earlier startFn definition in the new worker.
    sessions[[w]]$call(startFn, list(ctxFile, fns, runFn))
  }
  # Every worker loads the inputs at the same time; wait for all of them.
  for (w in seq_len(workers)) {
    sessions[[w]]$poll_process(-1)
    r <- sessions[[w]]$read()
    if (!is.null(r$error) || !identical(r$code, 200L)) {
      failure(r, paste0("Worker ", w, " could not load its inputs"))
    }
  }
  # Track each worker's current job and send new jobs to idle workers.
  # running maps worker positions to original job indices; nextJob identifies
  # the next unassigned job, and finished counts results handled by the caller.
  running <- rep(NA_integer_, workers)
  nextJob <- 1L
  finished <- 0L
  while (finished < n) {
    for (w in seq_len(workers)) {
      if (is.na(running[w]) && nextJob <= n) {
        sessions[[w]]$call(jobFn, list(jobs[[nextJob]]))
        running[w] <- nextJob
        nextJob <- nextJob + 1L
      }
    }
    # Collect completed jobs here, where shared outputs can be written safely.
    progressed <- FALSE
    for (w in which(!is.na(running))) {
      if (!identical(sessions[[w]]$poll_process(0), "ready")) {
        next
      }
      r <- sessions[[w]]$read()
      i <- running[w]
      running[w] <- NA_integer_
      # Preserve the original index before reusing this worker, so errors and
      # onResult refer to the completed job rather than its replacement.
      label <- paste0("Worker ", w, " failed on ", what, " ", i)
      if (!is.null(r$error) || !identical(r$code, 200L)) {
        failure(r, label)
      }
      # Give this worker its next job before spending time on the result.
      if (nextJob <= n) {
        sessions[[w]]$call(jobFn, list(jobs[[nextJob]]))
        running[w] <- nextJob
        nextJob <- nextJob + 1L
      }
      onResult(i, r$result)
      finished <- finished + 1L
      progressed <- TRUE
    }
    # Pause briefly when no results are ready rather than checking continuously.
    if (!progressed) {
      Sys.sleep(0.1)
    }
  }
  invisible(NULL)
}
