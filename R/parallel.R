# Running independent pieces of work on several cores.

# Number of cores to use: `cores = 0` means all detected.
check_cores <- function(cores) {
  if (length(cores) != 1 || is.na(cores) || cores < 0 ||
      cores != round(cores)) {
    stop("`cores` must be a whole number, 0 for all cores.", call. = FALSE)
  }
  if (cores == 0) cores <- max(1L, parallel::detectCores(), na.rm = TRUE)
  as.integer(cores)
}

# lapply() over `X` on `cores` cores: forked processes on Unix and macOS,
# a socket cluster on Windows. Results come back in order and do not
# depend on the number of cores, since no random numbers are drawn inside.
par_lapply <- function(X, FUN, cores = 1) {
  if (cores <= 1 || length(X) < 2) return(lapply(X, FUN))
  cores <- min(cores, length(X))
  if (.Platform$OS.type == "windows") {
    cl <- parallel::makePSOCKcluster(cores)
    on.exit(parallel::stopCluster(cl))
    return(parallel::parLapply(cl, X, FUN))
  }
  out <- parallel::mclapply(X, FUN, mc.cores = cores)
  failed <- vapply(out, inherits, logical(1), "try-error")
  if (any(failed)) {
    stop("A parallel job failed: ", conditionMessage(
      attr(out[[which(failed)[1]]], "condition")), call. = FALSE)
  }
  out
}
