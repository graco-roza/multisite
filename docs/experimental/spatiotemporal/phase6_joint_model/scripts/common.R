base <- "docs/experimental/spatiotemporal"
phase <- file.path(base, "phase6_joint_model")
source(file.path(phase, "load.R"))
cache <- file.path(phase, ".cpp-cache")
dir.create(cache, showWarnings = FALSE)
st6_load(base, cache = cache)
write_result <- function(x, name) data.table::fwrite(x, file.path(phase, "results", paste0(name, ".csv")), na = "NA")
read_result <- function(name) as.data.frame(data.table::fread(file.path(phase, "results", paste0(name, ".csv"))))
bind_rows <- function(x) as.data.frame(data.table::rbindlist(x, fill = TRUE, use.names = TRUE))
workers <- as.integer(Sys.getenv("ST6_WORKERS", "6"))
reps <- as.integer(Sys.getenv("ST6_REPS", "100"))
run_tasks <- function(n, f) {
  res <- if (workers > 1L) parallel::mclapply(seq_len(n), f, mc.cores = workers, mc.preschedule = FALSE) else lapply(seq_len(n), f)
  bad <- vapply(res, inherits, TRUE, "try-error")
  if (any(bad)) stop(sum(bad), " failed tasks. First: ", res[[which(bad)[1]]])
  if (any(vapply(res, is.null, TRUE))) stop("A worker returned nothing.")
  res
}
collect <- function(res, prefix) for (n in unique(unlist(lapply(res, names))))
  write_result(bind_rows(lapply(res, `[[`, n)), paste0(prefix, "_", n))
