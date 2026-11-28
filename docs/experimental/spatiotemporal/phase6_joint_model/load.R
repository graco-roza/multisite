st6_load <- function(path = "docs/experimental/spatiotemporal", envir = parent.frame(),
                     cache = tempdir()) {
  sys.source(file.path(path, "phase5_model", "load.R"), envir)
  envir$st5_load(path, envir, cache)
  here <- file.path(path, "phase6_joint_model", "R")
  Rcpp::sourceCpp(file.path(here, "kernel.cpp"), cacheDir = cache, env = envir)
  for (name in c("combinations", "responses", "design", "model", "validation", "process", "simulate", "local"))
    sys.source(file.path(here, paste0(name, ".R")), envir)
  invisible(path)
}
