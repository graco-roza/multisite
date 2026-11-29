suppressMessages(source("docs/experimental/spatiotemporal/phase6_joint_model/scripts/common.R"))
root <- file.path(base, "phase7_dynamic_components")
for (f in c("components", "model", "simulate")) source(file.path(root, "R", paste0(f, ".R")))
save7 <- function(x, name) data.table::fwrite(x, file.path(root, "results", paste0(name, ".csv")), na = "NA")
