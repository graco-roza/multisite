# Dataset A: DATRAS Scottish West Coast Survey (SWC-IBTS), quarter 1, 1985-2013.
# From 2011 DATRAS files the same survey under the code SCOWCGFS (SWC-IBTS holds 1985-2010).
# Raw XML goes to ST11_DIR/A (never committed); only the manifest (URL, hash, date) is committed.
raw <- file.path(Sys.getenv("ST11_DIR", "raw"), "A"); dir.create(raw, recursive = TRUE, showWarnings = FALSE)
man <- list()
for (what in c("HH", "HL")) for (yr in 1985:2013) {
  sv <- if (yr >= 2011) "SCOWCGFS" else "SWC-IBTS"
  f <- file.path(raw, sprintf("%s_%s_Q1_%d.xml", what, sv, yr))
  u <- sprintf("https://datras.ices.dk/WebServices/DATRASWebService.asmx/get%sdata?survey=%s&year=%d&quarter=1", what, sv, yr)
  if (!file.exists(f) || file.size(f) < 500) {
    ok <- try(download.file(u, f, quiet = TRUE, mode = "wb", method = "curl", extra = "-A Mozilla/5.0 --max-time 300"), silent = TRUE)
  }
  man[[length(man) + 1]] <- data.frame(dataset = "A", file = basename(f), url = u,
    bytes = file.size(f), md5 = unname(tools::md5sum(f)), accessed = format(Sys.Date()))
}
man <- do.call(rbind, man)
write.csv(man, file.path("phase11_empirical_benchmarks", "data_manifest", "A_datras_manifest.csv"), row.names = FALSE)
print(table(man$what <- substr(man$file, 1, 2), man$bytes > 500))
