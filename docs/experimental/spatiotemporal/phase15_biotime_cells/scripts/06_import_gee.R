# Import the Earth Engine export (p15_cell_year_environment.csv; id = 0-based row of the cell table written from p15_regions.rds) into the climate and land-cover tables used by 03_run_joint.R.
suppressMessages(library(data.table)); D <- Sys.getenv("P15_DIR"); out <- "docs/experimental/spatiotemporal/phase15_biotime_cells/results/"
cells <- fread(file.path(D, "cells.csv")); cells[, `:=`(id0 = .I - 1L, regional_level = sub("\\|.*", "", id), site = sub("^[^|]*\\|", "", id))]
g <- fread(Sys.getenv("P15_GEE_CSV")); g <- merge(g, cells[, .(id = id0, regional_level, site)], by = "id")
fwrite(g[is.finite(temperature) & is.finite(precipitation), .(regional_level, site, year, temperature, precipitation)], paste0(out, "climate_cell_year.csv"))
fwrite(g[is.finite(woody) & is.finite(human), .(regional_level, site, year, woody, human)], paste0(out, "landcover_cell_year.csv"))
cat("cells:", uniqueN(g[, .(regional_level, site)]), " rows:", nrow(g), "\n"); print(g[, .(cells = uniqueN(site), woody_sd_median = median(tapply(woody, site, sd), na.rm = TRUE), human_sd_median = median(tapply(human, site, sd), na.rm = TRUE)), regional_level])
