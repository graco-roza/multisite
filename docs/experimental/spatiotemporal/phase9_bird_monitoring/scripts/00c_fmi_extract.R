# FMI 1 km daily grid (Netcdf/Tday, Netcdf/RRday): breeding-season (1 May - 31 Jul) mean temperature and total rainfall in 3 km circles around the route centroids.
# Usage: Rscript 00c_fmi_extract.R <netcdf file> <Tday|RRday> <centroids.csv> <output.csv>. Downloading is done by 00d_fmi_run.sh.
suppressMessages({library(terra); library(data.table)}); a <- commandArgs(TRUE)
r <- rast(a[1], subds = a[2]); d <- time(r); y <- as.integer(format(d[1], "%Y")); keep <- which(format(d, "%m") %in% c("05", "06", "07"))
x <- fread(a[3]); v <- vect(x, geom = c("lon", "lat"), crs = "EPSG:4326"); v <- buffer(project(v, crs(r)), 3000)
m <- extract(r[[keep]], v, fun = mean, na.rm = TRUE, ID = FALSE); m <- as.matrix(m)
val <- if (a[2] == "Tday") rowMeans(m, na.rm = TRUE) else rowSums(m, na.rm = TRUE); val[rowSums(is.finite(m)) == 0] <- NA
o <- data.table(vakio = x$vakio, year = y, variable = a[2], value = val, days = length(keep), unit = units(r)[1]); fwrite(o, a[4], append = file.exists(a[4]))
cat(a[2], y, "routes with value", sum(is.finite(val)), "of", length(val), "\n")
