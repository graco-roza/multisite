# Dataset 2: one joint model on spatial, temporal and mixed comparisons; Shapley partition of the in-sample R2 by predictor and comparison class.
source("dev/benchmarks/common.R"); B <- "/Users/graco-roza/Library/CloudStorage/OneDrive-UniversityofHelsinki/Admin/Academic-History/Post-graduation-UERJ/Doutorado/Capitulo IV/benchmark_data"; f <- file.path(B, "dataset2_finnish_lake_macrophytes/raw")
mac <- read.csv2(file.path(f, "Lindholm_et_al_2019_Ecography_Macrophytes_1940_2010.csv"), row.names = 1, check.names = FALSE); env <- read.csv2(file.path(f, "Lindholm_et_al_2019_Ecography_Environmental_variables_1940_2010.csv"), row.names = 1, check.names = FALSE)
stopifnot(identical(rownames(mac), rownames(env))); names(env) <- make.names(names(env)); code <- sub(".*(\\d\\d)$", "\\1", rownames(mac)); lake <- sub("(\\d\\d)$", "", rownames(mac))
year <- c("40" = 1940, "70" = 1970, "90" = 1990, "00" = 2000, "10" = 2010)[code]; cat("lakes:", length(unique(lake)), "| decades:", paste(sort(unique(year)), collapse = " "), "| species:", ncol(mac), "| rows:", nrow(mac), "\n")
cat("time-invariant check (max within-lake range): elevation", max(tapply(env$Elevation, lake, function(x) diff(range(x)))), "depth", max(tapply(env$Depth, lake, function(x) diff(range(x)))), "area", round(max(tapply(env$Area, lake, function(x) diff(range(x)))), 3), "\n")
# Data fix: elevation is a fixed lake property, but the 2010s rows hold placeholders (1.0, 0) instead of the lake elevation (e.g. Ahost 98.2-98.3 m in the other decades). Replace every lake-decade value by the median of the lake's plausible values.
bad <- env$Elevation < 20; cat("implausible elevations (< 20 m):", sum(bad), "rows, decades:", paste(sort(unique(year[bad])), collapse = " "), "\n"); env$Elevation <- ave(ifelse(bad, NA, env$Elevation), lake, FUN = function(x) median(x, na.rm = TRUE)); stopifnot(!anyNA(env$Elevation))
comm <- data.frame(site = lake, year = as.numeric(year), mac, check.names = FALSE, row.names = NULL); comm <- comm[rowSums(mac) > 0, ]
pred <- data.frame(site = lake, year = as.numeric(year), pH = env$pH, Secchi = env$Secchi, Agriculture = env$Agriculture, Built_area = env$Built.area, Ditches = env$Ditches, Elevation = env$Elevation, Depth = env$Depth, Area = env$Area)
sp <- data.frame(X = env$X[year == 1940], Y = env$Y[year == 1940], row.names = lake[year == 1940])

cb <- st_combinations(comm, pred, space = sp, space.type = "xy", time = "year", q = 2, budget = 400, seed = 1)
m <- suppressWarnings(st_model(~ pH + Agriculture + Built_area + Secchi + Ditches + Elevation + Depth + Area, cb)); print(m)
p <- st_partition(m); print(p); data.table::fwrite(p$table, "dev/benchmarks/dataset2_finnish_lake_macrophytes/results/partition_by_class.csv")