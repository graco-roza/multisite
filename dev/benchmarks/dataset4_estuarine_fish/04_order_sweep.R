# Zeta-order sweep, fish.
source("dev/benchmarks/common.R")
B <- "/Users/graco-roza/Library/CloudStorage/OneDrive-UniversityofHelsinki/Admin/Academic-History/Post-graduation-UERJ/Doutorado/Capitulo IV/benchmark_data"; out <- "dev/benchmarks/dataset4_estuarine_fish/results"; fg <- file.path(out, "figures")
d <- fread(file.path(B, "dataset4_estuarine_fish/raw/Fish_Community_Data.csv")); setnames(d, "Scientific Name", "species"); d[, seine := ifelse(Gear == 160, "large", "small")]
ev <- unique(d[, .(Reference, Year, Group, seine, Latitude, Longitude, temperature = Temperature, salinity = Salinity, DO, pH, conductivity = Conductivity)]); K <- c(small = 5L, large = 3L)
site <- function(g) sprintf("G%02d", g); region <- function(g) ifelse(g <= 10, "South", ifelse(g <= 19, "Central", "North"))
sp <- as.data.frame(ev[, .(lon = mean(Longitude), lat = mean(Latitude)), by = Group][order(Group)]); rownames(sp) <- site(sp$Group); sp$Group <- NULL
# ---- (1a) environmental trends, all events (published: +0.92 C, +9.35 ppt, -0.14 mg/L over 1997-2017) ----
gym <- ev[, .(temperature = mean(temperature, na.rm = TRUE), salinity = mean(salinity, na.rm = TRUE), DO = mean(DO, na.rm = TRUE)), by = .(Group, Year)]; ym <- gym[, .(temperature = mean(temperature), salinity = mean(salinity), DO = mean(DO)), by = Year]
tr0 <- rbindlist(lapply(c("temperature", "salinity", "DO"), function(v) { f <- lm(ym[[v]] ~ I(Year - 1997), ym); data.table(variable = v, change_1997_2017 = coef(f)[2] * 20, published = c(temperature = 0.92, salinity = 9.35, DO = -0.14)[[v]]) })); print(tr0); fwrite(tr0, file.path(out, "published_environment_trends_reproduction.csv"))
cat("correlation of salinity and conductivity (event level):", round(cor(ev$salinity, ev$conductivity, use = "complete.obs"), 3), "| temperature vs DO:", round(cor(ev$temperature, ev$DO, use = "complete.obs"), 3), "\n")
# ---- harmonised communities ----
mk <- function(s, seed = 1) { set.seed(seed); e <- ev[seine == s]; ne <- e[, .N, by = .(Group, Year)]; ok <- ne[N >= K[[s]]]; e2 <- merge(e, ok[, .(Group, Year)], by = c("Group", "Year")); sub <- e2[, .SD[sample(.N, K[[s]])], by = .(Group, Year)]
  x <- merge(d[seine == s, .(Reference, species, Count)], sub[, .(Reference, Group, Year)], by = "Reference"); cm <- dcast(x[, .(Count = sum(Count)), by = .(Group, Year, species)], Group + Year ~ species, value.var = "Count", fill = 0)
  pred <- e[, .(temperature = mean(temperature, na.rm = TRUE), salinity = mean(salinity, na.rm = TRUE), DO = mean(DO, na.rm = TRUE), pH = mean(pH, na.rm = TRUE), conductivity = mean(conductivity, na.rm = TRUE)), by = .(Group, Year)]; pred <- merge(cm[, .(Group, Year)], pred, by = c("Group", "Year"))
  list(comm = data.frame(site = site(cm$Group), year = cm$Year, as.data.frame(cm[, !c("Group", "Year")]), check.names = FALSE), pred = data.frame(site = site(pred$Group), year = pred$Year, as.data.frame(pred[, -(1:2)])), n = nrow(cm), groupyears_possible = nrow(ne)) }
D <- lapply(c(small = "small", large = "large"), mk); for (s in names(D)) cat(s, "seines: rarefied to", K[[s]], "events | group-years kept:", D[[s]]$n, "of", D[[s]]$groupyears_possible, "with events\n")
o <- "dev/benchmarks/dataset4_estuarine_fish/results"; reg <- setNames(region(as.integer(sub("G", "", rownames(sp)))), rownames(sp))
for (s in names(D)) order_sweep(paste0("fish_", s), D[[s]]$comm, D[[s]]$pred, sp, "lonlat", time = "year", budget = 500, out = o)
