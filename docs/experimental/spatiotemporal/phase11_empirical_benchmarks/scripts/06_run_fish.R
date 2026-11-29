# Dataset A: ST-MS-GDUM on rectangle-year communities (1 haul per unit), orders 2,3,4,6, incidence and relative abundance.
source("docs/experimental/spatiotemporal/phase8_dynamic_zeta/scripts/common.R")
for (f in Sys.glob("docs/experimental/spatiotemporal/phase11_empirical_benchmarks/R/*.R")) if (!grepl("fish_prep", f)) source(f)
orders <- as.integer(strsplit(Sys.getenv("ST11_ORDERS", "2,3,4,6"), ",")[[1]]); seed <- as.integer(Sys.getenv("ST11_SEED", "1"))
a <- st11_fish_input(k = 1L, seed = seed); core <- st11_fish_input(k = 1L, seed = seed, min_years = 25L)
cat("units", nrow(a$p$x), "sites", length(a$p$sites), "years", length(a$p$times), "taxa", ncol(a$p$x), "dropped(no SST/empty)", a$dropped, "\n")
st11_bench(a$p, a$coords, if (seed == 1L) "A" else paste0("A_seed", seed), orders = orders, core = core$p, lags = c(1, 10, 20), budget = as.integer(Sys.getenv("ST11_BUDGET", "400")),
           validate = Sys.getenv("ST11_VALIDATE", "1") == "1", joint = Sys.getenv("ST11_JOINT", "1") == "1")
