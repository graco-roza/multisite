# Build the haul table and the haul x taxon CPUE table (individuals per 1-h tow) for dataset A.
source("phase11_empirical_benchmarks/R/fish_prep.R")
d <- st11_fish_prep(); hh <- d$hh; hl <- d$hl
cat("HH rows", nrow(hh), " HL rows", nrow(hl), "\n")
print(table(hh$Year, hh$HaulVal)[, ])
print(table(hh$DataType)); print(table(hh$Gear)); print(table(hl$SpecCodeType)); print(table(hl$DataType))
cat("temperature missing (SurTemp,BotTemp):", mean(hh$SurTemp < -8), mean(hh$BotTemp < -8), "\n")
saveRDS(d, file.path(Sys.getenv("ST11_DIR"), "A_parsed.rds"))
