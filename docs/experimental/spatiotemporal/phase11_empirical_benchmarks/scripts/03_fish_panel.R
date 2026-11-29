# Dataset A: reconstruct the Magurran et al. (2015) sampling frame from DATRAS and save a haul x taxon table.
# Rules (from the paper): quarter 1; valid hauls; drop 1992 and 1995; 35 rectangles with good time series;
# nine 30-minute latitude bands; CPUE = individuals per 1 h tow.
raw <- Sys.getenv("ST11_DIR"); d <- readRDS(file.path(raw, "A_parsed.rds")); hh <- d$hh; hl <- d$hl
hh <- hh[trimws(hh$HaulVal) == "V" & !hh$Year %in% c(1992, 1995), ]
ny <- tapply(hh$Year, hh$StatRec, function(y) length(unique(y)))
# the paper does not list the 35 rectangles in text; the rule below gives exactly 35 (a gap separates 20 from 19 years)
keep <- names(ny)[ny >= 20]; cat("rectangles kept:", length(keep), "\n")
hh <- hh[hh$StatRec %in% keep, ]
hh$row <- as.integer(substr(hh$StatRec, 1, 2)); hh$band_lat <- 35.5 + 0.5 * hh$row
ch <- substr(hh$StatRec, 3, 3); dg <- as.integer(substr(hh$StatRec, 4, 4))
base <- c(A = -44, B = -40, C = -30, D = -20, E = -10, F = 0)[ch]; base[ch == "A"] <- -44 + dg[ch == "A"]
hh$rect_lat <- hh$band_lat + 0.25; hh$rect_lon <- ifelse(ch == "A", base, base + dg) + 0.5
cat("hauls:", nrow(hh), " per rect-year:\n"); print(table(table(paste(hh$StatRec, hh$Year))))
hl <- hl[hl$haul %in% hh$haul, ]
cat("SpecVal:\n"); print(table(hl$SpecVal)); cat("Valid_Aphia<=0:", sum(as.numeric(hl$Valid_Aphia) <= 0, na.rm = TRUE), "\n")
hl$aphia <- as.integer(hl$Valid_Aphia); hl <- hl[!is.na(hl$aphia) & hl$aphia > 0 & hl$TotalNo > 0, ]
cat <- unique(hl[, c("haul", "aphia", "CatIdentifier", "TotalNo")])
x <- aggregate(TotalNo ~ haul + aphia, cat, sum)
x <- merge(x, hh[, c("haul", "HaulDur")]); x$cpue <- x$TotalNo * 60 / x$HaulDur
cat("taxa in the 35 rectangles:", length(unique(x$aphia)), " (paper: 131)\n")
saveRDS(list(hauls = hh, cpue = x[, c("haul", "aphia", "cpue")]), file.path(raw, "A_panel_hauls.rds"))
