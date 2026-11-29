# Parse DATRAS exchange XML (HH haul records, HL length records) into compact tables.
st11_read_xml <- function(f, fields) {
  x <- xml2::read_xml(f); ns <- xml2::xml_ns(x)
  recs <- xml2::xml_children(x)
  out <- lapply(fields, function(k) xml2::xml_text(xml2::xml_find_first(recs, paste0("d1:", k), ns)))
  as.data.frame(setNames(out, fields), stringsAsFactors = FALSE)
}
st11_fish_prep <- function(dir = file.path(Sys.getenv("ST11_DIR"), "A")) {
  hh_f <- c("Survey","Quarter","Ship","Gear","StNo","HaulNo","Year","Month","Day","HaulDur","ShootLat","ShootLong",
            "StatRec","Depth","HaulVal","DayNight","DataType","Distance","SurTemp","BotTemp")
  hl_f <- c("Survey","Quarter","Ship","Gear","StNo","HaulNo","Year","SpecCodeType","SpecCode","SpecVal","TotalNo",
            "CatIdentifier","SubFactor","HLNoAtLngt","DataType","Valid_Aphia")
  hh <- do.call(rbind, lapply(list.files(dir, "^HH_.*xml$", full.names = TRUE), st11_read_xml, fields = hh_f))
  hl <- do.call(rbind, lapply(list.files(dir, "^HL_.*xml$", full.names = TRUE), st11_read_xml, fields = hl_f))
  num <- c("Quarter","Year","Month","Day","HaulDur","ShootLat","ShootLong","Depth","Distance","SurTemp","BotTemp")
  for (k in num) hh[[k]] <- as.numeric(hh[[k]])
  for (k in c("TotalNo","SubFactor","HLNoAtLngt")) hl[[k]] <- as.numeric(hl[[k]])
  hh$haul <- paste(hh$Year, trimws(hh$Ship), trimws(hh$Gear), trimws(hh$StNo), hh$HaulNo, sep = "_")
  hl$haul <- paste(hl$Year, trimws(hl$Ship), trimws(hl$Gear), trimws(hl$StNo), hl$HaulNo, sep = "_")
  list(hh = hh, hl = hl)
}
