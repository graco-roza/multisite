# Source-database assignment from BioTIME metadata (title, data source), fixed before analysis. Studies that share a database share a cluster.
st17_source <- function(title, data_source = "") {
  t <- title; root <- trimws(sub("\\s*\\([^)]*\\)\\s*$", "", t))
  fifelse(grepl("NFPD", t), "NFPD freshwater fish (Environment Agency)",
  fifelse(grepl("fish and crayfish species", t), "French river fish database (ASPE)",
  fifelse(grepl("BioNet", t), "BioNet Biological Assessment Database",
  fifelse(grepl("New Zealand Freshwater Fish", t), "NIWA freshwater fish database",
  fifelse(grepl("Environmental Change Network", t), "UK Environmental Change Network",
  fifelse(grepl("Swedish Bird Survey", t), "Swedish Bird Survey",
  fifelse(grepl("Monitoring site 1000|Village survey|wandering beetles", t) | grepl("Biodiversity Center", data_source), "Japan Monitoring Sites 1000",
  fifelse(grepl("Upper San Francisco Estuary", t), "Upper San Francisco Estuary zooplankton",
  fifelse(grepl("Three Parks Savanna", t), "Three Parks Savanna plots",
  fifelse(grepl("LWF Swiss", t), "Swiss LWF forest monitoring", root)))))))))) }
