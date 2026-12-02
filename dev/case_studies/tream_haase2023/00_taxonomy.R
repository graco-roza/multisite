# Taxonomic resolution of TREAM records and the harmonised ("finest consistent") community used by the finest-resolution analysis.
# Record rank, from the three taxonomic columns (Family, Genus/group, species):
#   group    : Family blank (only the major group is given)
#   family   : Genus/group equals the family name, or "Gen. sp." (suprageneric groups such as subfamilies or tribes are treated as family-level)
#   genus    : species is "sp." (also "sp. Ad.", "sp. Lv.") or a species complex written "a/b"
#   species  : a species epithet; life-stage and subspecies suffixes (" Ad.", " Lv.", " ssp.") are removed so stages of one species are one taxon
# Harmonisation (done separately for each programme, over all its sites and years): a family that has at least one family-level (or group-level) record anywhere in the programme is
# kept at family level everywhere, and a genus that has at least one genus-level record is kept at genus level everywhere. Finer records of that lineage are merged into it, so no
# individual is counted twice and a change in how finely a lineage was identified cannot appear as a change in composition. Lineages that are identified to species wherever they occur stay at species level.
suppressMessages(library(data.table))
add_ranks <- function(tx) {
  g <- tx[["Genus/group"]]; if (is.null(g)) g <- tx$genus; f <- tx$Family; sp <- tx$species
  g[is.na(g)] <- ""; f[is.na(f)] <- ""; sp[is.na(sp)] <- ""
  spc <- trimws(sub(" (ssp\\.|Ad\\.|Lv\\.)$", "", sp)); spc <- trimws(sub(" (ssp\\.|Ad\\.|Lv\\.)$", "", spc))
  rk <- fifelse(f == "", "group", fifelse(g == f | g == "" | spc %in% c("Gen. sp.", ""), "family", fifelse(spc %in% c("sp.") | grepl("/", spc, fixed = TRUE), "genus", "species")))
  tx[, `:=`(fam_name = fifelse(f == "", Group, f), gen_name = g, epithet = spc, rank_raw = rk)]
  tx[rank_raw == "species" & epithet %in% c("sp.", "Gen. sp."), rank_raw := "genus"]
  tx
}
harmonise_programme <- function(d) {                   # d: records of one programme with fam_name, gen_name, epithet, rank_raw
  coarse_fam <- unique(d[rank_raw %in% c("group", "family"), fam_name])
  d[, node := fam_name]
  d[rank_raw %in% c("genus", "species") & !fam_name %in% coarse_fam, node := paste(fam_name, gen_name, sep = "|")]
  coarse_gen <- unique(d[rank_raw == "genus" & !fam_name %in% coarse_fam, paste(fam_name, gen_name, sep = "|")])
  d[rank_raw == "species" & !fam_name %in% coarse_fam & !paste(fam_name, gen_name, sep = "|") %in% coarse_gen, node := paste(fam_name, gen_name, epithet, sep = "|")]
  d[, rank_node := fifelse(node == fam_name, fifelse(rank_raw == "group", "group", "family"), fifelse(grepl("|", node, fixed = TRUE) & lengths(regmatches(node, gregexpr("|", node, fixed = TRUE))) == 2L, "species", "genus"))]
  d
}
