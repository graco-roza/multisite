# Taxonomic resolution of every programme: what the records contain, how it varies among sites and years, and the resolution adopted for the finest-resolution analysis.
source("dev/case_studies/tream_haase2023/00_taxonomy.R")
D <- "/Users/graco-roza/Library/CloudStorage/OneDrive-UniversityofHelsinki/Admin/Academic-History/Post-graduation-UERJ/Doutorado/Capitulo IV/benchmark_data/dataset7_tream_bagit/data"
sl <- fread(file.path(D, "TREAM_siteLevel.csv"), encoding = "Latin-1"); sl[, site := as.character(site_id)]; sl[, programme := fifelse(is.na(study_id) | study_id == "", "unassigned", study_id)]
tx <- fread(file.path(D, "TREAM_allTaxa.csv"), encoding = "Latin-1"); setnames(tx, "site_id", "site"); tx[, site := as.character(site)]
tx <- tx[abundance > 0 & !site %in% c("100000309", "100000308") & site %in% sl$site]; tx <- merge(add_ranks(tx), sl[, .(site, programme)], by = "site")
fin <- function(r) r %in% c("genus", "species")
one <- function(g) {
  d <- tx[programme == g]; meta <- sl[programme == g, table(TaxonomicRes)]; ab <- sum(d$abundance)
  sy <- d[, .(fine = sum(abundance[fin(rank_raw)]) / sum(abundance), sp = sum(abundance[rank_raw == "species"]) / sum(abundance)), by = .(site, year)]
  yr <- d[, .(fine = sum(abundance[fin(rank_raw)]) / sum(abundance)), by = year][order(year)]
  si <- d[, .(fine = sum(abundance[fin(rank_raw)]) / sum(abundance)), by = site]
  h <- harmonise_programme(copy(d)); nodes <- h[, .(abundance = sum(abundance)), by = .(node, rank_node)]; fam_all <- uniqueN(h$fam_name); ya <- h[, .(fine = sum(abundance[rank_node %in% c("genus", "species")]) / sum(abundance)), by = year]
  data.table(programme = g, sites = uniqueN(d$site), site_years = uniqueN(d[, .(site, year)]), years = uniqueN(d$year),
    metadata_resolution = paste(names(meta), as.integer(meta), sep = ":", collapse = " "),
    raw_share_species = sum(d$abundance[d$rank_raw == "species"]) / ab, raw_share_genus = sum(d$abundance[d$rank_raw == "genus"]) / ab, raw_share_family_or_group = sum(d$abundance[d$rank_raw %in% c("family", "group")]) / ab,
    raw_fine_share_site_min = min(si$fine), raw_fine_share_site_max = max(si$fine), raw_fine_share_year_min = min(yr$fine), raw_fine_share_year_max = max(yr$fine), raw_fine_share_year_first = yr$fine[1], raw_fine_share_year_last = yr$fine[nrow(yr)],
    mixed_resolution_sites = mean(si$fine > 0 & si$fine < 1), resolution_shifts_over_time = (max(yr$fine) - min(yr$fine)) > 0.25,
    adopted_fine_share_year_min = min(ya$fine), adopted_fine_share_year_max = max(ya$fine),
    taxa_family = fam_all, taxa_finest = nrow(nodes), families_kept_finer = h[!fam_name %in% unique(h[rank_raw %in% c("group", "family"), fam_name]) & rank_raw %in% c("genus", "species"), uniqueN(fam_name)],
    adopted_share_species = nodes[rank_node == "species", sum(abundance)] / ab, adopted_share_genus = nodes[rank_node == "genus", sum(abundance)] / ab, adopted_share_family_or_group = nodes[rank_node %in% c("family", "group"), sum(abundance)] / ab,
    abundance_merged_upward = sum(h[fin(rank_raw) & rank_node %in% c("family", "group", "genus") & rank_node != rank_raw, abundance]) / ab,
    identical_to_family_level = nrow(nodes) == fam_all,
    dominant_adopted_rank = c("species", "genus", "family")[which.max(c(nodes[rank_node == "species", sum(abundance)], nodes[rank_node == "genus", sum(abundance)], nodes[rank_node %in% c("family", "group"), sum(abundance)]))])
}
res <- rbindlist(lapply(sort(unique(tx$programme)), one)); res[, share_taxa_gained := taxa_finest / taxa_family - 1]
dir.create("dev/case_studies/tream_haase2023/results_finest", showWarnings = FALSE); fwrite(res, "dev/case_studies/tream_haase2023/results_finest/taxonomic_resolution_adopted.csv")
print(res[order(-adopted_share_species), .(programme, sites, taxa_family, taxa_finest, sp = round(adopted_share_species, 2), gen = round(adopted_share_genus, 2), fam = round(adopted_share_family_or_group, 2), shifts = resolution_shifts_over_time, same = identical_to_family_level, merged = round(abundance_merged_upward, 3))], nrows = 60)
