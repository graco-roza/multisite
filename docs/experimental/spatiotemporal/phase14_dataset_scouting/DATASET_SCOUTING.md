# Dataset scouting for annual climate and land-cover models

Goal: monitoring series with at least 20 years from 2001 onwards (so MODIS land cover, 2001+, and ERA5 climate apply), many sites over a large area (so climate and land cover differ among sites), the same sites sampled repeatedly with real coordinates, and open access. Everything marked **verified** was checked through the GBIF API on 2026-11-30; everything marked **not verified** comes from search results or my background knowledge and needs a check before use. No data were downloaded in this phase.

## Verified candidates (open, scriptable, no account needed)
Persistence is counted from the locality names GBIF returns for each year 2001-2024; a renamed locality would look like two sites, so these numbers are lower bounds (`gbif_persistence_2001_2024.csv`).

| Dataset | Taxon, country | Years since 2001 | Licence | Localities per year (median) | Sites seen in at least 20 of 24 years | Coordinate precision | Direct archive |
|---|---|---|---|---|---|---|---|
| **Swedish Bird Survey, fixed routes** (10.15468/hd6w0r) | birds, Sweden | 25 (2001-2025) | CC0 | 482 (716 ever) | **201** (361 with at least 15) | public coordinates have 17.7 km uncertainty | gbif.se/ipt/archive.do?r=lu_sft_std |
| **Finnish Winter Bird Census** (laji.fi HR.39) | birds, Finland | 26 (2001-2026) | CC BY 4.0 | 732 (1,988 ever) | **255** (446 with at least 15) | 10 km uncertainty | gbif.laji.fi/archive/HR.39 (84 MB) |
| Swedish Bird Survey, summer points (10.15468/2aajk9) | birds, Sweden | 24 | CC0 | 267 (701 ever) | 78 | 17.7 km | gbif.se/ipt/archive.do?r=lu_sft_spkt |
| Swedish Bird Survey, winter points | birds, Sweden | 24 | CC0 | 290 (832 ever) | 77 | 17.7 km | gbif.se/ipt/archive.do?r=lu_sft_vpkt |
| Finnish line transect censuses, GBIF copy (10.15468/3gyvzy) | birds, Finland | 26 | CC BY 4.0 | 349 (3,071 ever) | only 15 by locality name | 1 km | gbif.laji.fi/archive/HR.61 (52 MB) |
| Swedish Butterfly Monitoring Scheme (SeBMS) | butterflies, Sweden | 20 (2006-2025) | CC0 | 352 (1,235 ever) | 0 within 2001-2024 (49 with at least 15) | 25 m | on GBIF |

Notes:
- Counts need absences constructed from sampling events (the Swedish datasets say so explicitly); check the event table for null visits.
- The 17.7 km coordinate uncertainty of the public Swedish data is fine for ERA5 climate but too coarse for a 5 km land-cover window. Land cover would then need a coarse (for example 25 km) fraction or exact coordinates from the data owner.
- For the Finnish line transects the GBIF copy persists poorly by locality text. The Finnish fixed-route file already used in Phase IX (about 566 routes, 2007-2026, FMI climate and MODIS land cover already joined) is a better route in Finland. It could be extended to 2001 if the owner provides earlier years.

## Candidates that exist but could not be verified or accessed from here
| Dataset | What I found | Blocker or doubt |
|---|---|---|
| **North American Breeding Bird Survey** (USGS 2025 release, 1966-2024, DOI 10.5066/P14SNUV4; ScienceBase item 691cfb53d4be021d1d89b482) | roughly 3,000 routes, route start coordinates, counts per route; open; the largest spatial extent of any candidate | ScienceBase answers scripts with a challenge page (and the USGS site with HTTP 403), which I did not work around. The files need to be downloaded by hand. Persistence per route not checked. |
| Audubon Christmas Bird Count | long series, thousands of circles | access terms not checked |
| UK Butterfly Monitoring Scheme | EIDC site indices by year (2016-2024 releases, open); GBIF copy with 10 million records, CC BY, 2001-2024, site ID with 1 km uncertainty | indices are modelled values; per-visit counts through GBIF; site persistence not checked |
| BioTIME 2.0 | 708 studies, Zenodo record 15222193 with a metadata CSV (`biotime_v2_metadata_15April25.csv`) | Zenodo returned HTTP 403 to scripts earlier; metadata must be saved by hand to screen studies by start year, years, samples and area |
| Swiss Biodiversity Monitoring (BDM, from 2001) | systematic grid over Switzerland; plants, butterflies, birds | data usage agreement required |
| Finnish butterfly monitoring (BMS Finland, since 1999), Finnish moth schemes | exist at SYKE | request or laji.fi account; not checked |
| eBMS (European butterfly transects) | many countries | data licence form |
| Rothamsted Insect Survey moths (open, 1969-2016) | CC BY 4.0 abundance data | ends 2016 and the files may be indices, not per-site counts |
| USDA Forest Inventory and Analysis | tens of thousands of plots, open | plots are remeasured every 5 to 7 years, so only a few visits since 2001, and locations are deliberately fuzzed; it suits spatial change, not annual series |
| NEON | open, standardised | starts 2013, too short |
| NOAA NEFSC bottom trawl, Reef Life Survey | open or restricted | not checked |

## Recommendation for the next step
1. **Swedish Bird Survey fixed routes** as the first scale-up: 25 years, about 480 routes per year, 201 routes with at least 20 years, one national gradient from south to north, open CC0 archive. Add its winter and summer point counts afterwards.
2. **Finnish Winter Bird Census** as the second: 255 persistent sites, open, similar scale.
3. **USGS BBS** has the widest spatial coverage; it needs the manual download.
4. For both Swedish and Finnish data use one climate family (ERA5 annual or seasonal) and treat land cover as region-level fractions at the precision the coordinates allow.
Open question for you: whether to use the Finnish fixed routes you already hold (more precise, 2007-2026) in place of the GBIF copy.
