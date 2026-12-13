# brownApples: replication script
# -----------------------------------------------------------------------------
# Re-estimates any model from the brownApples playground with the R package
# fixest. Run it once, then call fa_model() with the choices you made on the
# page (each result on the page shows the matching call).
#
#   install.packages(c("fixest", "jsonlite"))   # once
#   source("replicate.R")
#   fa_model("sf_apples", level = "BTW", fe = c("st", "year"), se = "cl_st")
#
# The script reads data.json and state.json from the working folder if they
# are there, and otherwise downloads them from the site.

library(fixest)
library(jsonlite)

BASE <- "https://bcastanho.github.io/brownapples/"
get_data <- function(f) fromJSON(if (file.exists(f)) f else paste0(BASE, f))

district <- as.data.frame(get_data("data.json"))   # 400 districts x 4 federal elections = 1,600 rows
state    <- as.data.frame(get_data("state.json"))  # 16 states x Bundestag and Landtag elections

district$st <- substr(district$ags, 1, 2)           # state code from the district key
district$sy <- paste(district$st, district$year, sep = "_")

# -----------------------------------------------------------------------------
# Where the data come from, and how they were built
# -----------------------------------------------------------------------------
# Outcome: AfD second-vote share (%), valid votes as weights.
#   GERDA, German Election Database (Heddesheimer, Hilbig, Sichart & Wiedemann
#   2025, Scientific Data 12: 618), https://doi.org/10.7910/DVN/MD1E0J (CC0).
#   District level: municipal Bundestag results 2013, 2017, 2021, 2025,
#   harmonised to 2025 district boundaries and summed to the 400 districts.
#   State level: Bundestag results summed to states; Landtag results summed
#   from municipalities to states (38 elections, Hessen 2013 to Hamburg 2025).
#
# District predictors (Regionaldatenbank Deutschland, dl-de/by-2-0,
#   https://www.regionalstatistik.de/genesis/online?operation=table&code=<table>).
#   Elections 2013, 2017 and 2021 use that year's data; February 2025 uses 2024.
#   Counts are divided by the district population on 31 December (12411-01-01-4).
#   2013 data for districts merged since then are summed: Goettingen (03152) and
#   Osterode am Harz (03156) into 03159, Eisenach (16056) into 16063.
#     y_wheat, y_potato, y_rapeseed   41241-01-03-4  yields, dt/ha (suppressed where little is grown)
#     cemetery_m2                     33111-01-01-4 (2013), 33111-02-01-4 (2017, 2021), 33111-02-02-4 (2024)
#                                     land use "Friedhof", m2 per inhabitant; the survey moved to the
#                                     ALKIS cadastre in 2016, so 2013 uses the old classification
#     marr_june                       12611-02-01-4  marriages in June, % of the year's marriages
#     waste_*                         32121-01-02-4  household waste, kg per inhabitant
#     tour_nights, tour_beds          45412-01-02-4 (to 2017), 45412-01-03-4 (from 2018)
#     acc_total, acc_killed, acc_injured  46241-01-03-4 (to 2017), 46241-01-04-4 (from 2018)
#     birth_rate, birth_dec, birth_capricorn  12612-03-01-4  births by month
#     pop_k                           12411-01-01-4  population, 1,000s
#   Social-science covariates: INKAR 2025 (BBSR Bonn, https://www.inkar.de), via
#   the gerda R package; latest available year (2022 or 2023) for the 2025 election:
#     unemployment_rate, youth_unemployment_rate, gdp_per_capita, share_low_income_hh,
#     share_foreign, median_age, share_abitur, share_secondary_sector
#   east: 1 for the five eastern states and Berlin.
#
# State predictors (GENESIS-Online, Destatis, dl-de/by-2-0,
#   https://www-genesis.destatis.de/datenbank/online/table/<table>).
#   Every election is matched to the previous calendar year, so the harvest is in
#   before the vote. Harvests are tonnes per 1,000 inhabitants.
#     sf_apples, sf_pears, sf_sweetcherry, sf_sourcherry, sf_plums, sf_mirabelle  41243-0010
#     sa_*  (20 apple varieties, e.g. sa_elst = Elstar, sa_brae = Braeburn)       41243-0012
#     sy_wheat, sy_potato   41241-0010  yields, dt/ha
#     unemp                 13211-0007  unemployment rate
#     pop_m                 12411-0010  population, millions
#     gdp_per_capita, share_foreign, share_abitur: INKAR district values averaged
#     to states with population weights.
#   cycle: election period (2013-16, 2017-20, 2021-25), the time fixed effect for
#   Landtag elections, which fall in different years in different states.
#
# The Python scripts that built both files from the raw downloads are in the
# GitHub repository: https://github.com/bcastanho/brownapples

# -----------------------------------------------------------------------------
# The model
# -----------------------------------------------------------------------------
fa_model <- function(focal,
                     controls = character(0),
                     level    = c("BTW", "LTW", "kreis"),   # states at Bundestag / Landtag elections, or districts
                     fe       = NULL,                       # kreis: ags, year, st, sy; states: st, year, cycle
                     se       = NULL,                       # iid, hc1, cl_ags (kreis only), cl_st
                     sample   = "all",                      # all, west, east, rural (kreis only)
                     years    = c(2013, 2017, 2021, 2025),  # kreis only
                     tx       = "raw",                      # raw, z (per SD), log
                     logy     = FALSE,                      # log of AfD share as outcome
                     weights  = FALSE) {                    # weight by valid votes
  level <- match.arg(level)
  if (is.null(fe)) fe <- if (level == "kreis") c("ags", "year") else if (level == "BTW") c("st", "year") else c("st", "cycle")
  if (is.null(se)) se <- if (level == "kreis") "cl_ags" else "cl_st"

  d <- if (level == "kreis") district else state[state$elec == level, ]
  if (level == "kreis") d <- d[d$year %in% years, ]
  if (sample == "west") d <- d[d$east == 0, ]
  if (sample == "east") d <- d[d$east == 1, ]
  if (sample == "rural" && level == "kreis")
    d <- d[grepl("Kreis", d$name) & !grepl("kreisfreie Stadt", d$name), ]

  vars <- c(focal, controls)
  d <- d[!is.na(d$afd_share) & complete.cases(d[, vars, drop = FALSE]), ]
  if (tx == "log") for (v in setdiff(vars, "east")) { d <- d[d[[v]] > 0, ]; d[[v]] <- log(d[[v]]) }
  # standardised on the estimation sample, before singletons are dropped (as on the page)
  if (tx == "z") for (v in setdiff(vars, "east")) d[[v]] <- (d[[v]] - mean(d[[v]])) / sd(d[[v]])
  d$y <- if (logy) log(d$afd_share) else d$afd_share

  rhs <- paste(vars, collapse = " + ")
  fml <- as.formula(if (length(fe)) paste("y ~", rhs, "|", paste(fe, collapse = " + ")) else paste("y ~", rhs))
  vc  <- switch(se, iid = "iid", hc1 = "hetero", cl_ags = ~ags, cl_st = ~st)

  feols(fml, data = d, weights = if (weights) ~valid_votes else NULL,
        vcov = vc, fixef.rm = "singleton")
}

# -----------------------------------------------------------------------------
# Examples
# -----------------------------------------------------------------------------
if (sys.nframe() == 0L || interactive()) {
  etable(
    fa_model("sf_apples", level = "BTW"),                                   # the page's default
    fa_model("sa_brae", level = "LTW", se = "hc1"),                         # Braeburn, Landtag elections
    fa_model("y_wheat", level = "kreis"),                                   # districts, district + year FE
    fa_model("y_wheat", level = "kreis", fe = c("ags", "sy")),              # ... with state x year FE
    fa_model("cemetery_m2", controls = c("unemployment_rate", "gdp_per_capita"), level = "kreis")
  )
}
