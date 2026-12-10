# Data loading, taxonomic levels, temporal bins and point estimates of the rates

suppressPackageStartupMessages({
  library(tidyverse)
  library(future)
  library(future.apply)
  library(ppcor)
})

source("R codes/1_rate_functions.R")

OUT <- "outputs"
dir.create(OUT, showWarnings = FALSE)

ranges   <- read_csv("data/species_range_fusulinid.csv", show_col_types = FALSE) %>%
  mutate(no = row_number())
taxonomy <- read_csv("data/taxonomy.csv", show_col_types = FALSE)
stopifnot(identical(taxonomy$conop_name, ranges$name))

species_dat <- ranges %>%
  dplyr::select(no, ftime, ltime) %>%
  left_join(taxonomy, by = "no") %>%
  left_join(read_csv(file.path(OUT, "fauna_assignment.csv"), show_col_types = FALSE),
            by = "subfamily") %>%
  dplyr::select(name, ftime, ltime, genus, subfamily, fa) %>%
  mutate(fa = as.integer(fa))

genus_dat <- species_dat %>%
  group_by(genus) %>%
  summarise(ftime = max(ftime), ltime = min(ltime),
            subfamily = dplyr::first(subfamily),
            fa = dplyr::first(fa), .groups = "drop") %>%
  mutate(name = genus)

cat("species:", nrow(species_dat), " genera:", nrow(genus_dat),
    " unassigned to a fauna:", sum(is.na(species_dat$fa)), "\n")

windows <- make_windows(read_csv("data/stage_bins.csv", show_col_types = FALSE),
                        read_csv("data/pbdb_bins.csv", show_col_types = FALSE))

rates_global <- function(dat, win = windows) {
  lapply(names(win), function(nm) {
    w <- win[[nm]]
    finalise_rates(rate_table(dat$ftime, dat$ltime, w$ages, w$age_max, w$age_min, nm),
                   verbose = FALSE)
  }) %>% bind_rows() %>% mutate(resolution = factor(resolution, levels = names(win)))
}

rates_by_group <- function(dat, win, group = "fa") {
  g <- dat[[group]]
  out <- lapply(sort(unique(g)), function(k) {
    i <- which(g == k)
    lapply(names(win), function(nm) {
      w <- win[[nm]]
      finalise_rates(rate_table(dat$ftime[i], dat$ltime[i],
                                w$ages, w$age_max, w$age_min, nm), verbose = FALSE) %>%
        mutate(group = .env$k)
    }) %>% bind_rows()
  })
  bind_rows(out) %>% mutate(resolution = factor(resolution, levels = names(win)))
}

point_species <- rates_global(species_dat)
point_genus   <- rates_global(genus_dat)
fauna_species <- rates_by_group(species_dat, windows[c("1 Myr", "2 Myr")], "fa")
fauna_genus   <- rates_by_group(genus_dat,   windows[c("1 Myr", "2 Myr")], "fa")

saveRDS(list(species = point_species, genus = point_genus,
             fauna_species = fauna_species, fauna_genus = fauna_genus),
        file.path(OUT, "rates_point.rds"))
