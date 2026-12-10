# Summaries of the bootstrap: rate curves, effect sizes, fauna partial correlations, sparsity

suppressPackageStartupMessages({ library(tidyverse) })
source("R codes/1_rate_functions.R")

OUT <- "outputs"
pts <- readRDS(file.path(OUT, "rates_point.rds"))
bsp <- readRDS(file.path(OUT, "boot_species.rds"))
bgn <- readRDS(file.path(OUT, "boot_genus.rds"))

drop_oldest <- function(d, gvars, n = 1L) {
  d %>% group_by(across(all_of(gvars))) %>%
    arrange(desc(ages), .by_group = TRUE) %>%
    slice(-seq_len(n)) %>% ungroup()
}

rate_curve <- function(boot, point, level) {
  b <- boot$global %>% filter(.estimable) %>% drop_oldest(c("resolution", "rep"))
  s <- b %>% group_by(resolution, ages) %>%
    summarise(o_mean = mean(o, na.rm = TRUE), o_sd = sd(o, na.rm = TRUE),
              o_lo = quantile(o, .025, na.rm = TRUE), o_hi = quantile(o, .975, na.rm = TRUE),
              e_mean = mean(e, na.rm = TRUE), e_sd = sd(e, na.rm = TRUE),
              e_lo = quantile(e, .025, na.rm = TRUE), e_hi = quantile(e, .975, na.rm = TRUE),
              t_mean = mean(t, na.rm = TRUE), t_sd = sd(t, na.rm = TRUE),
              t_lo = quantile(t, .025, na.rm = TRUE), t_hi = quantile(t, .975, na.rm = TRUE),
              richness = mean(richness, na.rm = TRUE), .groups = "drop") %>%
    mutate(level = level)
  attr(s, "point") <- point[[level]] %>% drop_oldest(c("resolution"))
  s
}

curves <- bind_rows(rate_curve(bsp, pts, "species"), rate_curve(bgn, pts, "genus"))
write_csv(curves, file.path(OUT, "fig2_rate_curves.csv"))

effect_boot <- function(boot, level, trim = TRUE) {
  d <- boot$global %>% filter(.estimable)
  if (trim) d <- drop_oldest(d, c("resolution", "rep"))
  d %>% group_by(rep, resolution) %>%
    group_modify(~ effect_sizes(.x)) %>% ungroup() %>%
    pivot_longer(c(all, pre, post), names_to = "contrast", values_to = "value") %>%
    filter(is.finite(value)) %>%
    group_by(resolution, metric, variable, contrast) %>%
    summarise(mean = mean(value), sd = sd(value),
              lo = quantile(value, .025), hi = quantile(value, .975),
              p_gt_0 = mean(value > 0), .groups = "drop") %>%
    mutate(level = level)
}

eff <- bind_rows(effect_boot(bsp, "species"), effect_boot(bgn, "genus"))
eff_allbins <- bind_rows(effect_boot(bsp, "species", FALSE),
                         effect_boot(bgn, "genus", FALSE))
write_csv(eff, file.path(OUT, "fig3_effect_sizes.csv"))
write_csv(eff_allbins, file.path(OUT, "sensitivity_all_bins.csv"))

pcor_summary <- function(boot, fauna_tabs, level) {
  pt <- fauna_tabs %>%
    rename(fa = group) %>%
    group_by(fa, resolution) %>%
    group_modify(~ {
      p <- pcor_one(.x, .y$fa[[1]], .y$resolution[[1]])
      if (is.null(p)) tibble(est_e = NA_real_, est_o = NA_real_, age_center = NA_real_,
                             n_bins = nrow(.x))
      else tibble(est_e = p$d1e1, est_o = p$d1o1,
                  age_center = p$age_center, n_bins = p$n_bins)
    }) %>% ungroup()

  b <- boot$pcor %>% mutate(.dom = d1o1 + d1e1) %>%
    group_by(fa, resolution) %>%
    summarise(sd_e = sd(d1e1, na.rm = TRUE), sd_o = sd(d1o1, na.rm = TRUE),
              e_lo = quantile(d1e1, .025, na.rm = TRUE),
              e_hi = quantile(d1e1, .975, na.rm = TRUE),
              o_lo = quantile(d1o1, .025, na.rm = TRUE),
              o_hi = quantile(d1o1, .975, na.rm = TRUE),
              dom_sd = sd(.dom, na.rm = TRUE),
              dom_lo = quantile(.dom, .025, na.rm = TRUE),
              dom_hi = quantile(.dom, .975, na.rm = TRUE),
              p_orig_dominant = mean(abs(d1o1) > abs(d1e1), na.rm = TRUE),
              n_valid = sum(is.finite(.dom)), .groups = "drop")

  pt %>% left_join(b, by = c("fa", "resolution")) %>%
    mutate(dom = est_o + est_e, level = level) %>%
    relocate(level)
}

pcor <- bind_rows(pcor_summary(bsp, pts$fauna_species, "species"),
                  pcor_summary(bgn, pts$fauna_genus, "genus"))
write_csv(pcor, file.path(OUT, "fig6_pcor.csv"))

tie_share <- function(o, e) {
  n <- length(o)
  if (n < 2) return(NA_real_)
  pr <- utils::combn(n, 2)
  mean(o[pr[1, ]] == o[pr[2, ]] | e[pr[1, ]] == e[pr[2, ]])
}

sparsity_one <- function(tab, level) {
  tab %>% rename(fa = group) %>%
    filter(is.finite(dd), is.finite(de), is.finite(do)) %>%
    group_by(fa, resolution) %>%
    summarise(n_bins = n(),
              zero_share = mean(o == 0 | e == 0),
              tie_share = tie_share(o, e), .groups = "drop") %>%
    group_by(resolution) %>%
    summarise(n_faunas = n(), n_bins = mean(n_bins),
              zero_share = mean(zero_share), tie_share = mean(tie_share),
              .groups = "drop") %>%
    mutate(level = level) %>% relocate(level)
}

sparsity <- bind_rows(sparsity_one(pts$fauna_species, "species"),
                      sparsity_one(pts$fauna_genus, "genus"))
write_csv(sparsity, file.path(OUT, "sparsity.csv"))

boot_effects <- function(boot, level) {
  d <- boot$global %>% filter(.estimable) %>% drop_oldest(c("resolution", "rep"))
  d %>% group_by(rep, resolution) %>%
    group_modify(~ effect_sizes(.x)) %>% ungroup() %>%
    pivot_longer(c(all, pre, post), names_to = "contrast", values_to = "mean") %>%
    filter(is.finite(mean)) %>%
    transmute(rep, resolution, metric, variable, contrast, mean, level)
}

be <- list(species = boot_effects(bsp, "species"), genus = boot_effects(bgn, "genus"))
saveRDS(be, file.path(OUT, "boot_effects.rds"))
