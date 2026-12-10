# Paired contrasts between temporal resolutions, computed within bootstrap replicates

suppressPackageStartupMessages({ library(tidyverse) })

OUT <- "outputs"
be <- readRDS(file.path(OUT, "boot_effects.rds"))

contrasts <- lapply(c("species", "genus"), function(lv) {
  e <- be[[lv]]
  do.call(rbind, lapply(unique(e$metric), function(m) {
    w <- e %>% filter(metric == m, contrast == "all") %>%
      dplyr::select(rep, resolution, mean) %>%
      pivot_wider(names_from = resolution, values_from = mean)
    q <- function(v) c(mean(v, na.rm = TRUE), quantile(v, .025, na.rm = TRUE),
                       quantile(v, .975, na.rm = TRUE), mean(v > 0, na.rm = TRUE))
    out <- rbind(q(w[["1 Myr"]] - w[["PBDB bin"]]), q(w[["2 Myr"]] - w[["PBDB bin"]]),
                 q(w[["1 Myr"]] - w[["2 Myr"]]))
    data.frame(level = lv, metric = m,
               contrast = c("1 Myr vs 10 Myr", "2 Myr vs 10 Myr", "1 Myr vs 2 Myr"),
               estimate = out[, 1], lo = out[, 2], hi = out[, 3], p_gt_0 = out[, 4])
  }))
}) %>% bind_rows()

write_csv(contrasts, file.path(OUT, "resolution_contrasts.csv"))
