# Regression of the origination-extinction difference on the central age of the faunas (Fig. 6B)

suppressPackageStartupMessages({ library(tidyverse) })

OUT <- "outputs"
pc <- read_csv(file.path(OUT, "fig6_pcor.csv"), show_col_types = FALSE) %>%
  filter(level == "species", resolution == "2 Myr")

fit <- lm(dom ~ age_center, data = pc)
ci <- confint(fit)["age_center", ]

write_csv(tibble(slope = unname(coef(fit)["age_center"]),
                 lo = unname(ci[1]), hi = unname(ci[2]),
                 r2 = summary(fit)$r.squared,
                 p = summary(fit)$coefficients["age_center", "Pr(>|t|)"],
                 n = nrow(pc),
                 p_orig_dominant_min = min(pc$p_orig_dominant, na.rm = TRUE),
                 p_orig_dominant_max = max(pc$p_orig_dominant, na.rm = TRUE)),
          file.path(OUT, "fig6b_regression.csv"))
