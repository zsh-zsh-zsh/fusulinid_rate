# Figure 3: effect sizes (LPIA vs non-LPIA) at four temporal resolutions

suppressPackageStartupMessages({ library(tidyverse) })

OUT <- "outputs"; FIG <- "figures"
dir.create(FIG, showWarnings = FALSE)

eff <- read_csv(file.path(OUT, "fig3_effect_sizes.csv"), show_col_types = FALSE)

pal <- c(Origination = "royalblue", Extinction = "brown", Turnover = "orange")
res_lv <- c("PBDB bin", "Stage", "2 Myr", "1 Myr")

e3 <- eff %>% filter(contrast %in% c("all", "post")) %>%
  mutate(type = factor(metric, levels = names(pal)),
         contrast = factor(contrast, levels = c("all", "post")),
         level = factor(recode(level, species = "Species", genus = "Genus"),
                        levels = c("Species", "Genus")),
         resolution = factor(resolution, levels = res_lv))

ctr_lab <- c(all = "All non-LPIA intervals", post = "Post-LPIA intervals only")
y3 <- range(c(e3$mean - 2 * e3$sd, e3$mean + 2 * e3$sd), na.rm = TRUE)
pd3 <- position_dodge(width = 0.55)

p3 <- ggplot(e3, aes(x = resolution, y = mean, colour = type, shape = contrast,
                     linetype = contrast, group = interaction(type, contrast))) +
  geom_errorbar(aes(ymin = mean - 2 * sd, ymax = mean + 2 * sd),
                position = pd3, width = 0.22, linewidth = 0.7) +
  geom_line(position = pd3, linewidth = 0.9) +
  geom_point(position = pd3, size = 1.9) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "red", linewidth = 1) +
  scale_color_manual(values = pal) +
  scale_shape_manual(values = c(all = 16, post = 1), labels = ctr_lab, name = NULL) +
  scale_linetype_manual(values = c(all = "solid", post = "dashed"), labels = ctr_lab, name = NULL) +
  facet_wrap(~ level, nrow = 1) +
  labs(x = "Temporal resolution", y = "Log ratio (LPIA / non-LPIA)") +
  scale_y_continuous(limits = c(floor(y3[1] * 10) / 10, ceiling(y3[2] * 10) / 10),
                     breaks = seq(-1, 3, by = 0.5)) +
  theme_minimal() +
  theme(legend.title = element_blank(),
        legend.position = "bottom",
        legend.box = "vertical",
        legend.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(0.35, "cm"),
        axis.text.x = element_text(angle = 0, hjust = 0.5),
        text = element_text(size = 12),
        strip.text = element_text(size = 12))

ggsave(file.path(FIG, "Figure3_effectsize.pdf"), p3, width = 21, height = 13, units = "cm")
ggsave(file.path(FIG, "Figure3_effectsize.png"), p3, width = 21, height = 13, units = "cm", dpi = 300,
       device = ragg::agg_png, limitsize = FALSE)
