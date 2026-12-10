# Figure 6: partial correlations of the six faunas and their difference against central age

suppressPackageStartupMessages({ library(tidyverse); library(patchwork); library(deeptime); library(ggrepel) })

OUT <- "outputs"; FIG <- "figures"
dir.create(FIG, showWarnings = FALSE)

pc <- read_csv(file.path(OUT, "fig6_pcor.csv"), show_col_types = FALSE) %>%
  filter(level == "species", resolution == "2 Myr") %>% arrange(fa)
reg <- read_csv(file.path(OUT, "fig6b_regression.csv"), show_col_types = FALSE)

pa <- ggplot(pc, aes(y = est_e, x = est_o)) +
  geom_point(size = 3) +
  geom_errorbarh(aes(xmin = est_o - 2 * sd_o, xmax = est_o + 2 * sd_o), height = 0.01) +
  geom_errorbar(aes(ymin = est_e - 2 * sd_e, ymax = est_e + 2 * sd_e), width = 0.01) +
  geom_abline(slope = -1, intercept = 0, linetype = "dashed", colour = "gray") +
  geom_text_repel(aes(label = fa), size = 3.4, seed = 1, min.segment.length = 0,
                  box.padding = 0.35, show.legend = FALSE) +
  labs(x = "Partial correlation with origination",
       y = "Partial correlation with extinction") +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5), axis.text = element_text(size = 10),
        legend.position = "none")

long <- pc %>%
  pivot_longer(c(est_e, est_o), names_to = "group", values_to = "estimate_mean") %>%
  mutate(sd = if_else(group == "est_e", sd_e, sd_o),
         group = recode(group, est_e = "estimate_mean_d1e1", est_o = "estimate_mean_d1o1"))

stat_label <- sprintf("slope = %.4f (95%% CI %.4f to %.4f)\nR\u00b2 = %.2f, P = %.3f, n = %d faunas",
                      reg$slope, reg$lo, reg$hi, reg$r2, reg$p, reg$n)
supp <- c(reg$p_orig_dominant_min, reg$p_orig_dominant_max)

lo <- min(c(pc$est_e, pc$est_o, pc$dom - 2 * pc$dom_sd))
hi <- max(c(pc$est_o, pc$dom + 2 * pc$dom_sd))
pad <- 0.32 * (hi - lo)
stat_x <- max(pc$age_center) - 0.03 * diff(range(pc$age_center))
stat_y <- lo - 0.02

pb <- ggplot() +
  geom_smooth(data = pc, aes(x = age_center, y = dom), method = "lm", se = TRUE,
              colour = "orange", linetype = "dashed", linewidth = 0.7, alpha = 0.3) +
  geom_bar(data = long, aes(x = age_center, y = estimate_mean, fill = group),
           stat = "identity", width = 2.5, colour = "white", alpha = 0.8) +
  geom_point(data = pc, aes(x = age_center, y = dom), colour = "orange", size = 2) +
  geom_errorbar(data = pc, aes(x = age_center, ymin = dom - 2 * dom_sd, ymax = dom + 2 * dom_sd),
                colour = "orange", linewidth = 1, width = 1) +
  geom_text_repel(data = pc, aes(x = age_center, y = dom, label = fa), size = 3, seed = 2,
                  min.segment.length = 0, box.padding = 0.3, colour = "grey15") +
  scale_fill_manual(values = c(estimate_mean_d1e1 = "brown", estimate_mean_d1o1 = "royalblue"),
                    labels = c("Extinction", "Origination"), name = "") +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "grey30") +
  labs(x = "Central age of fusulinid fauna (Ma)",
       y = "Difference in partial correlation\n(|origination| \u2212 |extinction|)") +
  scale_x_reverse() +
  scale_y_continuous(limits = c(lo - pad, hi), expand = c(0, 0)) +
  theme_minimal() +
  theme(legend.position = "top", legend.direction = "horizontal", legend.background = element_blank(),
        legend.key.size = unit(0.42, "cm"), legend.text = element_text(size = 8),
        legend.spacing.y = unit(0.05, "cm"), legend.margin = margin(0, 0, 0, 0)) +
  annotate("text", x = stat_x, y = lo - 0.03, label = stat_label,
           hjust = 0, vjust = 0, size = 3.1, colour = "orange4") +
  annotate("text", x = stat_x, y = lo - 0.03 - 0.075 * (hi - lo),
           label = sprintf("Replicates with |origination| > |extinction|: %.2f-%.2f (no fauna resolved)", supp[1], supp[2]),
           hjust = 0, vjust = 0, size = 3.1, colour = "grey30") +
  coord_geo(xlim = c(311, 259), pos = as.list(rep("bottom", 2)),
            dat = list("stages", "periods"),
            height = list(unit(1, "line"), unit(1, "line")),
            rot = list(0, 0), size = list(2, 3), abbrv = TRUE)

p6 <- (pa / pb) + plot_layout(ncol = 1) + plot_annotation(tag_levels = "A")

ggsave(file.path(FIG, "Figure6_pcor.pdf"), p6, width = 14, height = 23, units = "cm")
ggsave(file.path(FIG, "Figure6_pcor.png"), p6, width = 14, height = 23, units = "cm", dpi = 300)
