# Figure 5: species richness of the six evolutionary faunas (A) and their cumulative richness (B)

suppressPackageStartupMessages({ library(tidyverse); library(patchwork); library(deeptime) })

OUT <- "outputs"; FIG <- "figures"
dir.create(FIG, showWarnings = FALSE)

fauna <- read_csv(file.path(OUT, "fauna_assignment.csv"), show_col_types = FALSE)

rich <- read_csv("data/clade_richness.csv", show_col_types = FALSE) %>%
  filter(taxa == "subfamily") %>%
  inner_join(fauna, by = c("name" = "subfamily")) %>%
  group_by(fa, age) %>%
  summarise(richness = sum(richness), .groups = "drop") %>%
  mutate(fa = factor(fa, levels = 1:6))

ice_max <- 283.5; ice_min <- 323.2

p_a <- ggplot(rich, aes(x = age, y = richness, fill = fa)) +
  annotate("rect", xmin = ice_min, xmax = ice_max, ymin = -Inf, ymax = Inf,
           fill = "blue", alpha = 0.1) +
  geom_area(alpha = 1, colour = NA) +
  facet_wrap(~ fa, ncol = 3, scales = "free_y") +
  scale_fill_viridis_d() +
  scale_x_reverse(limits = c(344, 251), breaks = seq(325, 250, -25)) +
  labs(x = "Age (Ma)", y = "Richness") +
  theme_minimal() +
  theme(legend.position = "none",
        strip.text = element_text(size = 11),
        panel.grid.minor = element_blank())

p_b <- ggplot(rich, aes(x = age, y = richness, fill = fa)) +
  annotate("rect", xmin = ice_min, xmax = ice_max, ymin = -Inf, ymax = Inf,
           fill = "blue", alpha = 0.1) +
  geom_area(alpha = 1) +
  scale_fill_viridis_d(name = "Evolutionary Faunas") +
  labs(x = "Age (Ma)", y = "Richness") +
  theme_minimal() +
  theme(legend.position = "bottom", panel.grid.minor = element_blank()) +
  coord_geo(xlim = c(344, 251), pos = as.list(rep("bottom", 2)),
            dat = list("stages", "periods"),
            height = list(unit(1, "line"), unit(1, "line")),
            rot = list(0, 0), size = list(2, 3), abbrv = TRUE)

p5 <- p_a / p_b + plot_annotation(tag_levels = "A")

ggsave(file.path(FIG, "Figure5_fauna_richness.pdf"), p5, width = 18, height = 22, units = "cm")
ggsave(file.path(FIG, "Figure5_fauna_richness.png"), p5, width = 18, height = 22, units = "cm", dpi = 300,
       device = ragg::agg_png, limitsize = FALSE)
