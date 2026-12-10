# Figure 2: origination, extinction and turnover rates at four temporal resolutions

suppressPackageStartupMessages({ library(tidyverse); library(patchwork); library(deeptime) })

OUT <- "outputs"; FIG <- "figures"
dir.create(FIG, showWarnings = FALSE)

curves <- read_csv(file.path(OUT, "fig2_rate_curves.csv"), show_col_types = FALSE)

ice_max <- 283.5; ice_min <- 323.2

FS2_BASE   <- 14
FS2_TITLE  <- 12
FS2_AXIS   <- 12
FS2_AXISTT <- 13
FS2_LEGEND <- 12
GEO_SIZE   <- list(3, 4)
GEO_ROT    <- list(90, 0)
GEO_H      <- list(unit(2.4, "lines"), unit(1.3, "line"))
FIG2_W     <- 26
FIG2_H     <- 36
pal <- c(Origination = "royalblue", Extinction = "brown", Turnover = "orange")
res_lv <- c("PBDB bin", "Stage", "2 Myr", "1 Myr")

long <- curves %>%
  pivot_longer(c(o_mean, e_mean, t_mean), names_to = "metric", values_to = "mean") %>%
  pivot_longer(c(o_sd, e_sd, t_sd), names_to = "metric_sd", values_to = "sd") %>%
  filter(sub("_sd$", "_mean", metric_sd) == metric) %>%
  mutate(type = factor(recode(metric, o_mean = "Origination", e_mean = "Extinction",
                              t_mean = "Turnover"), levels = names(pal)),
         resolution = factor(resolution, levels = res_lv))

rate_panel <- function(d, title, show_legend = FALSE, geo = FALSE) {
  p <- ggplot(d) +
    annotate("rect", xmin = ice_max, xmax = ice_min, ymin = -Inf, ymax = Inf,
             fill = "blue", alpha = 0.1) +
    geom_ribbon(aes(x = ages, ymin = mean - 2 * sd, ymax = mean + 2 * sd, fill = type),
                alpha = 0.2) +
    geom_point(aes(x = ages, y = mean, colour = type), size = 1.7, alpha = 0.5) +
    geom_line(aes(x = ages, y = mean, colour = type), linewidth = 1, alpha = 0.7) +
    scale_colour_manual(values = pal) + scale_fill_manual(values = pal) +
    scale_x_reverse(limits = c(344, 251), expand = c(0, 0)) +
    labs(x = "Age (Ma)", y = "Rate", colour = "", fill = "", title = title) +
    guides(fill = "none") +
    theme_minimal(base_size = FS2_BASE) +
    theme(panel.grid.major = element_line(colour = "gray90"),
          panel.grid.minor = element_line(colour = "gray95"),
          legend.position = if (show_legend) "bottom" else "none",
          legend.text = element_text(size = FS2_LEGEND),
          axis.text = element_text(size = FS2_AXIS),
          axis.title = element_text(size = FS2_AXISTT),
          plot.title = element_text(size = FS2_TITLE, hjust = 0))
  if (geo) {
    p <- p + coord_geo(xlim = c(344, 251),
                       pos = as.list(rep("bottom", 2)),
                       dat = list("stages", "periods"),
                       height = GEO_H,
                       rot = GEO_ROT, size = GEO_SIZE, abbrv = TRUE)
  }
  p
}

make_column <- function(lv) {
  dd <- long %>% filter(level == lv)
  wrap_plots(lapply(seq_along(res_lv), function(k) {
    rate_panel(dd %>% filter(resolution == res_lv[k]), res_lv[k],
               show_legend = (k == length(res_lv)), geo = (k == length(res_lv)))
  }), ncol = 1, heights = c(0.9, 0.9, 0.9, 1))
}

p2 <- (make_column("species") | make_column("genus")) +
  plot_annotation(title = "Species & Genus", tag_levels = "A",
                  theme = theme(plot.title = element_text(size = 15),
                                plot.tag   = element_text(size = 14)))
ggsave(file.path(FIG, "Figure2_rates.pdf"), p2, width = FIG2_W, height = FIG2_H, units = "cm")
ggsave(file.path(FIG, "Figure2_rates.png"), p2, width = FIG2_W, height = FIG2_H, units = "cm", dpi = 300,
       device = ragg::agg_png, limitsize = FALSE)
