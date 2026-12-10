# Figure 1: circular dendrogram of the taxonomy with per-clade richness insets

suppressPackageStartupMessages({
  library(tidyverse); library(ggraph); library(igraph); library(patchwork)
})

FIG <- "figures"
dir.create(FIG, showWarnings = FALSE)

clade <- read_csv("data/clade_richness.csv", show_col_types = FALSE)
nodes <- clade %>% distinct(name, taxa, color, x_r, y_r)
edges <- read_csv("data/taxa_tree.csv", show_col_types = FALSE)

net_taxa <- graph_from_data_frame(edges, directed = TRUE, vertices = nodes[, c("name", "taxa")])
richness <- split(clade[, c("age", "richness")], factor(clade$name, levels = nodes$name))

p_ratio <- 0.062
x_brk   <- c(330, 270)
FS_TITLE <- 20
FS_AXIS  <- 15
FS_BASE  <- 19
Y_CEIL_MIN <- 10
CANVAS   <- 50

p_base <- ggraph(net_taxa, "dendrogram", circular = TRUE) +
  geom_edge_diagonal(edge_width = 2, edge_colour = "grey66", alpha = 0.6) +
  geom_node_point(fill = "Royalblue", color = "white", shape = 21, alpha = 0.6, size = 2) +
  theme_graph()

inset_plot <- function(d, nm, col) {
  pk <- suppressWarnings(max(d$richness, na.rm = TRUE))
  if (!is.finite(pk) || pk < 1) pk <- 1
  yr <- c(0, max(ceiling(pk), Y_CEIL_MIN))
  ggplot(d) +
    geom_area(aes(x = age, y = richness), alpha = 1, fill = col, colour = col) +
    scale_y_continuous(limits = yr, breaks = yr, expand = c(0, 0)) +
    scale_x_reverse(expand = c(0, 0), breaks = x_brk) +
    labs(title = nm) +
    theme_minimal(base_size = FS_BASE) +
    theme(
      panel.grid       = element_blank(),
      plot.title       = element_text(size = FS_TITLE, hjust = 0.03, colour = "black",
                                      margin = margin(b = 1.6, l = 0)),
      axis.line.x      = element_blank(),
      axis.ticks.x     = element_line(colour = "grey40", linewidth = 0.4),
      axis.ticks.length.x = unit(1.4, "mm"),
      axis.text.x      = element_text(size = FS_AXIS, colour = "grey25",
                                      margin = margin(t = 1.0)),
      axis.title       = element_blank(),
      axis.ticks.y     = element_line(colour = "grey40", linewidth = 0.4),
      axis.ticks.length.y = unit(1.4, "mm"),
      axis.text.y      = element_text(size = FS_AXIS, colour = "grey25",
                                      margin = margin(r = 1.0)),
      plot.margin      = margin(1.8, 2.2, 1.8, 1.8)
    )
}

p <- p_base
for (i in seq_len(nrow(nodes))) {
  p <- p + inset_element(
    inset_plot(richness[[i]], nodes$name[i], nodes$color[i]),
    left = nodes$x_r[i] - p_ratio, bottom = nodes$y_r[i] - p_ratio,
    right = nodes$x_r[i] + p_ratio, top = nodes$y_r[i] + p_ratio,
    align_to = "full", clip = FALSE)
}

ggsave(file.path(FIG, "Figure1_dendrogram.pdf"), p,
       width = CANVAS, height = CANVAS, units = "cm", dpi = 300)
ggsave(file.path(FIG, "Figure1_dendrogram.png"), p,
       width = CANVAS, height = CANVAS, units = "cm", dpi = 300,
       device = ragg::agg_png, limitsize = FALSE)
