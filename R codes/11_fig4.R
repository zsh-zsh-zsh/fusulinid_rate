# Figure 4: varimax-rotated loadings of the subfamilies on the retained factors and their communalities

suppressPackageStartupMessages({ library(tidyverse); library(patchwork); library(scales) })

OUT <- "outputs"; FIG <- "figures"
dir.create(FIG, showWarnings = FALSE)

fa <- readRDS(file.path(OUT, "fa_result.rds"))
L  <- fa$loadings
nf <- ncol(L)
n  <- nrow(L)

tab <- as_tibble(L, rownames = "name") %>%
  mutate(fauna = apply(abs(L), 1, which.max),
         max_abs = apply(abs(L), 1, max)) %>%
  arrange(fauna, desc(max_abs)) %>%
  mutate(name = factor(name, levels = rev(name)))

long <- tab %>%
  dplyr::select(name, starts_with("Factor")) %>%
  pivot_longer(starts_with("Factor"), names_to = "factor", values_to = "loading") %>%
  mutate(factor = factor(factor, levels = colnames(L)),
         y = as.numeric(name))

comm <- tibble(name = names(fa$communality), h2 = as.numeric(fa$communality)) %>%
  mutate(name = factor(name, levels = levels(tab$name)), y = as.numeric(name))

p_loadings <- ggplot(long, aes(x = factor, y = y, fill = loading)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = ifelse(abs(loading) >= 0.4, sprintf("%.2f", loading), "")),
            size = 2.4, colour = "grey10") +
  annotate("text", x = seq_len(nf), y = n + 0.8,
           label = sprintf("%.3f", fa$prop_explained), size = 3) +
  annotate("text", x = (nf + 1) / 2, y = n + 1.8, label = "Proportion explained", size = 3.2) +
  scale_fill_gradient2(low = "#2c7bb6", mid = "white", high = "#d7191c", midpoint = 0,
                       limits = c(-1, 1), breaks = c(-1, -0.5, 0, 0.5, 1), name = "Loading") +
  scale_y_continuous(breaks = seq_len(n), labels = levels(tab$name),
                     expand = expansion(add = c(0.5, 2.6))) +
  labs(x = "Factor", y = "Subfamilies") +
  theme_minimal()

p_comm <- ggplot(comm, aes(x = h2, y = y)) +
  geom_col(fill = "grey35", width = 0.7) +
  scale_y_continuous(breaks = seq_len(n), labels = levels(tab$name),
                     expand = expansion(add = c(0.5, 2.6))) +
  scale_x_continuous(labels = percent, limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1)) +
  labs(x = expression(Communality ~ (h^2)), y = NULL) +
  theme_minimal()

p4 <- p_loadings + p_comm +
  plot_layout(widths = c(2, 1)) +
  plot_annotation(tag_levels = "A")

ggsave(file.path(FIG, "Figure4_loadings.pdf"), p4, width = 22, height = 10, units = "cm")
ggsave(file.path(FIG, "Figure4_loadings.png"), p4, width = 22, height = 10, units = "cm", dpi = 300,
       device = ragg::agg_png, limitsize = FALSE)
