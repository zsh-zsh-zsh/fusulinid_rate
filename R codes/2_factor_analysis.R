# R-mode factor analysis of subfamily richness: number of factors, loadings, fauna assignment

suppressPackageStartupMessages({ library(tidyverse); library(psych) })

OUT <- "outputs"
dir.create(OUT, showWarnings = FALSE)

clade <- read_csv("data/clade_richness.csv", show_col_types = FALSE)

data_wide <- clade %>%
  filter(taxa == "subfamily", !name %in% c("Millerellinae", "Pulchrellinae")) %>%
  dplyr::select(name, age, richness) %>%
  pivot_wider(names_from = name, values_from = richness) %>%
  na.omit()

X <- as.data.frame(data_wide[, -1])

set.seed(1)
n_factors <- fa.parallel(X, fm = "ml", fa = "fa", plot = FALSE)$nfact

fa_result <- fa(X, nfactors = n_factors, rotate = "varimax", fm = "ml")

ord <- order(fa_result$Vaccounted["SS loadings", ], decreasing = TRUE)
loadings <- unclass(fa_result$loadings)[, ord, drop = FALSE]
colnames(loadings) <- paste0("Factor", seq_len(n_factors))

fauna <- tibble(subfamily = rownames(loadings),
                fa = apply(abs(loadings), 1, which.max))
write_csv(fauna, file.path(OUT, "fauna_assignment.csv"))

saveRDS(list(loadings = loadings,
             communality = fa_result$communality,
             prop_explained = fa_result$Vaccounted["Proportion Explained", ord],
             cum_var = sum(fa_result$Vaccounted["Proportion Var", ]),
             rms = fa_result$rms,
             n_factors = n_factors),
        file.path(OUT, "fa_result.rds"))

cat("factors:", n_factors,
    " cumulative variance:", round(100 * sum(fa_result$Vaccounted["Proportion Var", ]), 1), "%",
    " RMSR:", round(fa_result$rms, 3), "\n")
print(table(fauna$fa))
