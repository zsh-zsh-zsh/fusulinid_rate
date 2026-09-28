library(tidyverse)
library(psych)
library(GPArotation)

data_wide <- taxa_div %>% 
    select(name,taxa,richness) %>% 
    filter(taxa=="subfamily") %>% 
    unnest(richness)  %>%
    filter(!(name %in% c("Millerellinae" ,"Pulchrellinae"))) %>%
    select(name, age, richness) %>%
    pivot_wider(
        names_from = name,
        values_from = richness
    ) %>%
    na.omit() 


# Perform parallel analysis to determine number of factors
parallel_result <- fa.parallel(data_wide[,-1], fm="ml", fa="fa")

# Perform factor analysis
fa_result <- fa(data_wide[,-1], 
                nfactors = parallel_result$nfact, 
                rotate = "varimax", 
                fm = "ml")

factanal(x = data_wide[, -1], factors = 3)

factor_scores <- factor.scores(data_wide[,-1], fa_result)$scores
scores_df <- as.data.frame(factor_scores) %>%
    mutate(age = data_wide$age)

loadings <- as.data.frame(fa_result$loadings[1:nrow(fa_result$loadings),])
loadings$Category <- apply(loadings, 1, function(x) which.max(abs(x)))  

data_long <- data_wide %>%
    pivot_longer(cols = -age, names_to = "name", values_to = "richness") %>%
    left_join(loadings %>% select(Category) %>% rownames_to_column("name"), by = "name")


fa.diagram(fa_result, main = "Factor Analysis Results")

ggplot(scores_df, aes(x = age)) +
    geom_line(aes(y = ML1, color = "Factor 1")) +
    geom_line(aes(y = ML2, color = "Factor 2")) +
    geom_line(aes(y = ML3, color = "Factor 3")) +
    scale_x_reverse() +
    theme_minimal() +
    labs(title = "Factor Scores Over Time",
         x = "Age (Ma)",
         y = "Factor Score",
         color = "Factor") +
    theme(legend.position = "bottom")

# Plot with facets for each factor and area fill for scores
ggplot(scores_df %>%
           pivot_longer(cols = starts_with("ML"), 
                        names_to = "Factor", 
                        values_to = "Score") %>%
           mutate(Factor = str_replace(Factor, "ML", "Factor ")), 
       aes(x = age, y = Score, fill = Factor)) +
    geom_area(alpha = 1) +
    facet_wrap(~ Factor, scales = "free_y") +
    scale_fill_viridis_d()+
    scale_x_reverse() + 
    theme_minimal() +
    labs(
     
        x = "Age (Ma)",
        y = "Factor Score",
        fill = "Factor") +
    theme(legend.position = "none",  
          strip.text = element_text(size = 12, face = "bold")) + 
    
    data_long %>%
    group_by(Category, age) %>%
    dplyr::summarize(total_richness = sum(richness, na.rm = TRUE), .groups = "drop") %>% 
    ggplot( aes(x = age, y = total_richness, fill = as.factor(Category))) +
    geom_area(alpha = 1) +
    scale_x_reverse() +  
    scale_fill_viridis_d()+
   
    theme_minimal() +
    labs(
       
        fill="Factors" ,
        x = "Age (Ma)",
        y = "Richness")+
    theme(legend.position = "bottom") +
    coord_geo(
        xlim = c(max(richness_raw$age), min(richness_raw$age)),# ylim = c(0, 10),
        pos = as.list(rep("bottom", 2)),
        dat = list("stages","periods"),
        height = list(unit(1, "line"),unit(1, "line")),
        rot = list(0,0), size = list(3), abbrv = T
    )+
    plot_layout(ncol=1)+
    plot_annotation(tag_levels = "A")

