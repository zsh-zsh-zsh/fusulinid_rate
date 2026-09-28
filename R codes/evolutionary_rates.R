species_range_fa <- species_range %>%
    left_join(
        data_long %>%
            distinct(name, Category) %>%
            set_names(c("subfamily", "fa")),
        by = "subfamily"
    )

# calculate evolutionary rates
time_window <- 1
rate_cal <- function(species_range,time_window){
    data_1_rate <- tibble(ages = seq(343.5, 251.5, -time_window)) %>%
        mutate(rates = map(ages, function(x) {
            group_all <- species_range %>%
                dplyr::filter((ftime >= x - time_window / 2) & (ltime < x + time_window / 2))
            
            group_o <- species_range %>%
                dplyr::filter((ftime >= x - time_window / 2) & (ftime < x + time_window / 2))
            
            group_e <- species_range %>%
                dplyr::filter((ltime >= x - time_window / 2) & (ltime < x + time_window / 2))
            
            group_h <- species_range %>%
                dplyr::filter((ftime >= x + time_window / 2) & (ltime < x - time_window / 2))
            
            tibble(
                o = -log((group_h %>% nrow()) / ((group_o %>% nrow())+(group_h %>% nrow())) ), #/ time_window,
                e = -log((group_h %>% nrow()) / ((group_e %>% nrow())+(group_h %>% nrow())) ), #/ time_window,
                dd = log((group_h %>% nrow()) + (group_o %>% nrow())) - log((group_h %>% nrow()) + (group_e %>% nrow())),
                richness = (group_all %>% nrow()),
                div = o - e

            )
        })) 
    data_1_rate
}
data_1_rate <- rate_cal(time_window,species_range)





########################################################################################################################
# rates of FA groups

rate_cal_fa <- function(data_1_rate,time_window){
    data_1_rate <- data_1_rate %>%
        mutate(rates_fa = map(ages, function(x) {
            tibble(fa = 1:6) %>%
                mutate(
                    results = map(fa, function(y) {
                        group_all <- species_range_fa %>%
                            dplyr::filter(fa == y & (ftime >= x - time_window / 2) & (ltime < x + time_window / 2))
                        
                        group_o <- species_range_fa %>%
                            dplyr::filter(fa == y & (ftime >= x - time_window / 2) & (ftime < x + time_window / 2))
                        
                        group_e <- species_range_fa %>%
                            dplyr::filter(fa == y & (ltime >= x - time_window / 2) & (ltime < x + time_window / 2))
                        
                        group_h <- species_range_fa %>%
                            dplyr::filter(fa == y & (ftime >= x + time_window / 2) & (ltime < x - time_window / 2))
                        
                        tibble(
                            o = -log((group_h %>% nrow()) / ((group_o %>% nrow())+(group_h %>% nrow())) ), #/ time_window,
                            e = -log((group_h %>% nrow()) / ((group_e %>% nrow())+(group_h %>% nrow())) ), #/ time_window,
                            dd = log((group_h %>% nrow()) + (group_o %>% nrow())) - log((group_h %>% nrow()) + (group_e %>% nrow())),
                            richness = (group_all %>% nrow()),
                            div = o - e

                        )
                    })
                ) %>%
                unnest(results)
        }))
    data_1_rate 
}

rate_cal_family <- function(species_range,time_window){
    data_1_rate_family <- tibble(ages = seq(343.5, 251.5, -time_window)) %>%
        mutate(rates_fa = map(ages, function(x) {
            tibble(fa = (species_range$subfamily %>% unique() %>% na.omit()) ) %>%
                mutate(
                    results = map(fa, function(y) {
                        group_all <- species_range %>%
                            dplyr::filter(subfamily == y & (ftime >= x - time_window / 2) & (ltime < x + time_window / 2))
                        
                        group_o <- species_range %>%
                            dplyr::filter(subfamily == y & (ftime >= x - time_window / 2) & (ftime < x + time_window / 2))
                        
                        group_e <- species_range %>%
                            dplyr::filter(subfamily == y & (ltime >= x - time_window / 2) & (ltime < x + time_window / 2))
                        
                        group_h <- species_range %>%
                            dplyr::filter(subfamily == y & (ftime >= x + time_window / 2) & (ltime < x - time_window / 2))
                        
                        tibble(
                            o = -log((group_h %>% nrow()) / ((group_o %>% nrow())+(group_h %>% nrow())) ), #/ time_window,
                            e = -log((group_h %>% nrow()) / ((group_e %>% nrow())+(group_h %>% nrow())) ), #/ time_window,
                            dd = log((group_h %>% nrow()) + (group_o %>% nrow())) - log((group_h %>% nrow()) + (group_e %>% nrow())),
                            richness = (group_all %>% nrow()),
                            div = o - e
                        )
                    })
                ) %>%
                unnest(results)
        }))
    
    
    data_1_rate_family <- data_1_rate_family %>%
        dplyr::select(ages, rates_fa) %>%
        unnest(rates_fa) %>% 
        group_by(fa) %>%
        nest() %>%
        ungroup() %>%
        mutate(
            data = map(data, function(data) {
                data %>%
                    mutate(de = e - lag(e), do = o - lag(o))
            })
        )
    data_1_rate_family
}

rate_cal_organize <- function(data_1_rate){
    data_1_rate <- data_1_rate %>%
        dplyr::select(ages, rates_fa) %>%
        unnest(rates_fa) %>%

    group_by(fa) %>%
        nest() %>%
        ungroup() %>%
        mutate(
            data = map(data, function(data) {
                data %>%
                    mutate(de = e - lag(e), do = o - lag(o))
            })
        ) %>%
        
        add_row(
            data_1_rate %>%
                dplyr::select(ages, rates) %>%
                unnest(rates) %>%
                mutate(de = e - lag(e), do = o - lag(o)) %>%
                mutate(fa = 0) %>%
                group_by(fa) %>%
                nest() %>%
                ungroup()
        )
    data_1_rate
}
data_1_rate <- rate_cal_organize(data_1_rate)


########################################################################################################################
# bootstrap test

data_rate_boot_1 <- tibble(no=1:1000,time_window=1) %>% 
    mutate(
        results=future_pmap(list(no,time_window),function(no,time_window){
            species_range_boot <- 
                species_range %>% 
                slice(sample(1:nrow(species_range),nrow(species_range),replace=T))
            
            d1_rate <- species_range_boot%>% 
                rate_cal(time_window) %>% 
                rate_cal_fa(time_window) %>% 
                rate_cal_organize()
            
            d1_rate_family <-  species_range_boot%>% 
                rate_cal_family(time_window) 
            out_put <- c()
            out_put[[1]]=  d1_rate
            out_put[[2]]=  d1_rate_family 
            out_put
        })
    )

data_rate_boot_1 %>% unnest_wider(results,names_sep ="_")

data_rate_boot_2 <- tibble(no=1:1000,time_window=2) %>% 
    mutate(
        results=future_pmap(list(no,time_window),function(no,time_window){
            species_range_boot <- 
                species_range %>% 
                slice(sample(1:nrow(species_range),nrow(species_range),replace=T))
            
            d1_rate <- species_range_boot%>% 
                rate_cal(time_window) %>% 
                rate_cal_fa(time_window) %>% 
                rate_cal_organize()
            
            d1_rate_family <-  species_range_boot%>% 
                rate_cal_family(time_window) 
            out_put <- c()
            out_put[[1]]=  d1_rate
            out_put[[2]]=  d1_rate_family 
            out_put
        })
    )


data_rate_boot_stage <- tibble(no=1:1000) %>% 
    mutate(
        results=future_pmap(list(no),function(no){
            species_range_boot <- 
                species_range %>% 
                dplyr::slice(sample(1:nrow(species_range),nrow(species_range),replace=T))
            
            species_range_boot%>% 
                rate_cal_stage() 
            
        })
    )

data_rate_boot_stage_10 <- tibble(no=1:1000) %>% 
    mutate(
        results=future_pmap(list(no),function(no){
            species_range_boot <- 
                species_range %>% 
                dplyr::slice(sample(1:nrow(species_range),nrow(species_range),replace=T))
            
            species_range_boot%>% 
                rate_cal_stage_10() 
            
        })
    )



rate_boot_organize <- function(data_rate_boot_1){
    data_rate_boot_1 %>% 
        unnest_wider(results,names_sep ="_") %>%
        
        select(no,results_1 ) %>% 
        unnest(results_1)%>% filter(fa==0) %>% 
        select(no,data) %>% 
        unnest(data) %>% 
        mutate(t=o+e) %>% 
        group_by(ages) %>% 
        summarise(across(c(o,e,t),list(
            mean=\(x) mean(x, na.rm = TRUE),
            sd=\(x) sd(x, na.rm = TRUE)
        )),
        .groups = "drop")%>% 
        filter(if_all(everything(), ~ !is.infinite(.))) %>% 
        mutate(
            o_upper = o_mean + 2*o_sd,
            o_lower = o_mean - 2*o_sd,
            e_upper = e_mean + 2*e_sd,
            e_lower = e_mean - 2*e_sd,
            t_upper = t_mean + 2*t_sd,
            t_lower = t_mean - 2*t_sd
        ) %>%
        pivot_longer(
            cols = -ages,
            names_to = c("type", "measure"),
            names_sep = "_",
            values_to = "value"
        ) %>%
        mutate(type = gsub("^([oet]).*", "\\1", type)) %>%
        pivot_wider(
            names_from = measure,
            values_from = value
        ) %>% 
        mutate(
            type = factor(type, 
                          levels = c("o", "e", "t"),
                          labels = c("Origination", "Extinction", "Turnover"))
        )
}

species_range <- species_range %>% 
    group_by(genus,order, superfamily, family, subfamily) %>% 
    summarise(
        ftime=max(ftime),
        ltime=min(ltime),
        .groups = "drop"
    ) %>% 
    mutate(name=genus)

data_rate_boot_1_g <- tibble(no=1:1000,time_window=1) %>% 
    mutate(
        results=future_pmap(list(no,time_window),function(no,time_window){
            species_range_boot <- 
                species_range %>% 
                slice(sample(1:nrow(species_range),nrow(species_range),replace=T))
            
            d1_rate <- species_range_boot%>% 
                rate_cal(time_window) %>% 
                rate_cal_fa(time_window) %>% 
                rate_cal_organize()
            
            d1_rate_family <-  species_range_boot%>% 
                rate_cal_family(time_window) 
            out_put <- c()
            out_put[[1]]=  d1_rate
            out_put[[2]]=  d1_rate_family 
            out_put
        })
    )

data_rate_boot_2_g <- tibble(no=1:1000,time_window=2) %>% 
    mutate(
        results=future_pmap(list(no,time_window),function(no,time_window){
            species_range_boot <- 
                species_range %>% 
                slice(sample(1:nrow(species_range),nrow(species_range),replace=T))
            
            d1_rate <- species_range_boot%>% 
                rate_cal(time_window) %>% 
                rate_cal_fa(time_window) %>% 
                rate_cal_organize()
            
            d1_rate_family <-  species_range_boot%>% 
                rate_cal_family(time_window) 
            out_put <- c()
            out_put[[1]]=  d1_rate
            out_put[[2]]=  d1_rate_family 
            out_put
        })
    )

data_rate_boot_stage_g <- tibble(no=1:1000) %>% 
    mutate(
        results=future_pmap(list(no),function(no){
            species_range_boot <- 
                species_range %>% 
                dplyr::slice(sample(1:nrow(species_range),nrow(species_range),replace=T))
            
            species_range_boot%>% 
                rate_cal_stage() 
            
        })
    )
data_rate_boot_stage_10_g <- tibble(no=1:1000) %>% 
    mutate(
        results=future_pmap(list(no),function(no){
            species_range_boot <- 
                species_range %>% 
                dplyr::slice(sample(1:nrow(species_range),nrow(species_range),replace=T))
            
            species_range_boot%>% 
                rate_cal_stage_10() 
            
        })
    )
