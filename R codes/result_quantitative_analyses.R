
# partial correlation
result_pcor_boot <-  pcor_boot_2 %>% 
    select(no,pcors) %>% 
    unnest(pcors) %>% 
    mutate(fa=case_when(
        family!="NA"~-1,
        T~ fa
    )) %>% 

    group_by( fa,fa2,family,type) %>% 
    summarise(across(c(estimate),list(
        mean=\(x) mean(x, na.rm = TRUE),
        sd=\(x) sd(x, na.rm = TRUE)
    )),
    .groups = "drop")%>% 
    filter(if_all(everything(), ~ !is.infinite(.))) %>% 
    mutate(fa=as.character(fa)) %>%
    
    filter(fa!=-1) %>%
    
    left_join(
        data_long %>% 
            mutate(Category=as.character(Category)) %>% 
            group_by(Category) %>% 
            summarise(
                age_center=sum(age*richness)/sum(richness),
                .groups = "drop"
            ),
        by=c("fa"="Category")
    ) %>% 
    
    pivot_wider(names_from = type,values_from =c(estimate_mean, estimate_sd) ) %>% 
    mutate(estimate_mean_diff=abs(estimate_mean_d1e1)- abs(estimate_mean_d1o1),
           estimate_sd_diff=abs(estimate_sd_d1e1)+ abs(estimate_sd_d1o1)
    ) %>% 
    select(-c(fa:family))



result_pcor_boot_family <-  pcor_boot_2 %>% 
    select(no,pcors) %>% 
    unnest(pcors) %>% 
    mutate(fa=case_when(
        family!="NA"~-1,
        T~ fa
    )) %>% 

    group_by( fa,fa2,family,type) %>% 
    summarise(across(c(estimate),list(
        mean=\(x) mean(x, na.rm = TRUE),
        sd=\(x) sd(x, na.rm = TRUE)
    )),
    .groups = "drop")%>% 
    filter(if_all(everything(), ~ !is.infinite(.))) %>% 
    mutate(fa=as.character(fa)) %>%
    
    filter(family != "NA") %>%
    
    left_join(
        data_long %>% 
            mutate(name=as.character(name)) %>% 
            group_by(name) %>% 
            summarise(
                age_center=sum(age*richness)/sum(richness),
                .groups = "drop"
            ),
        by=c("family"="name")
    ) %>% 
    
    pivot_wider(names_from = type,values_from =c(estimate_mean, estimate_sd) ) %>% 
    mutate(estimate_mean_diff=abs(estimate_mean_d1e1)- abs(estimate_mean_d1o1),
           estimate_sd_diff=abs(estimate_sd_d1e1)+ abs(estimate_sd_d1o1)
    ) 


# resolution compare
data_rates_resolution_compare <- 
    
    data_rate_boot_stage_10%>% 
    unnest(results) %>% 
    filter(if_all(everything(), ~ !is.infinite(.))) %>% 
    mutate(t=o+e) %>% 
    calc_log_ratio_organize() %>% 
    mutate(age_type="stage_10") %>% 
    add_row(
        data_rate_boot_stage%>% 
            unnest(results) %>% 
            filter(if_all(everything(), ~ !is.infinite(.))) %>% 
            mutate(t=o+e)%>% 
            calc_log_ratio_organize() %>% 
            mutate(age_type="stage")
    ) %>% 
    add_row(
        data_rate_boot_2 %>% select(-time_window) %>% 
            unnest_wider(results,names_sep ="_") %>% 
            select(no,results_1 ) %>% 
            unnest(results_1)%>% filter(fa==0) %>% 
            select(no,data) %>% 
            unnest(data) %>% 
            filter(if_all(everything(), ~ !is.infinite(.))) %>% 
            mutate(t=o+e)%>% 
            calc_log_ratio_organize() %>% 
            mutate(age_type="2myr")
    ) %>% 
    add_row(
        data_rate_boot_1 %>% select(-time_window) %>% 
            unnest_wider(results,names_sep ="_") %>% 
            select(no,results_1 ) %>% 
            unnest(results_1)%>% filter(fa==0) %>% 
            select(no,data) %>% 
            unnest(data) %>% 
            filter(if_all(everything(), ~ !is.infinite(.))) %>% 
            mutate(t=o+e)%>% 
            calc_log_ratio_organize() %>% 
            mutate(age_type="1myr")
    )

