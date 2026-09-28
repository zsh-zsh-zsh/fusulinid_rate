calc_log_ratio_organize <- function(data) {
    data%>% 
        group_by(no) %>% 
        nest() %>% 
        ungroup() %>% 
        mutate(res=map(data,function(data){
            calc_log_ratio(data)
        })) %>% 
        select(-data) %>% 
        unnest(res) %>% 
        group_by(type) %>% 
        summarise(
            mean=mean(log_ratio),
            sd=sd(log_ratio)
        )
}

calc_log_ratio <- function(data, min_age = 283.5, max_age = 323.2) {
    
    # Filter data within and outside the specified age range
    data_within <- data %>% 
        filter(ages >= min_age & ages <= max_age)
    
    data_outside <- data %>% 
        filter(ages < min_age | ages > max_age)
    
    # Original point estimates
    mean_orig_within <- data_within %>% 
        pull(o) %>% 
        mean(na.rm = TRUE)
    
    mean_ext_within <- data_within %>% 
        pull(e) %>% 
        mean(na.rm = TRUE)
    
    mean_orig_outside <- data_outside %>% 
        pull(o) %>% 
        mean(na.rm = TRUE)
    
    mean_ext_outside <- data_outside %>% 
        pull(e) %>% 
        mean(na.rm = TRUE)
    
    
    # Calculate log ratios
    log_ratio_orig <- log(mean_orig_within / mean_orig_outside)
    log_ratio_ext <- log(mean_ext_within / mean_ext_outside)
    
    
    # Create a results dataframe
    results <- data.frame(
        type = c("Origination", "Extinction","Turnover"),
        log_ratio = c(log_ratio_orig, log_ratio_ext,log_ratio_orig+log_ratio_ext)
    )
    
    results
}