# Bootstrap resampling of species and genus ranges (rates, fauna rates, partial correlations)

source("R codes/3_setup.R")

B <- as.integer(Sys.getenv("NBOOT", "1000"))
WINS_FA <- windows[c("1 Myr", "2 Myr")]

boot_once <- function(i, dat, windows, wins_fa) {
  n <- nrow(dat)
  idx <- sample.int(n, n, replace = TRUE)
  ft <- dat$ftime[idx]; lt <- dat$ltime[idx]; fa <- dat$fa[idx]

  glob <- lapply(names(windows), function(nm) {
    w <- windows[[nm]]
    rate_table(ft, lt, w$ages, w$age_max, w$age_min, nm)
  }) %>% bind_rows()

  fauna <- lapply(names(wins_fa), function(nm) {
    w <- wins_fa[[nm]]
    lapply(sort(unique(fa)), function(k) {
      j <- which(fa == k)
      finalise_rates(rate_table(ft[j], lt[j], w$ages, w$age_max, w$age_min, nm),
                     verbose = FALSE) %>%
        mutate(fa = k, .after = resolution)
    }) %>% bind_rows()
  }) %>% bind_rows()

  pc <- lapply(names(wins_fa), function(nm) {
    tab <- fauna %>% filter(resolution == nm)
    lapply(sort(unique(tab$fa)), function(k) pcor_one(tab %>% filter(fa == k), k, nm)) %>%
      bind_rows()
  }) %>% bind_rows()

  list(rep = i, global = glob, fauna = fauna, pcor = pc)
}

run_boot <- function(dat, label) {
  t0 <- Sys.time()
  res <- future_lapply(seq_len(B), boot_once, dat = dat,
                       windows = windows, wins_fa = WINS_FA,
                       future.seed = TRUE,
                       future.packages = c("dplyr", "tibble", "ppcor"))
  glob  <- bind_rows(lapply(seq_along(res), function(k) mutate(res[[k]]$global, rep = k)))
  fauna <- bind_rows(lapply(seq_along(res), function(k) mutate(res[[k]]$fauna,  rep = k)))
  pcor  <- bind_rows(lapply(seq_along(res), function(k) mutate(res[[k]]$pcor,   rep = k)))
  cat(label, "bootstrap done in",
      round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2), "min\n")
  saveRDS(list(global = glob, fauna = fauna, pcor = pcor),
          file.path(OUT, paste0("boot_", label, ".rds")))
  invisible(NULL)
}

plan(multisession, workers = max(1, min(8, parallel::detectCores() - 2)))
cat("workers:", nbrOfWorkers(), " replicates:", B, "\n")

set.seed(2026)
run_boot(species_dat, "species")
run_boot(genus_dat,   "genus")
