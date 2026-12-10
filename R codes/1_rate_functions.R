# Foote boundary-crosser rates, temporal bins, partial correlations and effect sizes

count_foote <- function(ftime, ltime, age_max, age_min) {
  cnt <- Map(function(hi, lo) {
    above <- ftime >= hi
    below <- ltime <  lo
    f_in  <- ftime >= lo & ftime < hi
    l_in  <- ltime >= lo & ltime < hi
    c(Nbt  = sum(above & below),
      Nf   = sum(f_in & below),
      Nl   = sum(l_in & above),
      Ns   = sum(f_in & l_in),
      rich = sum(ftime >= lo & ltime < hi))
  }, age_max, age_min)
  as.data.frame(do.call(rbind, cnt))
}

rate_table <- function(ftime, ltime, age_mid, age_max, age_min,
                       resolution = NA_character_) {
  cnt <- count_foote(ftime, ltime, age_max, age_min)
  d <- tibble::tibble(
    resolution = resolution,
    ages    = age_mid,
    age_max = age_max,
    age_min = age_min,
    Nbt = cnt[["Nbt"]], Nf = cnt[["Nf"]], Nl = cnt[["Nl"]],
    singleton = cnt[["Ns"]], richness = cnt[["rich"]]
  )
  dplyr::mutate(
    d,
    .estimable = Nbt > 0 & (Nbt + Nf) > 0 & (Nbt + Nl) > 0,
    o = ifelse(.estimable, -log(Nbt / (Nbt + Nf)), NA_real_),
    e = ifelse(.estimable, -log(Nbt / (Nbt + Nl)), NA_real_),
    t = o + e,
    dd = ifelse(.estimable, log(Nbt + Nf) - log(Nbt + Nl), NA_real_),
    div = o - e
  )
}

finalise_rates <- function(d, verbose = TRUE) {
  dropped <- d[!d[[".estimable"]], c("resolution", "ages", "age_max", "age_min", "Nbt")]
  if (verbose && nrow(dropped)) {
    message("  not estimable (Nbt = 0), dropped: ",
            paste(sprintf("%.1f", dropped[["ages"]]), collapse = ", "))
  }
  d <- d[d[[".estimable"]], , drop = FALSE]
  d <- add_lags(d)
  attr(d, "dropped") <- dropped
  d
}

add_lags <- function(d, group = NULL) {
  step <- function(x) {
    x <- x[order(-x[["ages"]]), , drop = FALSE]
    x[["de"]] <- c(NA_real_, diff(x[["e"]]))
    x[["do"]] <- c(NA_real_, diff(x[["o"]]))
    x
  }
  if (is.null(group)) return(step(d))
  d <- dplyr::group_by(d, dplyr::across(dplyr::all_of(group)))
  d <- dplyr::group_modify(d, ~ step(.x))
  dplyr::ungroup(d)
}

make_windows <- function(stage_bins, pbdb_bins) {
  w1 <- tibble::tibble(ages = seq(343.5, 251.5, -1),
                       age_max = ages + 0.5, age_min = ages - 0.5)
  w2 <- tibble::tibble(ages = seq(343.5, 251.5, -2),
                       age_max = ages + 1, age_min = ages - 1)
  ws <- dplyr::transmute(dplyr::filter(stage_bins, mid < 339, mid > 254),
                         ages = mid, age_max = base, age_min = top)
  w10 <- dplyr::transmute(pbdb_bins, ages = mid, age_max = bottom, age_min = top)
  list("PBDB bin" = w10, "Stage" = ws, "2 Myr" = w2, "1 Myr" = w1)
}

pcor_one <- function(tab, fa_id, resolution) {
  d <- tab[is.finite(tab$dd) & is.finite(tab$de) & is.finite(tab$do), , drop = FALSE]
  if (nrow(d) < 5) return(NULL)
  f <- function(a, b, c) {
    out <- tryCatch(ppcor::pcor.test(a, b, c, method = "kendall"), error = function(e) NULL)
    if (is.null(out)) return(c(est = NA_real_, p = NA_real_))
    c(est = unname(out$estimate), p = unname(out$p.value))
  }
  ce <- f(d[["dd"]], d[["de"]], d[["do"]])
  co <- f(d[["dd"]], d[["do"]], d[["de"]])
  tibble::tibble(fa = fa_id, resolution = resolution,
                 d1e1 = ce[["est"]], p_e = ce[["p"]],
                 d1o1 = co[["est"]], p_o = co[["p"]],
                 n_bins = nrow(d),
                 age_center = sum(d[["ages"]] * d[["richness"]]) / sum(d[["richness"]]))
}

log_ratio <- function(d, value, contrast = c("all", "pre", "post"),
                      max_age = 323.2, min_age = 283.5) {
  contrast <- match.arg(contrast)
  inside  <- d[["ages"]] >= min_age & d[["ages"]] <= max_age
  outside <- switch(contrast,
                    all  = !inside,
                    pre  = d[["ages"]] > max_age,
                    post = d[["ages"]] < min_age)
  v <- d[[value]]
  if (sum(inside) < 2 || sum(outside) < 2) return(NA_real_)
  log(mean(v[inside], na.rm = TRUE) / mean(v[outside], na.rm = TRUE))
}

effect_sizes <- function(d) {
  metrics <- c(o = "Origination", e = "Extinction", t = "Turnover")
  res <- lapply(names(metrics), function(k) {
    tibble::tibble(
      metric   = metrics[[k]],
      variable = k,
      all      = log_ratio(d, k, "all"),
      pre      = log_ratio(d, k, "pre"),
      post     = log_ratio(d, k, "post")
    )
  })
  do.call(rbind, res)
}

effect_sizes_resolution <- function(d) {
  d %>% split(d$resolution) %>%
    lapply(function(x) dplyr::mutate(effect_sizes(x), resolution = x$resolution[[1]])) %>%
    do.call(rbind, .) %>%
    dplyr::mutate(resolution = factor(resolution, levels = levels(d$resolution)))
}
