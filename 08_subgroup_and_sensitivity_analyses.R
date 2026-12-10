# 08_subgroup_and_sensitivity_analyses.R
# Supplementary Tables 7-8; writes sensitivity_trajectory_models.RData

# Supplementary Table 7: subgroup analyses ----
rm(list = ls())
invisible(gc())
suppressPackageStartupMessages({library(flexmix); library(tidyverse); library(flextable); library(officer); library(survival); library(logistf); library(sandwich)})
options(stringsAsFactors = FALSE, scipen = 999)
load("analysis_data.RData")
load("trajectory_subtypes.RData")
if (.Platform$OS.type == "windows") windowsFonts(Arial = windowsFont("Arial"))
cohort_levels <- c("MIMIC-IV", "MIMIC-III")
cohort_title <- c("MIMIC-IV" = "MIMIC-IV v3.1", "MIMIC-III" = "MIMIC-III CareVue")
subtype_cols <- stats::setNames(c("#C9963A", "#5E9C8B", "#3E6C9E", "#9B2F3F"), group_levels)
sz6 <- 6 / ggplot2::.pt
fmt_n <- function(n) formatC(n, format = "d", big.mark = ",")
fmt_p <- function(p) {
  if (p < 0.001) return('paste(italic(P), " < 0.001")')
  if (p >= 0.9995) return('paste(italic(P), " > 0.999")')
  if (p < 0.05 && round(p, 3) >= 0.05) return(paste0('paste(italic(P), " = ', sprintf("%.4f", p), '")'))
  paste0('paste(italic(P), " = ', sprintf("%.3f", p), '")')
}
fmt_p_txt <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", ifelse(p >= 0.9995, ">0.999", ifelse(p < 0.05 & round(p, 3) >= 0.05, sprintf("%.4f", p), sprintf("%.3f", p)))))
fmt_ci <- function(est, lower, upper, digits = 2, sep = "–") {
  f <- paste0("%.", digits, "f")
  ifelse(is.na(est), "", paste0(sprintf(f, est), " (", sprintf(f, lower), sep, sprintf(f, upper), ")"))
}
rubin_pool <- function(est, var, dfcom = Inf) {
  m <- length(est)
  q_bar <- mean(est)
  b_var <- stats::var(est)
  t_var <- mean(var) + (1 + 1 / m) * b_var
  lambda <- if (t_var > 0) (1 + 1 / m) * b_var / t_var else 0
  df_old <- if (lambda > 0) (m - 1) / lambda^2 else Inf
  df_obs <- if (is.finite(dfcom)) (dfcom + 1) / (dfcom + 3) * dfcom * (1 - lambda) else Inf
  df <- 1 / (1 / df_old + 1 / df_obs)
  se <- sqrt(t_var)
  data.frame(est = q_bar, lo = q_bar - stats::qt(0.975, df) * se, hi = q_bar + stats::qt(0.975, df) * se, p = 2 * stats::pt(-abs(q_bar / se), df))
}
get_imp <- function(cn) lapply(imp[[cn]], function(z) {
  z <- z %>% dplyr::filter(included == 1) %>% dplyr::inner_join(class_df %>% dplyr::filter(cohort == cn) %>% dplyr::select(stay_id, subtype), by = "stay_id")
  z %>% dplyr::mutate(subtype = stats::relevel(subtype, ref = ref_level), infection_site = droplevels(infection_site))
})
imp_use <- stats::setNames(lapply(cohort_levels, get_imp), cohort_levels)
ana <- dat %>% dplyr::filter(included == 1) %>% dplyr::inner_join(class_df %>% dplyr::select(cohort, stay_id, subtype), by = c("cohort", "stay_id"))
use_covs <- function(d, covs) covs[sapply(covs, function(v) length(unique(d[[v]])) > 1)]
fit_coef <- function(form, d, type) {
  if (type == "firth") {
    f <- logistf::logistf(form, data = d, pl = FALSE, control = logistf::logistf.control(maxit = 200))
    return(list(b = f$coefficients, v = f$var))
  }
  f <- switch(type, logit = stats::glm(form, data = d, family = stats::binomial()), poisson = stats::glm(form, data = d, family = stats::poisson()), cox = survival::coxph(form, data = d))
  v <- if (type == "poisson") sandwich::vcovHC(f, type = "HC0") else stats::vcov(f)
  list(b = stats::coef(f), v = v)
}
eff_fun <- function(ds, lhs, event, type, covs = adjust_vars, auto = TRUE) {
  ds <- lapply(ds, function(d) d %>% dplyr::mutate(subtype = droplevels(subtype), infection_site = droplevels(infection_site)))
  cnt <- ds[[1]] %>% dplyr::group_by(subtype = as.character(subtype)) %>% dplyr::summarise(n = dplyr::n(), ev = sum(.data[[event]] == 1), .groups = "drop")
  if (auto && type == "logit" && any(cnt$ev < 5 | cnt$n - cnt$ev < 5)) type <- "firth"
  form <- stats::as.formula(paste(lhs, "~ subtype +", paste(use_covs(ds[[1]], covs), collapse = " + ")))
  fits <- lapply(ds, function(d) fit_coef(form, d, type))
  nm <- names(fits[[1]]$b)
  dfcom <- if (type == "cox") Inf else nrow(ds[[1]]) - length(nm)
  est <- dplyr::bind_rows(lapply(setdiff(group_levels, ref_level), function(g) {
    j <- match(paste0("subtype", g), nm)
    if (is.na(j)) return(data.frame(subtype = g, est = NA, lo = NA, hi = NA, p = NA))
    r <- rubin_pool(sapply(fits, function(f) f$b[j]), sapply(fits, function(f) f$v[j, j]), dfcom)
    if (type == "cox" && cnt$ev[cnt$subtype == g] == 0) return(data.frame(subtype = g, est = NA, lo = NA, hi = NA, p = NA))
    data.frame(subtype = g, est = exp(r$est), lo = exp(r$lo), hi = exp(r$hi), p = r$p)
  }))
  data.frame(subtype = group_levels) %>% dplyr::left_join(cnt, by = "subtype") %>% dplyr::left_join(est, by = "subtype") %>% dplyr::mutate(N = sum(n, na.rm = TRUE), Events = sum(ev, na.rm = TRUE), type = type)
}
d2_p <- function(chi, k) {
  m <- length(chi)
  r <- (1 + 1 / m) * stats::var(sqrt(chi))
  if (r < 1e-8) return(stats::pchisq(mean(chi), k, lower.tail = FALSE))
  d2 <- max((mean(chi) / k - (m + 1) / (m - 1) * r) / (1 + r), 0)
  stats::pf(d2, k, k^(-3 / m) * (m - 1) * (1 + 1 / r)^2, lower.tail = FALSE)
}
msofa_cut <- stats::median(ana$modified_sofa[ana$cohort == "MIMIC-IV"], na.rm = TRUE)
sg_dat <- lapply(imp_use[["MIMIC-IV"]], function(d) d %>% dplyr::mutate(sg_age = factor(ifelse(age < 65, "<65 years", "≥65 years")), sg_sex = factor(ifelse(gender == "M", "Male", "Female")), sg_shock = factor(ifelse(septic_shock == 1, "Yes", "No")), sg_sofa = factor(ifelse(modified_sofa < msofa_cut, paste0("<", msofa_cut), paste0("≥", msofa_cut))), sg_cr = factor(ifelse(baseline_cr < 1.2, "<1.2 mg/dL", "≥1.2 mg/dL")), sg_cci = factor(ifelse(charlson < 5, "<5", "≥5")), sg_vent = factor(ifelse(mech_vent_24h == 1, "Yes", "No")), sg_vaso = factor(ifelse(vasoactive_24h == 1, "Yes", "No"))))
sg_def <- list(c("sg_age", "Age", "age"), c("sg_sex", "Sex", "gender"), c("sg_shock", "Septic shock", ""), c("sg_sofa", "Modified SOFA score", "modified_sofa"), c("sg_cr", "Baseline creatinine", "baseline_cr"), c("sg_cci", "Charlson index", "charlson"), c("sg_vent", "Mechanical ventilation", "mech_vent_24h"), c("sg_vaso", "Vasopressor use", "vasoactive_24h"))
cat("Running subgroup analyses\n")
sg_res <- eff_fun(sg_dat, "aki", "aki", "logit") %>% dplyr::mutate(group = "All patients", level = "All patients", p_int = NA_real_)
for (s in sg_def) {
  covs <- setdiff(adjust_vars, s[3])
  chi <- sapply(sg_dat, function(d) {
    f0 <- stats::glm(stats::as.formula(paste("aki ~ subtype +", s[1], "+", paste(covs, collapse = " + "))), data = d, family = stats::binomial())
    f1 <- stats::glm(stats::as.formula(paste("aki ~ subtype *", s[1], "+", paste(covs, collapse = " + "))), data = d, family = stats::binomial())
    f0$deviance - f1$deviance
  })
  p_int <- d2_p(chi, 3)
  for (lv in levels(sg_dat[[1]][[s[1]]])) sg_res <- dplyr::bind_rows(sg_res, eff_fun(lapply(sg_dat, function(d) d[d[[s[1]]] == lv, ]), "aki", "aki", "logit", covs) %>% dplyr::mutate(group = s[2], level = lv, p_int = p_int))
}
sg_int <- sg_res %>% dplyr::filter(group != "All patients") %>% dplyr::distinct(group, p_int) %>% dplyr::mutate(p_adj = stats::p.adjust(p_int, method = "bonferroni"))
save_docx <- function(tab, file, title, note, header, groups = NULL, head_rows = integer(), widths, landscape = TRUE, size = 7.5) {
  ft <- flextable::flextable(tab)
  ft <- flextable::set_header_labels(ft, values = stats::setNames(as.list(header), names(tab)))
  if (!is.null(groups)) ft <- flextable::add_header_row(ft, values = names(groups), colwidths = unname(groups))
  ft <- flextable::border_remove(ft)
  ft <- flextable::font(ft, fontname = "Arial", part = "all")
  ft <- flextable::fontsize(ft, size = size, part = "all")
  ft <- flextable::bold(ft, part = "header")
  ft <- flextable::italic(ft, i = flextable::nrow_part(ft, "header"), j = which(header == "P"), part = "header")
  if (length(head_rows) > 0) ft <- flextable::bold(ft, i = head_rows, part = "body")
  ft <- flextable::align(ft, align = "center", part = "all")
  ft <- flextable::align(ft, j = 1, align = "left", part = "all")
  ft <- flextable::valign(ft, valign = "center", part = "all")
  ft <- flextable::padding(ft, padding.top = 1, padding.bottom = 1, padding.left = 2, padding.right = 2, part = "all")
  ft <- flextable::line_spacing(ft, space = 1, part = "all")
  ft <- flextable::height_all(ft, height = 0.15, part = "body")
  ft <- flextable::hrule(ft, rule = "atleast", part = "body")
  ft <- flextable::hline_top(ft, border = officer::fp_border(color = "black", width = 1.5), part = "header")
  ft <- flextable::hline_bottom(ft, border = officer::fp_border(color = "black", width = 0.75), part = "header")
  ft <- flextable::hline_bottom(ft, border = officer::fp_border(color = "black", width = 1.5), part = "body")
  page_w <- ifelse(landscape, 25.7, 17)
  ft <- flextable::width(ft, j = seq_along(widths), width = widths / sum(widths) * page_w / 2.54)
  ft <- flextable::set_table_properties(ft, layout = "fixed", opts_word = list(repeat_headers = TRUE, split = FALSE))
  sec <- officer::prop_section(page_size = officer::page_size(orient = ifelse(landscape, "landscape", "portrait"), width = 21 / 2.54, height = 29.7 / 2.54), page_margins = officer::page_mar(top = 0.79, bottom = 0.79, left = 0.79, right = 0.79, header = 0.4, footer = 0.4, gutter = 0))
  doc <- officer::read_docx()
  doc <- officer::body_set_default_section(doc, sec)
  doc <- officer::body_add_fpar(doc, officer::fpar(officer::ftext(title, officer::fp_text(bold = TRUE, font.size = 10, font.family = "Arial"))))
  doc <- flextable::body_add_flextable(doc, ft, align = "left")
  doc <- officer::body_add_fpar(doc, officer::fpar(officer::ftext(note, officer::fp_text(font.size = 8, font.family = "Arial"))))
  print(doc, target = file)
  cat("Saved: ", file, "\n", sep = "")
}
wide_row <- function(r) {
  g <- function(k) r[r$subtype == k, ]
  cell <- function(k) {x <- g(k); c(ifelse(is.na(x$est), "–", fmt_ci(x$est, x$lo, x$hi)), fmt_p_txt(x$p))}
  o <- setdiff(group_levels, ref_level)
  as.data.frame(t(c(sprintf("%s/%s", fmt_n(as.integer(r$Events[1])), fmt_n(as.integer(r$N[1]))), unlist(lapply(o, cell)))))
}
s7 <- wide_row(sg_res %>% dplyr::filter(group == "All patients")) %>% dplyr::mutate(name = "All patients", p1 = "", p2 = "", head = FALSE)
for (s in sg_def) {
  i <- sg_int[sg_int$group == s[2], ]
  s7 <- dplyr::bind_rows(s7, data.frame(name = s[2], p1 = fmt_p_txt(i$p_int), p2 = fmt_p_txt(i$p_adj), head = TRUE))
  for (lv in levels(sg_dat[[1]][[s[1]]])) s7 <- dplyr::bind_rows(s7, wide_row(sg_res %>% dplyr::filter(group == s[2], level == lv)) %>% dplyr::mutate(name = paste0("\u00a0\u00a0\u00a0", lv), p1 = "", p2 = "", head = FALSE))
}
hd7 <- which(s7$head)
s7 <- s7 %>% dplyr::select(name, dplyr::starts_with("V"), p1, p2)
s7[is.na(s7)] <- ""
o_lv <- setdiff(group_levels, ref_level)
save_docx(s7, "Supplementary Table 7.docx", "Supplementary Table 7. Subgroup analyses of the association between platelet trajectory subtypes and AKI in the MIMIC-IV v3.1 cohort, with the Normal subtype as reference.", paste0("Values are adjusted odds ratios (95% CI) pooled across five imputed datasets; the stratification variable was removed from the covariates of its own subgroup. P values for interaction are from likelihood ratio tests, before and after Bonferroni correction for eight comparisons. The modified SOFA score was split at the median (", msofa_cut, ")."), c("Subgroup", "AKI/N", as.vector(rbind(paste0(o_lv, "\nOR (95% CI)"), "P")), "P for\ninteraction", "P for interaction\n(Bonferroni)"), head_rows = hd7, widths = c(4.6, 2.4, 3.2, 1.4, 3.2, 1.4, 3.2, 1.4, 2, 2.6))
for (g in c("Low", "Very low")) cat(g, " subtype, range of subgroup ORs: ", paste(sprintf("%.2f", range(sg_res$est[sg_res$subtype == g & sg_res$group != "All patients"], na.rm = TRUE)), collapse = "–"), "\n")
print(sg_int, row.names = FALSE)

# Supplementary Table 8: sensitivity analyses ----
refit <- TRUE
elig <- dat %>% dplyr::filter(platelet_days >= partial_min)
day_icu <- plt_day %>% dplyr::filter(day %in% plt_days) %>% dplyr::inner_join(elig %>% dplyr::select(cohort, stay_id, included), by = c("cohort", "stay_id")) %>% dplyr::transmute(cohort, id = stay_id, included, time = day, log_plt = log(platelet_daily)) %>% dplyr::arrange(cohort, id, time)
day_sep <- plt_sepsis %>% dplyr::inner_join(elig %>% dplyr::filter(!is.na(aki_sepsis)) %>% dplyr::select(cohort, stay_id), by = c("cohort", "stay_id")) %>% dplyr::group_by(cohort, stay_id) %>% dplyr::filter(dplyr::n_distinct(day) == length(plt_days)) %>% dplyr::ungroup() %>% dplyr::transmute(cohort, id = stay_id, time = day, log_plt = log(platelet_daily)) %>% dplyr::arrange(cohort, id, time)
todo <- list()
for (cn in cohort_levels) {
  todo[[paste0("lm_", cn)]] <- as.data.frame(day_icu %>% dplyr::filter(cohort == cn, included == 1, time <= 2) %>% dplyr::select(id, time, log_plt))
  todo[[paste0("part_", cn)]] <- as.data.frame(day_icu %>% dplyr::filter(cohort == cn) %>% dplyr::select(id, time, log_plt))
  todo[[paste0("sep_", cn)]] <- as.data.frame(day_sep %>% dplyr::filter(cohort == cn) %>% dplyr::select(id, time, log_plt))
}
fit_gbtm <- function(d, linear = FALSE, nrep = 10) {
  ids <- unique(d$id)
  gid <- match(d$id, ids)
  m <- as.numeric(tapply(d$log_plt, gid, mean))
  form <- if (linear) log_plt ~ time | id else log_plt ~ time + I(time^2) | id
  fits <- lapply(seq_len(nrep), function(s) {
    centre <- if (s == 1) stats::quantile(m, (seq_len(K) - 0.5) / K) else sort(sample(m, K))
    init <- max.col(-abs(outer(m, centre, "-")), ties.method = "first")
    if (length(unique(init)) < K) return(NULL)
    tryCatch(flexmix::flexmix(form, data = d, k = K, cluster = init[gid], model = flexmix::FLXMRglmfix(varFix = TRUE), control = list(iter.max = 1000, tolerance = 1e-8, minprior = 0)), error = function(e) NULL)
  })
  fits <- fits[!sapply(fits, is.null)]
  fits <- fits[sapply(fits, function(f) f@k == K)]
  if (length(fits) == 0) stop("Trajectory model failed to fit")
  ll <- sapply(fits, function(f) f@logLik)
  f <- fits[[which.max(ll)]]
  np <- f@df
  pr <- flexmix::posterior(f)[!duplicated(gid), , drop = FALSE]
  colnames(pr) <- paste0("prob", seq_len(K))
  list(pprob = data.frame(id = ids, class = max.col(pr, ties.method = "first"), pr), loglik = max(ll), np = np, AIC = -2 * max(ll) + 2 * np, BIC = -2 * max(ll) + np * log(length(ids)), conv = as.integer(f@converged), n_start = length(fits), n_best = sum(max(ll) - ll < 1), model = f)
}
if (refit || !file.exists("sensitivity_trajectory_models.RData")) {
  sa_fit <- list()
  for (key in names(todo)) {
    cat("Fitting trajectory model: ", key, ", ", dplyr::n_distinct(todo[[key]]$id), " patients\n", sep = "")
    set.seed(2026)
    fk <- fit_gbtm(todo[[key]], linear = grepl("^lm_", key))
    if (fk$conv != 1) warning(key, ": trajectory model did not converge", call. = FALSE)
    sa_fit[[key]] <- fk$pprob[, c("id", "class")]
  }
  save(sa_fit, file = "sensitivity_trajectory_models.RData")
} else {
  load("sensitivity_trajectory_models.RData")
}
name_class <- function(key) {
  m <- tapply(todo[[key]]$log_plt, todo[[key]]$id, mean)
  p <- sa_fit[[key]]
  lev <- tapply(m[as.character(p$id)], factor(p$class, levels = seq_len(K)), mean)
  if (any(is.na(lev))) warning(key, ": empty trajectory group", call. = FALSE)
  ord <- order(lev, decreasing = TRUE, na.last = TRUE)
  data.frame(stay_id = p$id, subtype = factor(group_levels[match(p$class, ord)], levels = group_levels))
}
cls_main <- function(cn) class_df %>% dplyr::filter(cohort == cn) %>% dplyr::select(stay_id, subtype, prob_max)
sa_imp <- function(cn, cls, keep = function(d) rep(TRUE, nrow(d))) lapply(imp[[cn]], function(d) {
  d <- dplyr::inner_join(d, cls, by = "stay_id")
  d <- d[which(keep(d)), ]
  d$subtype <- stats::relevel(d$subtype, ref = ref_level)
  d
})
hosp_imp <- function(ds) lapply(ds, function(d) {
  d <- d[d$hos_los_icu >= 7, ]
  d$status <- d$hos_outcome
  d$time_lm <- pmax(d$hos_los_icu - 7, 1 / 24)
  d$time_lm <- ifelse(d$status == 1, d$time_lm, max(d$time_lm) + 1)
  d
})
any_aki <- function(ds, v = "aki", type = "logit", auto = TRUE) eff_fun(ds, v, v, type, auto = auto)
sev_aki <- function(ds, v = "aki_stage", type = "firth") eff_fun(lapply(ds, function(d) {d$sev <- as.numeric(d[[v]] >= 2); d}), "sev", "sev", type)
hosp_die <- function(ds) eff_fun(hosp_imp(ds), "Surv(time_lm, status)", "status", "cox")
tv_fun <- function(cn) {
  ds <- hosp_imp(sa_imp(cn, cls_main(cn), function(d) d$included == 1))
  grid <- plt_day %>% dplyr::filter(cohort == cn, stay_id %in% ds[[1]]$stay_id) %>% dplyr::select(stay_id, day, platelet_daily) %>% tidyr::complete(stay_id, day = 0:27) %>% dplyr::arrange(stay_id, day) %>% dplyr::group_by(stay_id) %>% tidyr::fill(platelet_daily) %>% dplyr::mutate(log2_plt = log2(dplyr::lag(platelet_daily))) %>% dplyr::ungroup() %>% dplyr::filter(day >= 7) %>% dplyr::select(stay_id, day, log2_plt)
  long <- lapply(ds, function(d) d %>% dplyr::mutate(end = pmin(hos_los_icu, 28)) %>% dplyr::inner_join(grid, by = "stay_id", multiple = "all") %>% dplyr::filter(day < end) %>% dplyr::mutate(start = day, stop = pmin(day + 1, end), ev = as.numeric(hos_outcome == 1 & hos_los_icu <= 28 & stop == end)))
  form <- stats::as.formula(paste("Surv(start, stop, ev) ~ subtype + log2_plt +", paste(use_covs(ds[[1]], adjust_vars), collapse = " + ")))
  fits <- lapply(long, function(d) fit_coef(form, d %>% dplyr::mutate(infection_site = droplevels(infection_site)), "cox"))
  pool1 <- function(tm) {r <- rubin_pool(sapply(fits, function(f) f$b[[tm]]), sapply(fits, function(f) f$v[tm, tm])); data.frame(est = exp(r$est), lo = exp(r$lo), hi = exp(r$hi), p = r$p)}
  cnt <- long[[1]] %>% dplyr::group_by(subtype = as.character(subtype)) %>% dplyr::summarise(n = dplyr::n_distinct(stay_id), ev = sum(ev), .groups = "drop")
  est <- dplyr::bind_rows(lapply(setdiff(group_levels, ref_level), function(g) cbind(subtype = g, pool1(paste0("subtype", g)))))
  out <- data.frame(subtype = group_levels) %>% dplyr::left_join(cnt, by = "subtype") %>% dplyr::left_join(est, by = "subtype") %>% dplyr::mutate(N = sum(n), Events = sum(ev), type = "cox")
  list(tab = out, plt = pool1("log2_plt"))
}
tv_res <- list()
info <- list()
run_sa <- function(cn) {
  cat(cn, ": running sensitivity analyses\n")
  main <- cls_main(cn)
  inc1 <- function(d) d$included == 1
  add <- function(r, a, o, m) r %>% dplyr::mutate(cohort = cn, analysis = a, outcome = o, measure = m)
  three <- function(ds, a, auto = TRUE) dplyr::bind_rows(add(any_aki(ds, auto = auto), a, "Any AKI", "aOR"), add(sev_aki(ds), a, "Severe AKI", "aOR"), add(hosp_die(ds), a, "In-hospital death", "aSHR"))
  two <- function(ds, a, v1 = "aki", v2 = "aki_stage", t1 = "logit", t2 = "firth", m = "aOR") dplyr::bind_rows(add(any_aki(ds, v1, t1), a, "Any AKI", m), add(sev_aki(ds, v2, t2), a, "Severe AKI", m))
  d0 <- sa_imp(cn, main, inc1)
  d_lm <- sa_imp(cn, name_class(paste0("lm_", cn)), function(d) d$included == 1 & (d$aki == 0 | d$aki_onset_hour > 72))
  d_part <- sa_imp(cn, name_class(paste0("part_", cn)))
  d_sep <- sa_imp(cn, name_class(paste0("sep_", cn)), function(d) !is.na(d$aki_sepsis))
  tv <- tv_fun(cn)
  tv_res[[cn]] <<- tv$plt
  x <- dat %>% dplyr::filter(cohort == cn, included == 1)
  info[[cn]] <<- data.frame(cohort = cn, item = c("Included patients", "AKI before 72 h (excluded from landmark analysis)", "Patients in landmark analysis", "AKI events after day 2", "Patients with 5-8 daily counts", "of whom with 5-7 counts", "with 5-7 counts and not in hospital on day 7 (excluded from mortality)", "With a pre-admission creatinine", "AKI status changed with pre-admission baseline (including AKI already present by 24 h)", "Patients in sepsis-onset analysis", "Posterior probability >= 0.8"), value = c(nrow(x), sum(x$aki == 1 & x$aki_onset_hour <= 72), nrow(d_lm[[1]]), sum(d_lm[[1]]$aki), nrow(d_part[[1]]), sum(d_part[[1]]$included == 0), sum(d_part[[1]]$included == 0 & d_part[[1]]$hos_los_icu < 7), sum(x$has_preadmission_cr == 1), sum(is.na(x$aki_pre) | x$aki_pre != x$aki), nrow(d_sep[[1]]), sum(main$prob_max >= 0.8)))
  dplyr::bind_rows(
    three(d0, "Primary analysis", auto = FALSE),
    two(d_lm, "Landmark: trajectory on days 0–2, AKI after day 2"),
    three(d_part, "Including partial platelet series (≥5 of 8 days)"),
    three(sa_imp(cn, main, function(d) d$included == 1 & d$liver_disease == 0), "Excluding liver disease"),
    three(sa_imp(cn, main, function(d) d$included == 1 & d$platelet_transfusion == 0 & d$chemo_heme_malig == 0 & d$asplenia == 0), "Excluding platelet-modifying exposures"),
    two(sa_imp(cn, main, function(d) d$included == 1 & !is.na(d$aki_first)), "Baseline creatinine: first ICU value", "aki_first", "stage_first"),
    two(sa_imp(cn, main, function(d) d$included == 1 & !is.na(d$aki_pre)), "Baseline creatinine: pre-admission value", "aki_pre", "stage_pre"),
    two(sa_imp(cn, main, function(d) d$included == 1 & !is.na(d$aki_uo)), "Full KDIGO criteria with urine output", "aki_uo", "stage_uo"),
    two(d_sep, "Sepsis onset as time zero", "aki_sepsis", "stage_sepsis"),
    two(d0, "Modified Poisson regression", t1 = "poisson", t2 = "poisson", m = "aRR"),
    three(sa_imp(cn, main, function(d) d$included == 1 & d$prob_max >= 0.8), "Posterior probability ≥0.8"),
    add(tv$tab, "Time-varying platelet count", "In-hospital death", "aHR")
  )
}
sa <- dplyr::bind_rows(lapply(cohort_levels, run_sa))
info_tab <- dplyr::bind_rows(info)
if (file.exists("AKI_models.RData")) {
  load("AKI_models.RData")
  chk <- sa %>% dplyr::filter(analysis == "Primary analysis", outcome == "Any AKI", !is.na(est)) %>% dplyr::select(cohort, subtype, est) %>% dplyr::left_join(mod %>% dplyr::filter(outcome == "AKI of any stage") %>% dplyr::select(cohort, subtype, OR), by = c("cohort", "subtype"))
  if (max(abs(chk$est - chk$OR)) > 0.005) warning("Primary ORs differ from Figure 3", call. = FALSE) else cat("Check passed: primary ORs match Figure 3\n")
}
sa_row <- function(r) {
  cell <- function(k) {x <- r[r$subtype == k, ]; if (is.na(x$n)) return("–"); paste0(fmt_n(as.integer(x$ev)), "/", fmt_n(x$n), if (k != ref_level) paste0("\n", ifelse(is.na(x$est), "–", fmt_ci(x$est, x$lo, x$hi))) else "\nReference")}
  p <- function(k) fmt_p_txt(r$p[r$subtype == k])
  data.frame(a = r$analysis[1], b = paste0(r$outcome[1], "\n(", r$measure[1], ")"), n = fmt_n(as.integer(r$N[1])), e = fmt_n(as.integer(r$Events[1])), c1 = cell("High-normal"), p1 = p("High-normal"), c2 = cell("Normal"), c3 = cell("Low"), p3 = p("Low"), c4 = cell("Very low"), p4 = p("Very low"))
}
s8 <- dplyr::bind_rows(lapply(cohort_levels, function(cn) {
  d <- sa %>% dplyr::filter(cohort == cn) %>% dplyr::mutate(id = paste(analysis, outcome))
  rows <- dplyr::bind_rows(lapply(unique(d$id), function(i) sa_row(d[d$id == i, ])))
  rows$a[duplicated(rows$a)] <- ""
  dplyr::bind_rows(data.frame(a = cohort_title[[cn]]), rows)
}))
hd8 <- which(is.na(s8$b))
s8[is.na(s8)] <- ""
tv_txt <- paste(sapply(cohort_levels, function(cn) paste0(cn, ", ", fmt_ci(tv_res[[cn]]$est, tv_res[[cn]]$lo, tv_res[[cn]]$hi))), collapse = "; ")
pre_txt <- paste(sapply(cohort_levels, function(cn) {v <- info[[cn]]$value; paste0(cn, ", ", fmt_n(v[8]), " with a value and ", fmt_n(v[9]), " with a changed AKI status")}), collapse = "; ")
note8 <- paste0("Cells show events/patients and the adjusted effect (95% CI), pooled across five imputed datasets. Landmark: four-group model refitted to days 0–2 with a linear trend; patients with AKI by 72 h were excluded. Partial series: model refitted to all patients with at least five daily counts; only patients in hospital on day 7 entered the mortality analysis. Platelet-modifying exposures: platelet transfusion, chemotherapy or hematological malignancy, and asplenia. Pre-admission baseline: median creatinine 7–365 days before hospital admission, or the primary baseline if unavailable (", pre_txt, "). Sepsis onset: model refitted to days 0–7 from suspected infection. Patients who met each AKI definition before its observation window were excluded from that analysis. Time-varying platelet count: cause-specific Cox model from day 7 to day 28 with the previous day's count (last value carried forward), censored at discharge; HR per doubling of the count: ", tv_txt, ". aOR, adjusted odds ratio; aRR, adjusted relative risk; aSHR, adjusted subdistribution hazard ratio; aHR, adjusted hazard ratio.")
save_docx(s8, "Supplementary Table 8.docx", "Supplementary Table 8. Sensitivity analyses of the associations of platelet trajectory subtypes with AKI and mortality in the MIMIC-IV v3.1 and MIMIC-III CareVue cohorts, with the Normal subtype as reference.", note8, c("Analysis", "Outcome", "N", "Events", "High-normal", "P", "Normal", "Low", "P", "Very low", "P"), head_rows = hd8, widths = c(4.6, 2.6, 1.4, 1.4, 3.1, 1.3, 2.1, 3.1, 1.3, 3.1, 1.3), size = 7)
class_n <- dplyr::bind_rows(lapply(names(sa_fit), function(k) name_class(k) %>% dplyr::count(subtype) %>% dplyr::mutate(model = k, .before = 1)))
print(as.data.frame(class_n), row.names = FALSE)
print(as.data.frame(sa %>% dplyr::filter(subtype %in% c("Low", "Very low")) %>% dplyr::transmute(cohort, analysis, outcome, subtype, N, Events, Effect = paste(measure, fmt_ci(est, lo, hi)), P = fmt_p_txt(p))), row.names = FALSE)
print(info_tab, row.names = FALSE)
cat("Subgroup and sensitivity analyses completed\n")
