# 03_analysis_dataset_and_imputation.R
# AKI definitions, analysis dataset and multiple imputation; writes analysis_data.RData

# Analysis dataset and multiple imputation ----
rm(list = ls())
invisible(gc())
suppressPackageStartupMessages({library(tidyverse); library(mice)})
options(stringsAsFactors = FALSE, scipen = 999)
m_imp <- 5
max_iter <- 10
seed_imp <- 2026
plt_days <- 0:7
partial_min <- 5
aki_from_h <- 24
aki_to_h <- 168
max_miss <- 0.5
adjust_vars <- c("age", "gender", "bmi", "modified_sofa", "charlson", "baseline_cr", "mech_vent_24h", "vasoactive_24h", "liver_disease", "platelet_transfusion", "heparin_use", "nephrotoxic_drugs", "chemo_heme_malig", "infection_site")
num_vars <- c("age", "weight", "bmi", "gcs_min", "sofa", "modified_sofa", "apsiii", "sapsii", "oasis", "lods", "charlson", "baseline_cr", "heart_rate", "sbp", "dbp", "mbp", "resp_rate", "temperature", "spo2", "wbc", "hemoglobin", "hematocrit", "platelet", "bun", "bicarbonate", "glucose", "calcium", "chloride", "sodium", "potassium", "inr", "pt", "aptt")
cat_vars <- c("gender", "race", "infection_site", "diabetes", "hypertension", "heart_failure", "liver_disease", "renal_disease", "any_malignancy", "chemo_heme_malig", "asplenia", "iron_deficiency", "chronic_inflammatory", "septic_shock", "mech_vent_24h", "vasoactive_24h", "sedative_24h", "insulin_24h", "platelet_transfusion", "heparin_use", "nephrotoxic_drugs")
aux_vars <- c("aki", "aki_stage", "hos_outcome", "day28_outcome", "year1_outcome", "year1_hazard", "log_plt_mean")
site_levels <- c("Pulmonary", "Abdominal", "Urinary tract", "Bloodstream", "Skin/soft tissue", "Other/unknown")
calc_aki <- function(cr, base, rrt, from_h, to_h) {
  cr %>% dplyr::filter(hr > from_h, hr <= to_h) %>% dplyr::inner_join(base, by = "stay_id") %>% dplyr::mutate(ratio = round(val / base_cr, 4), rise = round(val - min48, 2), stage = dplyr::case_when(ratio >= 3 | (val >= 4 & (ratio >= 1.5 | rise >= 0.3)) ~ 3, ratio >= 2 ~ 2, ratio >= 1.5 | rise >= 0.3 ~ 1, TRUE ~ 0)) %>% dplyr::select(stay_id, hr, stage) %>% dplyr::bind_rows(rrt %>% dplyr::filter(hr > from_h, hr <= to_h) %>% dplyr::select(stay_id, hr) %>% dplyr::mutate(stage = 3)) %>% dplyr::filter(stage > 0) %>% dplyr::group_by(stay_id) %>% dplyr::summarise(stage = max(stage), onset = min(hr), .groups = "drop")
}
alt_aki <- function(ids, cr, base, rrt, suffix) {
  pre <- calc_aki(cr, base, rrt, -24, aki_from_h)
  new <- calc_aki(cr, base, rrt, aki_from_h, aki_to_h)
  fu <- unique(cr$stay_id[cr$hr > aki_from_h & cr$hr <= aki_to_h])
  out <- tibble::tibble(stay_id = ids) %>% dplyr::left_join(new %>% dplyr::select(stay_id, stage), by = "stay_id") %>% dplyr::mutate(stage = dplyr::coalesce(stage, 0), stage = ifelse(stay_id %in% pre$stay_id | !stay_id %in% base$stay_id | !stay_id %in% fu, NA, stage), aki = as.numeric(stage > 0)) %>% dplyr::select(stay_id, aki, stage)
  names(out)[2:3] <- paste0(c("aki_", "stage_"), suffix)
  out
}
read_db <- function(file, cohort) {
  e <- new.env()
  load(file, envir = e)
  d <- e$static_all
  d <- d %>% dplyr::mutate(hos_los_icu = as.numeric(hos_los_icu), days_to_death = pmax(as.numeric(days_to_death), hos_los_icu), day28_outcome = as.numeric(!is.na(days_to_death) & days_to_death <= 28), day28_los = ifelse(day28_outcome == 1, days_to_death, 28), year1_outcome = as.numeric(!is.na(days_to_death) & days_to_death <= 365), year1_los = ifelse(year1_outcome == 1, days_to_death, 365))
  early <- d$included == 1 & d$hos_los_icu < 7
  cat(cohort, ": excluded because discharged before day 7: ", sum(early), "\n")
  d <- d %>% dplyr::mutate(included = ifelse(early, 0, included), platelet_days = ifelse(early, 7, platelet_days))
  flow <- e$flow
  n_inc <- sum(d$included == 1)
  flow$n_stays[9] <- n_inc
  flow$n_patients[9] <- n_inc
  flow$n_excluded[9] <- flow$n_stays[8] - n_inc
  ids <- d$stay_id
  cr <- e$cr %>% dplyr::filter(stay_id %in% ids)
  rrt <- e$rrt %>% dplyr::filter(stay_id %in% ids)
  base_first <- cr %>% dplyr::filter(hr >= -6, hr <= aki_from_h) %>% dplyr::arrange(stay_id, hr) %>% dplyr::group_by(stay_id) %>% dplyr::summarise(base_cr = dplyr::first(val), .groups = "drop")
  base_pre <- cr %>% dplyr::inner_join(d %>% dplyr::select(stay_id, admit_hr), by = "stay_id") %>% dplyr::filter(hr >= admit_hr - 365 * 24, hr <= admit_hr - 7 * 24) %>% dplyr::group_by(stay_id) %>% dplyr::summarise(base_cr = stats::median(val), .groups = "drop")
  d$has_preadmission_cr <- as.numeric(ids %in% base_pre$stay_id)
  base_pre <- dplyr::bind_rows(base_pre, d %>% dplyr::filter(!stay_id %in% base_pre$stay_id) %>% dplyr::select(stay_id, base_cr = baseline_cr))
  d <- d %>% dplyr::left_join(alt_aki(ids, cr, base_first, rrt, "first"), by = "stay_id") %>% dplyr::left_join(alt_aki(ids, cr, base_pre, rrt, "pre"), by = "stay_id")
  uo_pre <- unique(e$uo_detail$stay_id[e$uo_detail$hr <= aki_from_h])
  uo_new <- e$uo_detail %>% dplyr::filter(hr > aki_from_h, hr <= aki_to_h) %>% dplyr::group_by(stay_id) %>% dplyr::summarise(uo_stage = max(stage), .groups = "drop")
  d <- d %>% dplyr::left_join(uo_new, by = "stay_id") %>% dplyr::mutate(stage_uo = ifelse(stay_id %in% uo_pre, NA, pmax(aki_stage, dplyr::coalesce(uo_stage, 0))), aki_uo = as.numeric(stage_uo > 0)) %>% dplyr::select(-uo_stage)
  onset <- d %>% dplyr::select(stay_id, sepsis_onset_h)
  cr_on <- cr %>% dplyr::inner_join(onset, by = "stay_id") %>% dplyr::mutate(hr = hr - sepsis_onset_h)
  rrt_on <- rrt %>% dplyr::inner_join(onset, by = "stay_id") %>% dplyr::mutate(hr = hr - sepsis_onset_h)
  base_on <- cr_on %>% dplyr::filter(hr >= -168, hr <= aki_from_h) %>% dplyr::group_by(stay_id) %>% dplyr::summarise(base_cr = min(val), .groups = "drop")
  d <- d %>% dplyr::left_join(alt_aki(ids, cr_on, base_on, rrt_on, "sepsis"), by = "stay_id")
  plt <- e$plt_detail %>% dplyr::filter(stay_id %in% ids) %>% dplyr::inner_join(d %>% dplyr::select(stay_id, icu_los, sepsis_onset_h, included), by = "stay_id")
  plt_day <- plt %>% dplyr::filter(hr >= 0) %>% dplyr::mutate(day = floor(hr / 24)) %>% dplyr::group_by(stay_id, day) %>% dplyr::summarise(platelet_daily = mean(val), .groups = "drop") %>% dplyr::mutate(cohort = cohort)
  plt_sepsis <- plt %>% dplyr::mutate(hr = hr - sepsis_onset_h) %>% dplyr::filter(hr >= 0) %>% dplyr::mutate(day = floor(hr / 24)) %>% dplyr::filter(day %in% plt_days) %>% dplyr::group_by(stay_id, day) %>% dplyr::summarise(platelet_daily = mean(val), .groups = "drop") %>% dplyr::mutate(cohort = cohort)
  ward <- plt %>% dplyr::filter(included == 1, hr >= 24, hr < 192) %>% dplyr::summarise(cohort = cohort, n_count = dplyr::n(), n_ward = sum(hr > icu_los * 24))
  d <- d %>% dplyr::mutate(cohort = cohort, gender = factor(gender, levels = c("F", "M")), infection_site = factor(infection_site, levels = site_levels), dplyr::across(dplyr::all_of(intersect(c(num_vars, "hos_outcome", "hos_los", "hos_los_icu", "icu_los", "icu_outcome", "days_to_death"), names(d))), as.numeric))
  list(dat = d, plt_day = plt_day, plt_sepsis = plt_sepsis, ward = ward, flow = flow %>% dplyr::mutate(cohort = cohort, .before = 1))
}
db4 <- read_db("MIMIC-IV_extraction.RData", "MIMIC-IV")
db3 <- read_db("MIMIC-III_extraction.RData", "MIMIC-III")
run_mice <- function(db, cohort) {
  d <- db$dat %>% dplyr::filter(platelet_days >= partial_min)
  plt_mean <- db$plt_day %>% dplyr::filter(day %in% plt_days) %>% dplyr::group_by(stay_id) %>% dplyr::summarise(log_plt_mean = log(mean(platelet_daily)), .groups = "drop")
  x <- d %>% dplyr::left_join(plt_mean, by = "stay_id")
  x$year1_hazard <- mice::nelsonaalen(data.frame(time = x$year1_los, status = x$year1_outcome), time, status)
  x <- x %>% dplyr::select(dplyr::all_of(intersect(c(num_vars, cat_vars, aux_vars), names(x)))) %>% dplyr::mutate(race = factor(race), infection_site = droplevels(infection_site)) %>% as.data.frame()
  miss_rate <- colMeans(is.na(x))
  drop_miss <- setdiff(names(miss_rate)[miss_rate > max_miss], adjust_vars)
  high_miss <- intersect(names(miss_rate)[miss_rate > max_miss], adjust_vars)
  if (length(high_miss) > 0) warning(cohort, ": covariates with more than ", max_miss * 100, "% missing: ", paste(high_miss, collapse = ", "), call. = FALSE)
  if (length(drop_miss) > 0) cat(cohort, ": variables with more than ", max_miss * 100, "% missing, not imputed: ", paste(drop_miss, collapse = ", "), "\n")
  x <- x[, setdiff(names(x), drop_miss)]
  x <- x[, sapply(x, function(v) length(unique(stats::na.omit(v))) > 1)]
  imp <- mice::mice(x, m = m_imp, maxit = max_iter, seed = seed_imp, printFlag = FALSE)
  imp_list <- lapply(seq_len(m_imp), function(i) {
    out <- as.data.frame(d)
    done <- mice::complete(imp, i)
    fill_vars <- intersect(c(num_vars, cat_vars), names(done))
    out[, fill_vars] <- done[, fill_vars]
    out
  })
  miss_tab <- data.frame(variable = names(miss_rate), missing_pct = round(100 * miss_rate, 1), row.names = NULL) %>% dplyr::filter(missing_pct > 0) %>% dplyr::arrange(dplyr::desc(missing_pct))
  cat("\n", cohort, ": imputed ", nrow(d), " patients, ", sum(d$included == 1), " in the final cohort; missing before imputation (%):\n")
  print(miss_tab, row.names = FALSE)
  left <- colSums(is.na(imp_list[[1]][, adjust_vars]))
  if (any(left > 0)) warning(cohort, ": covariates still missing after imputation: ", paste(names(left)[left > 0], collapse = ", "), call. = FALSE) else cat(cohort, ": no missing covariates after imputation\n")
  imp_list
}
imp <- list("MIMIC-IV" = run_mice(db4, "MIMIC-IV"), "MIMIC-III" = run_mice(db3, "MIMIC-III"))
dat <- dplyr::bind_rows(db4$dat, db3$dat)
plt_day <- dplyr::bind_rows(db4$plt_day, db3$plt_day)
plt_sepsis <- dplyr::bind_rows(db4$plt_sepsis, db3$plt_sepsis)
ward_tab <- dplyr::bind_rows(db4$ward, db3$ward)
flow_tab <- dplyr::bind_rows(db4$flow, db3$flow)
save(dat, imp, plt_day, plt_sepsis, ward_tab, flow_tab, adjust_vars, m_imp, plt_days, partial_min, aki_from_h, aki_to_h, file = "analysis_data.RData")
print(as.data.frame(dat %>% dplyr::filter(included == 1) %>% dplyr::group_by(cohort) %>% dplyr::summarise(patients = dplyr::n(), aki = sum(aki), severe_aki = sum(severe_aki), in_hospital_death = sum(hos_outcome), .groups = "drop")))
cat("Saved: analysis_data.RData\n")
