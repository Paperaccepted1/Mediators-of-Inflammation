# 02_data_extraction_MIMIC-III.R
# Cohort and variable extraction from MIMIC-III CareVue (PostgreSQL); writes MIMIC-III_extraction.RData

# MIMIC-III CareVue extraction: adults with sepsis, days 0-7 after ICU admission ----
rm(list = ls())
options(stringsAsFactors = FALSE, scipen = 999)
suppressPackageStartupMessages({
  library(DBI)
  library(RPostgres)
  library(tidyverse)
})
t_start <- Sys.time()

# Parameters ----
out_dir  <- getwd()
raw_file <- file.path(out_dir, "MIMIC-III_extraction.RData")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
build_index <- FALSE
inf_before_h  <- 24
inf_after_h   <- 24
min_age       <- 18
age_cap       <- 91
min_icu_hours <- 24
esrd_icd9     <- c("5856", "V451", "V56")
abx_words     <- c("cillin", "cef", "penem", "floxacin", "vancomycin", "gentamicin", "tobramycin", "amikacin", "streptomycin", "azithromycin", "clarithromycin", "erythromycin", "clindamycin", "daptomycin", "cycline", "aztreonam", "sulfameth", "trimethoprim", "bactrim", "metronidazole", "flagyl", "linezolid", "zyvox", "zosyn", "unasyn", "augmentin", "keflex", "kefzol", "rocephin", "fortaz", "cipro", "levaquin", "synercid", "quinupristin", "rifampin", "nitrofurantoin", "chloramphenicol", "colisti", "polymyxin")
vital_window_h <- 24
lab_before_h   <- 6
lab_window_h   <- 24
trt_window_h   <- 24
base_before_h  <- 168
aki_from_h     <- 24
aki_to_h       <- 168
ts_items <- list(
  platelet_daily   = c(51265),
  creatinine_daily = c(50912)
)
ts_range <- list(
  platelet_daily   = c(0, 2000),
  creatinine_daily = c(0, 150)
)
ts_vars <- names(ts_items)
ts_days <- 0:7
vital_items <- list(
  heart_rate  = c(211, 220045),
  sbp         = c(51, 442, 455, 6701, 220179, 220050),
  dbp         = c(8368, 8440, 8441, 8555, 220180, 220051),
  mbp         = c(52, 443, 456, 6702, 220052, 220181, 225312),
  resp_rate   = c(618, 615, 220210, 224690),
  temperature = c(676, 678, 223762, 223761),
  spo2        = c(646, 220277)
)
fahrenheit_items <- c(678, 223761)
vital_range <- list(
  heart_rate  = c(0, 300),
  sbp         = c(0, 400),
  dbp         = c(0, 300),
  mbp         = c(0, 300),
  resp_rate   = c(0, 70),
  temperature = c(10, 50),
  spo2        = c(0, 100)
)
lab_items <- list(
  wbc         = c(51301, 51300),
  hemoglobin  = c(51222, 50811),
  hematocrit  = c(51221, 50810),
  platelet    = c(51265),
  bun         = c(51006),
  bicarbonate = c(50882),
  glucose     = c(50931, 50809),
  calcium     = c(50893),
  chloride    = c(50902, 50806),
  sodium      = c(50983, 50824),
  potassium   = c(50971, 50822),
  inr         = c(51237),
  pt          = c(51274),
  aptt        = c(51275)
)
lab_range <- list(
  wbc         = c(0, 1000),
  hemoglobin  = c(0, 30),
  hematocrit  = c(0, 75),
  platelet    = c(0, 2000),
  bun         = c(0, 300),
  bicarbonate = c(0, 60),
  glucose     = c(0, 2000),
  calcium     = c(0, 20),
  chloride    = c(0, 200),
  sodium      = c(0, 200),
  potassium   = c(0, 15),
  inr         = c(0, 20),
  pt          = c(0, 150),
  aptt        = c(0, 200)
)
comorb_icd9 <- list(
  diabetes             = c("250"),
  hypertension         = c("401", "402", "403", "404", "405"),
  heart_failure        = c("428", "39891", "40201", "40211", "40291", "40401", "40403", "40411", "40413", "40491", "40493"),
  liver_disease        = c("0702", "0703", "0704", "0705", "0706", "0707", "4560", "4561", "4562", "570", "571", "572", "573"),
  renal_disease        = c("403", "404", "582", "583", "585", "586", "587", "588"),
  any_malignancy       = c(as.character(140:172), as.character(174:208), "2386"),
  chemo_heme_malig     = c(as.character(200:208), "V581", "V662", "V672", "E9331"),
  asplenia             = c("7590"),
  iron_deficiency      = c("280"),
  chronic_inflammatory = c("135", "446", "555", "556", "696", "7100", "714", "7200"),
  septic_shock         = c("78552"),
  site_pulmonary       = c(as.character(480:488), "507", "510", "513", "99731"),
  site_abdominal       = c("0084", "540", "541", "542", "56201", "56203", "56211", "56213", "566", "567", "5695", "56983", "5720", "5750", "5761"),
  site_urinary         = c("590", "5950", "5990", "99664"),
  site_bloodstream     = c("0380", "0381", "0382", "0383", "0384", "0388", "7907", "99662", "99931", "99932", "99933", "421", "1125"),
  site_skin            = c("035", "681", "682", "683", "686", "72886")
)
splenectomy_icd9 <- c("4143", "415")
sedative_words <- c("propofol", "midazolam", "lorazepam", "dexmedetomidine", "precedex", "ketamine", "versed", "ativan")
nephro_words   <- c("vancomycin", "gentamicin", "tobramycin", "amikacin", "amphotericin", "colisti", "polymyxin", "acyclovir", "ganciclovir", "foscarnet", "cyclosporin", "tacrolimus", "cisplatin", "methotrexate", "ketorolac", "ibuprofen", "naproxen", "indomethacin")
fu_days  <- c(day28 = 28, year1 = 365)
icu_death_tol_h <- 6

# Helper functions ----
logm <- function(...) cat(format(Sys.time(), "%H:%M:%S"), " ", ..., "\n", sep = "")
run_sql <- function(sql) DBI::dbGetQuery(con, sql)
like_any <- function(codes) paste0("ARRAY[", paste0("'", codes, "%'", collapse = ","), "]")
ilike_any <- function(words) paste0("ARRAY[", paste0("'%", words, "%'", collapse = ","), "]")
ids_sql <- function(x) paste(as.integer(x), collapse = ",")
fill <- function(sql, ...) {
  args <- list(...)
  for (n in names(args)) sql <- gsub(paste0("{", n, "}"), as.character(args[[n]]), sql, fixed = TRUE)
  sql
}
item_map_sql <- function(items) {
  v <- unlist(lapply(names(items), function(n) sprintf("(%d,'%s')", as.integer(items[[n]]), n)))
  paste0("(VALUES ", paste(v, collapse = ","), ") AS m(itemid, var)")
}
range_sql <- function(rg) {
  v <- sprintf("('%s',%s::numeric,%s::numeric)", names(rg), sapply(rg, `[`, 1), sapply(rg, `[`, 2))
  paste0("(VALUES ", paste(v, collapse = ","), ") AS r(var, lo, hi)")
}

# Database connection and cohort selection ----
con <- DBI::dbConnect(RPostgres::Postgres(), dbname = "mimic3_carevue", host = "localhost", port = 5432,
                      user = "postgres", password = "123456", bigint = "numeric")
invisible(DBI::dbExecute(con, "SET work_mem = '1GB'"))
invisible(DBI::dbExecute(con, "SET client_min_messages = warning"))
invisible(DBI::dbExecute(con, "SET max_parallel_workers_per_gather = 8"))
if (build_index) {
  logm("Building database indexes")
  idx_sql <- c(
    "CREATE INDEX IF NOT EXISTS idx3_ce_stay_item ON mimiciii_icu.chartevents (icustay_id, itemid, charttime)",
    "CREATE INDEX IF NOT EXISTS idx3_le_subj_item ON mimiciii_icu.labevents (subject_id, itemid, charttime)",
    "CREATE INDEX IF NOT EXISTS idx3_dx_hadm ON mimiciii_icu.diagnoses_icd (hadm_id)",
    "CREATE INDEX IF NOT EXISTS idx3_ie_hadm ON mimiciii_icu.inputevents_cv (hadm_id, itemid)",
    "CREATE INDEX IF NOT EXISTS idx3_vent_stay ON mimiciii_derived.ventilation_durations (icustay_id)",
    "CREATE INDEX IF NOT EXISTS idx3_vaso_stay ON mimiciii_derived.vasopressor_durations (icustay_id)",
    "CREATE INDEX IF NOT EXISTS idx3_gcs_stay ON mimiciii_derived.pivoted_gcs (icustay_id)",
    "CREATE INDEX IF NOT EXISTS idx3_bgart_stay ON mimiciii_derived.pivoted_bg_art (icustay_id)",
    "CREATE INDEX IF NOT EXISTS idx3_bg_stay ON mimiciii_derived.pivoted_bg (icustay_id)",
    "CREATE INDEX IF NOT EXISTS idx3_fio2_stay ON mimiciii_derived.pivoted_fio2 (icustay_id)",
    "CREATE INDEX IF NOT EXISTS idx3_vital_stay ON mimiciii_derived.pivoted_vital (icustay_id)",
    "CREATE INDEX IF NOT EXISTS idx3_uo_stay ON mimiciii_derived.kdigo_uo (icustay_id)",
    "CREATE INDEX IF NOT EXISTS idx3_rrt_stay ON mimiciii_derived.pivoted_rrt (icustay_id)"
  )
  invisible(DBI::dbExecute(con, "SET maintenance_work_mem = '4GB'"))
  for (s in idx_sql) { logm(s); invisible(DBI::dbExecute(con, s)) }
  invisible(DBI::dbExecute(con, "ANALYZE"))
}
logm("Step 1: ICU stays and sepsis")
invisible(DBI::dbExecute(con, "DROP TABLE IF EXISTS all_icu"))
invisible(DBI::dbExecute(con, fill("
CREATE TEMP TABLE all_icu AS
SELECT i.subject_id, i.hadm_id, i.icustay_id, i.intime, i.outtime, i.los AS icu_los_days,
       EXTRACT(EPOCH FROM i.outtime - i.intime) / 3600 AS icu_hours,
       a.admittime, a.dischtime, a.deathtime, a.hospital_expire_flag, a.ethnicity, p.gender, p.dod,
       LEAST(EXTRACT(EPOCH FROM a.admittime - p.dob) / 31557600, {cap}) AS age
FROM mimiciii_icu.icustays i
JOIN mimiciii_icu.admissions a ON i.hadm_id = a.hadm_id
JOIN mimiciii_icu.patients   p ON i.subject_id = p.subject_id", cap = age_cap)))
all_icu <- run_sql("SELECT subject_id, hadm_id, icustay_id, intime, icu_hours, age FROM all_icu")
sepsis <- run_sql(fill("
WITH abx AS (
  SELECT DISTINCT a.icustay_id, pr.startdate::date AS d
  FROM mimiciii_icu.prescriptions pr JOIN all_icu a ON pr.hadm_id = a.hadm_id
  WHERE pr.startdate IS NOT NULL AND pr.drug ILIKE ANY ({abx})
    AND pr.drug NOT ILIKE '%ophth%' AND pr.drug NOT ILIKE '%otic%' AND pr.drug NOT ILIKE '%cream%'
    AND pr.drug NOT ILIKE '%ointment%' AND pr.drug NOT ILIKE '%desensitization%'
    AND COALESCE(pr.route, '') NOT IN ('OU', 'OS', 'OD', 'AU', 'AS', 'AD', 'TP', 'LEFT EYE', 'RIGHT EYE', 'BOTH EYES')),
cul AS (
  SELECT DISTINCT a.icustay_id, COALESCE(m.charttime::timestamp, m.chartdate::timestamp) AS ct
  FROM mimiciii_icu.microbiologyevents m JOIN all_icu a ON m.hadm_id = a.hadm_id
  WHERE COALESCE(m.charttime::timestamp, m.chartdate::timestamp) IS NOT NULL),
soi AS (
  SELECT abx.icustay_id, CASE WHEN cul.ct::date <= abx.d THEN cul.ct ELSE abx.d::timestamp END AS inf_time
  FROM abx JOIN cul ON abx.icustay_id = cul.icustay_id
  WHERE (abx.d - cul.ct::date) BETWEEN 0 AND 3 OR (cul.ct::date - abx.d) = 1)
SELECT soi.icustay_id, MIN(EXTRACT(EPOCH FROM soi.inf_time - a.intime) / 3600) AS sepsis_onset_h
FROM soi JOIN all_icu a ON soi.icustay_id = a.icustay_id
JOIN mimiciii_derived.sofa s ON soi.icustay_id = s.icustay_id
WHERE s.sofa >= 2
  AND soi.inf_time >= a.intime - INTERVAL '{b} hour'
  AND soi.inf_time <= a.intime + INTERVAL '{a} hour'
GROUP BY soi.icustay_id", abx = ilike_any(abx_words), b = as.integer(inf_before_h), a = as.integer(inf_after_h)))
s1 <- all_icu
s2 <- s1 %>% dplyr::filter(icustay_id %in% sepsis$icustay_id)
s3 <- s2 %>% dplyr::group_by(subject_id) %>% dplyr::slice_min(intime, n = 1, with_ties = FALSE) %>% dplyr::ungroup()
s4 <- s3 %>% dplyr::filter(age >= min_age)
s5 <- s4 %>% dplyr::filter(icu_hours >= min_icu_hours)
write_cohort <- function(ids) {
  invisible(DBI::dbWriteTable(con, "cohort_ids", tibble::tibble(icustay_id = as.integer(ids)), temporary = TRUE, overwrite = TRUE))
  invisible(DBI::dbExecute(con, "DROP TABLE IF EXISTS cohort"))
  invisible(DBI::dbExecute(con, "CREATE TEMP TABLE cohort AS SELECT a.* FROM all_icu a JOIN cohort_ids USING (icustay_id)"))
  invisible(DBI::dbExecute(con, "CREATE INDEX ON cohort (icustay_id)"))
  invisible(DBI::dbExecute(con, "CREATE INDEX ON cohort (hadm_id)"))
  invisible(DBI::dbExecute(con, "CREATE INDEX ON cohort (subject_id)"))
  invisible(DBI::dbExecute(con, "ANALYZE cohort"))
}
write_cohort(s5$icustay_id)
logm("Step 2: creatinine, dialysis and AKI")
cr <- run_sql("
WITH r AS (
  SELECT c.icustay_id, c.intime, le.charttime, AVG(le.valuenum) AS val
  FROM mimiciii_icu.labevents le JOIN cohort c ON le.subject_id = c.subject_id
  WHERE le.itemid = 50912 AND le.valuenum > 0 AND le.valuenum <= 150
    AND le.charttime >= c.intime - INTERVAL '365 day' AND le.charttime < c.intime + INTERVAL '8 day'
  GROUP BY c.icustay_id, c.intime, le.charttime)
SELECT icustay_id, EXTRACT(EPOCH FROM charttime - intime) / 3600 AS hr, val,
       MIN(val) OVER (PARTITION BY icustay_id ORDER BY charttime RANGE BETWEEN INTERVAL '48 hour' PRECEDING AND CURRENT ROW) AS min48
FROM r")
rrt <- run_sql("
SELECT c.icustay_id, EXTRACT(EPOCH FROM r.charttime - c.intime) / 3600 AS hr
FROM mimiciii_derived.pivoted_rrt r JOIN cohort c ON r.icustay_id = c.icustay_id
WHERE r.dialysis_active = 1 AND r.charttime < c.intime + INTERVAL '8 day'")
esrd <- run_sql(fill("
SELECT DISTINCT c.icustay_id
FROM mimiciii_icu.diagnoses_icd d JOIN cohort c ON d.hadm_id = c.hadm_id
WHERE d.icd9_code LIKE ANY ({icd9})", icd9 = like_any(esrd_icd9)))
baseline <- cr %>% dplyr::filter(hr >= -base_before_h, hr <= aki_from_h) %>% dplyr::group_by(icustay_id) %>% dplyr::summarise(baseline_cr = min(val), .groups = "drop")
calc_aki <- function(cr, baseline, rrt, from_h, to_h) {
  cr %>%
    dplyr::filter(hr > from_h, hr <= to_h) %>%
    dplyr::inner_join(baseline, by = "icustay_id") %>%
    dplyr::mutate(ratio = round(val / baseline_cr, 4), rise = round(val - min48, 2),
                  stage = dplyr::case_when(ratio >= 3 | (val >= 4 & (ratio >= 1.5 | rise >= 0.3)) ~ 3, ratio >= 2 ~ 2, ratio >= 1.5 | rise >= 0.3 ~ 1, TRUE ~ 0)) %>%
    dplyr::select(icustay_id, hr, stage) %>%
    dplyr::bind_rows(rrt %>% dplyr::filter(hr > from_h, hr <= to_h) %>% dplyr::mutate(stage = 3)) %>%
    dplyr::filter(stage > 0) %>%
    dplyr::group_by(icustay_id) %>%
    dplyr::summarise(aki_stage = max(stage), aki_onset_hour = min(hr), .groups = "drop")
}
aki_early <- calc_aki(cr, baseline, rrt, -24, aki_from_h)
cr_followup <- unique(cr$icustay_id[cr$hr > aki_from_h & cr$hr <= aki_to_h])
s6 <- s5 %>% dplyr::filter(!icustay_id %in% esrd$icustay_id)
s7 <- s6 %>% dplyr::filter(icustay_id %in% baseline$icustay_id, icustay_id %in% cr_followup)
s8 <- s7 %>% dplyr::filter(!icustay_id %in% aki_early$icustay_id)
write_cohort(s8$icustay_id)

# Daily platelet and creatinine values ----
logm("Step 3: daily values, days ", min(ts_days), "-", max(ts_days))
ts_sql <- fill("
WITH raw AS (
  SELECT c.icustay_id, m.var,
         FLOOR(EXTRACT(EPOCH FROM le.charttime - c.intime) / 86400)::int AS day,
         le.valuenum AS val
  FROM mimiciii_icu.labevents le
  JOIN cohort c ON le.subject_id = c.subject_id
  JOIN {map} ON le.itemid = m.itemid
  WHERE le.itemid IN ({ids})
    AND le.valuenum IS NOT NULL
    AND le.charttime >= c.intime + INTERVAL '{d0} day'
    AND le.charttime <  c.intime + INTERVAL '{d1} day')
SELECT raw.icustay_id, raw.day, raw.var, AVG(raw.val) AS val
FROM raw JOIN {rng} ON raw.var = r.var
WHERE raw.val > r.lo AND raw.val <= r.hi
GROUP BY raw.icustay_id, raw.day, raw.var",
               map = item_map_sql(ts_items), ids = ids_sql(unlist(ts_items)),
               d0 = as.integer(min(ts_days)), d1 = as.integer(max(ts_days) + 1), rng = range_sql(ts_range))
ts <- run_sql(ts_sql) %>%
  dplyr::filter(day %in% ts_days) %>%
  tidyr::pivot_wider(names_from = var, values_from = val)
for (v in ts_vars) if (!v %in% names(ts)) ts[[v]] <- NA_real_
plt_n <- ts %>% dplyr::filter(!is.na(platelet_daily)) %>% dplyr::count(icustay_id, name = "platelet_days")
s9 <- s8 %>% dplyr::filter(icustay_id %in% plt_n$icustay_id[plt_n$platelet_days == length(ts_days)])
steps <- list(s1, s2, s3, s4, s5, s6, s7, s8, s9)
flow <- tibble::tibble(
  step = 1:9,
  step_name = c("All ICU stays in the database", paste0("Sepsis-3 with suspected infection from ", inf_before_h, " h before to ", inf_after_h, " h after ICU admission"), "First ICU stay with sepsis per patient", paste0("Age >= ", min_age, " years"), paste0("ICU stay >= ", min_icu_hours, " h"), "No end-stage renal disease or chronic dialysis", "Baseline creatinine and creatinine after 24 h available", "No AKI or renal replacement therapy within 24 h of ICU admission (eligible patients)", paste0("Platelet count on each day from day ", min(ts_days), " to day ", max(ts_days), " (final cohort)")),
  n_stays = sapply(steps, nrow),
  n_patients = sapply(steps, function(x) dplyr::n_distinct(x$subject_id))
) %>% dplyr::mutate(n_excluded = dplyr::lag(n_stays) - n_stays)
print(flow)
logm("Eligible patients: ", nrow(s8), "; final cohort: ", nrow(s9))

# Demographics, severity scores, comorbidities and outcomes ----
logm("Step 4: demographics, scores and outcomes")
base <- run_sql(fill("
SELECT c.subject_id, c.hadm_id, c.icustay_id, FLOOR(c.age) AS age, c.gender,
       CASE WHEN c.ethnicity LIKE 'WHITE%' THEN 'White'
            WHEN c.ethnicity LIKE 'BLACK%' THEN 'Black'
            WHEN c.ethnicity LIKE 'ASIAN%' THEN 'Asian'
            WHEN c.ethnicity LIKE 'HISPANIC%' OR c.ethnicity = 'SOUTH AMERICAN' THEN 'Hispanic'
            ELSE 'Other' END AS race,
       w.weight, g.mingcs AS gcs_min, s.sofa, s.sofa - COALESCE(s.coagulation, 0) AS modified_sofa,
       sp.sapsii, ch.charlson_comorbidity_index AS charlson,
       CASE WHEN c.deathtime IS NOT NULL AND c.deathtime <= c.outtime + INTERVAL '{tol} hour' THEN 1 ELSE 0 END AS icu_outcome,
       c.icu_los_days AS icu_los,
       c.hospital_expire_flag AS hos_outcome,
       EXTRACT(EPOCH FROM c.dischtime - c.admittime) / 86400 AS hos_los,
       EXTRACT(EPOCH FROM c.dischtime - c.intime) / 86400 AS hos_los_icu,
       EXTRACT(EPOCH FROM c.admittime - c.intime) / 3600 AS admit_hr,
       EXTRACT(EPOCH FROM COALESCE(c.deathtime, c.dod) - c.intime) / 86400 AS days_to_death
FROM cohort c
LEFT JOIN mimiciii_derived.weight_first_day w ON c.icustay_id = w.icustay_id
LEFT JOIN mimiciii_derived.gcs_first_day    g ON c.icustay_id = g.icustay_id
LEFT JOIN mimiciii_derived.sofa             s ON c.icustay_id = s.icustay_id
LEFT JOIN mimiciii_derived.sapsii          sp ON c.icustay_id = sp.icustay_id
LEFT JOIN mimiciii_derived.charlson        ch ON c.hadm_id = ch.hadm_id", tol = as.integer(icu_death_tol_h)))
for (sc in c("apsiii", "oasis", "lods")) {
  has_tbl <- run_sql(fill("SELECT COUNT(*) AS n_tbl FROM information_schema.columns WHERE table_schema = 'mimiciii_derived' AND table_name = '{t}' AND column_name = '{t}'", t = sc))$n_tbl > 0
  if (has_tbl) {
    base <- base %>% dplyr::left_join(run_sql(fill("SELECT c.icustay_id, MAX(x.{t}) AS {t} FROM mimiciii_derived.{t} x JOIN cohort c ON x.icustay_id = c.icustay_id GROUP BY c.icustay_id", t = sc)), by = "icustay_id")
  } else {
    base[[sc]] <- NA_real_
    logm("mimiciii_derived.", sc, " not found; score set to missing")
  }
}
hgt <- run_sql("
SELECT c.icustay_id,
       AVG(CASE WHEN ce.itemid IN (3485, 4188) THEN ce.valuenum ELSE ce.valuenum * 2.54 END) AS height
FROM mimiciii_icu.chartevents ce JOIN cohort c ON ce.icustay_id = c.icustay_id
WHERE (ce.error IS NULL OR ce.error = 0)
  AND ((ce.itemid IN (920, 1394, 4187, 3486) AND ce.valuenum BETWEEN 47 AND 90)
    OR (ce.itemid IN (3485, 4188) AND ce.valuenum BETWEEN 120 AND 230))
GROUP BY c.icustay_id")
base <- base %>%
  dplyr::left_join(hgt, by = "icustay_id") %>%
  dplyr::mutate(bmi = as.numeric(weight) / (as.numeric(height) / 100)^2,
                bmi = ifelse(bmi >= 10 & bmi <= 100, bmi, NA))
logm("Step 5: comorbidities and site of infection")
comorb_sql <- paste(sapply(names(comorb_icd9), function(n) fill(
  "MAX(CASE WHEN d.icd9_code LIKE ANY ({icd9}) THEN 1 ELSE 0 END) AS {nm}",
  icd9 = like_any(comorb_icd9[[n]]), nm = n)), collapse = ",\n  ")
comorb <- run_sql(fill("SELECT c.icustay_id,\n  {cols}\nFROM cohort c LEFT JOIN mimiciii_icu.diagnoses_icd d ON c.hadm_id = d.hadm_id GROUP BY c.icustay_id", cols = comorb_sql))
spleen <- run_sql(fill("
SELECT DISTINCT c.icustay_id
FROM mimiciii_icu.procedures_icd p JOIN cohort c ON p.hadm_id = c.hadm_id
WHERE p.icd9_code LIKE ANY ({icd9})", icd9 = like_any(splenectomy_icd9)))
comorb <- comorb %>%
  dplyr::mutate(asplenia = ifelse(icustay_id %in% spleen$icustay_id, 1, asplenia),
                infection_site = dplyr::case_when(site_pulmonary == 1 ~ "Pulmonary", site_abdominal == 1 ~ "Abdominal", site_urinary == 1 ~ "Urinary tract",
                                                  site_bloodstream == 1 ~ "Bloodstream", site_skin == 1 ~ "Skin/soft tissue", TRUE ~ "Other/unknown")) %>%
  dplyr::select(-dplyr::starts_with("site_"))
comorb_vars <- setdiff(names(comorb), "icustay_id")

# First-value extraction for vital signs and laboratory tests ----
first_value <- function(items, rng, source, t_from_h, t_to_h) {
  ids <- ids_sql(unlist(items))
  if (source == "chart") {
    from <- "mimiciii_icu.chartevents ce JOIN cohort c ON ce.icustay_id = c.icustay_id"
    val  <- fill("CASE WHEN ce.itemid IN ({f}) THEN (ce.valuenum - 32) / 1.8 ELSE ce.valuenum END", f = ids_sql(fahrenheit_items))
    err  <- "AND (ce.error IS NULL OR ce.error = 0)"
  } else {
    from <- "mimiciii_icu.labevents ce JOIN cohort c ON ce.subject_id = c.subject_id"
    val  <- "ce.valuenum"
    err  <- ""
  }
  sql <- fill("
WITH raw AS (
  SELECT c.icustay_id, ce.charttime, m.var, {val} AS val
  FROM {src}
  JOIN {map} ON ce.itemid = m.itemid
  WHERE ce.itemid IN ({ids}) {err}
    AND ce.valuenum IS NOT NULL
    AND ce.charttime >= c.intime + INTERVAL '{t0} hour'
    AND ce.charttime <  c.intime + INTERVAL '{t1} hour'),
ok AS (SELECT raw.* FROM raw JOIN {rng} ON raw.var = r.var WHERE raw.val > r.lo AND raw.val <= r.hi),
rk AS (SELECT icustay_id, var, val, RANK() OVER (PARTITION BY icustay_id, var ORDER BY charttime) AS rn FROM ok)
SELECT icustay_id, var, AVG(val) AS val FROM rk WHERE rn = 1 GROUP BY icustay_id, var",
              val = val, src = from, map = item_map_sql(items), ids = ids, err = err,
              t0 = as.integer(t_from_h), t1 = as.integer(t_to_h), rng = range_sql(rng))
  run_sql(sql) %>% tidyr::pivot_wider(names_from = var, values_from = val)
}

# Treatments within 24 h of ICU admission ----
logm("Step 6: treatments")
trt <- run_sql(fill("
WITH vent AS (
  SELECT DISTINCT c.icustay_id
  FROM mimiciii_derived.ventilation_durations v JOIN cohort c ON v.icustay_id = c.icustay_id
  WHERE v.starttime < c.intime + INTERVAL '{h} hour' AND v.endtime > c.intime),
vaso AS (
  SELECT DISTINCT c.icustay_id
  FROM mimiciii_derived.vasopressor_durations va JOIN cohort c ON va.icustay_id = c.icustay_id
  WHERE va.starttime < c.intime + INTERVAL '{h} hour' AND va.endtime > c.intime),
ie AS (
  SELECT DISTINCT c.icustay_id, di.label
  FROM mimiciii_icu.inputevents_cv i JOIN cohort c ON i.hadm_id = c.hadm_id
  JOIN mimiciii_icu.d_items di ON i.itemid = di.itemid
  WHERE i.charttime >= c.intime AND i.charttime < c.intime + INTERVAL '{h} hour'
    AND COALESCE(i.amount, i.rate, 0) > 0),
pr AS (
  SELECT DISTINCT c.icustay_id, p.drug
  FROM mimiciii_icu.prescriptions p JOIN cohort c ON p.hadm_id = c.hadm_id
  WHERE p.startdate::date <= (c.intime + INTERVAL '{h} hour')::date
    AND COALESCE(p.enddate, p.startdate)::date >= c.intime::date),
sed AS (SELECT DISTINCT icustay_id FROM ie WHERE label ILIKE ANY ({sedw})),
plt AS (SELECT DISTINCT icustay_id FROM ie WHERE label ILIKE '%platelet%'),
ins AS (SELECT icustay_id FROM ie WHERE label ILIKE '%insulin%' UNION SELECT icustay_id FROM pr WHERE drug ILIKE '%insulin%'),
hep AS (SELECT icustay_id FROM ie WHERE label ILIKE '%heparin%'
        UNION SELECT icustay_id FROM pr WHERE drug ILIKE '%heparin%' AND drug NOT ILIKE '%flush%' AND drug NOT ILIKE '%lock%' AND drug NOT ILIKE '%dwell%'),
neph AS (SELECT DISTINCT icustay_id FROM pr WHERE drug ILIKE ANY ({nephw}))
SELECT c.icustay_id,
       CASE WHEN vent.icustay_id IS NOT NULL THEN 1 ELSE 0 END AS mech_vent_24h,
       CASE WHEN vaso.icustay_id IS NOT NULL THEN 1 ELSE 0 END AS vasoactive_24h,
       CASE WHEN sed.icustay_id  IS NOT NULL THEN 1 ELSE 0 END AS sedative_24h,
       CASE WHEN ins.icustay_id  IS NOT NULL THEN 1 ELSE 0 END AS insulin_24h,
       CASE WHEN plt.icustay_id  IS NOT NULL THEN 1 ELSE 0 END AS platelet_transfusion,
       CASE WHEN hep.icustay_id  IS NOT NULL THEN 1 ELSE 0 END AS heparin_use,
       CASE WHEN neph.icustay_id IS NOT NULL THEN 1 ELSE 0 END AS nephrotoxic_drugs
FROM cohort c
LEFT JOIN vent ON c.icustay_id = vent.icustay_id
LEFT JOIN vaso ON c.icustay_id = vaso.icustay_id
LEFT JOIN sed  ON c.icustay_id = sed.icustay_id
LEFT JOIN ins  ON c.icustay_id = ins.icustay_id
LEFT JOIN plt  ON c.icustay_id = plt.icustay_id
LEFT JOIN hep  ON c.icustay_id = hep.icustay_id
LEFT JOIN neph ON c.icustay_id = neph.icustay_id", h = as.integer(trt_window_h), sedw = ilike_any(sedative_words), nephw = ilike_any(nephro_words)))

# Vital signs, laboratory values and detailed platelet and urine output records ----
logm("Step 7: vital signs")
vit <- first_value(vital_items, vital_range, "chart", 0, vital_window_h)
for (v in names(vital_items)) if (!v %in% names(vit)) vit[[v]] <- NA_real_
logm("Step 8: laboratory values")
lab <- first_value(lab_items, lab_range, "lab", -lab_before_h, lab_window_h)
for (v in names(lab_items)) if (!v %in% names(lab)) lab[[v]] <- NA_real_
plt_detail <- run_sql("
SELECT c.icustay_id, EXTRACT(EPOCH FROM le.charttime - c.intime) / 3600 AS hr, le.valuenum AS val
FROM mimiciii_icu.labevents le JOIN cohort c ON le.subject_id = c.subject_id
WHERE le.itemid = 51265 AND le.valuenum > 0 AND le.valuenum <= 2000
  AND le.charttime >= c.intime - INTERVAL '3 day' AND le.charttime < c.intime + INTERVAL '28 day'")
uo_detail <- run_sql("
SELECT * FROM (
  SELECT c.icustay_id, EXTRACT(EPOCH FROM u.charttime - c.intime) / 3600 AS hr,
         CASE WHEN (u.uo_rt_24hr < 0.3 AND u.uo_tm_24hr >= 24) OR (u.uo_rt_12hr = 0 AND u.uo_tm_12hr >= 12) THEN 3
              WHEN u.uo_rt_12hr < 0.5 AND u.uo_tm_12hr >= 12 THEN 2
              WHEN u.uo_rt_6hr < 0.5 AND u.uo_tm_6hr >= 6 THEN 1 ELSE 0 END AS stage
  FROM mimiciii_derived.kdigo_uo u JOIN cohort c ON u.icustay_id = c.icustay_id
  WHERE u.charttime < c.intime + INTERVAL '8 day') x
WHERE stage > 0")
DBI::dbDisconnect(con)

# Assemble and save the extraction ----
logm("Step 9: assembling the dataset")
aki <- calc_aki(cr, baseline, rrt, aki_from_h, aki_to_h)
static <- base %>%
  dplyr::left_join(sepsis, by = "icustay_id") %>%
  dplyr::left_join(baseline, by = "icustay_id") %>%
  dplyr::left_join(comorb, by = "icustay_id") %>%
  dplyr::left_join(vit, by = "icustay_id") %>%
  dplyr::left_join(lab, by = "icustay_id") %>%
  dplyr::left_join(trt, by = "icustay_id") %>%
  dplyr::left_join(aki, by = "icustay_id") %>%
  dplyr::left_join(plt_n, by = "icustay_id") %>%
  dplyr::mutate(aki = ifelse(is.na(aki_stage), 0, 1),
                aki_stage = dplyr::coalesce(aki_stage, 0),
                severe_aki = ifelse(aki_stage >= 2, 1, 0),
                platelet_days = dplyr::coalesce(as.integer(platelet_days), 0L),
                included = ifelse(icustay_id %in% s9$icustay_id, 1, 0))
for (n in names(fu_days)) {
  d <- fu_days[[n]]
  static[[paste0(n, "_outcome")]] <- ifelse(!is.na(static$days_to_death) & static$days_to_death <= d, 1, 0)
  static[[paste0(n, "_los")]] <- ifelse(static[[paste0(n, "_outcome")]] == 1, pmax(static$days_to_death, 0), d)
}
fu_cols <- as.vector(rbind(paste0(names(fu_days), "_outcome"), paste0(names(fu_days), "_los")))
rename_id <- function(d) dplyr::rename(d, stay_id = icustay_id)
saved <- list(static_all = rename_id(static), ts_all = rename_id(ts), cr = rename_id(cr), rrt = rename_id(rrt), plt_detail = rename_id(plt_detail), uo_detail = rename_id(uo_detail), flow = flow)
save(list = names(saved), envir = list2env(saved), file = raw_file)
static <- static %>% dplyr::filter(included == 1)
cat("New-onset AKI: ", sum(static$aki), " (", round(100 * mean(static$aki), 1), "%); severe AKI: ", sum(static$severe_aki), "\n", sep = "")
logm("Finished: ", nrow(static), " patients in the final cohort; saved ", raw_file, "; ", round(difftime(Sys.time(), t_start, units = "mins"), 1), " min")
