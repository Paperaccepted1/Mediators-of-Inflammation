# 04_cohort_characteristics.R
# Patient flow, Supplementary Tables 1-2, Supplementary Figure 1 and Table 1

# Figure 1: patient flow ----
rm(list = ls())
invisible(gc())
suppressPackageStartupMessages({library(tidyverse); library(patchwork); library(flextable); library(officer)})
options(stringsAsFactors = FALSE, scipen = 999)
load("analysis_data.RData")
names(flow_tab) <- c("cohort", "step", "step_name", "n_stays", "n_patients", "n_excluded")
if (.Platform$OS.type == "windows") windowsFonts(Arial = windowsFont("Arial"))
cohort_levels <- c("MIMIC-IV", "MIMIC-III")
cohort_title <- c("MIMIC-IV" = "MIMIC-IV v3.1", "MIMIC-III" = "MIMIC-III CareVue")
fmt_n <- function(n) formatC(n, format = "d", big.mark = ",")
fmt_np <- function(x) sprintf("%s (%.1f%%)", fmt_n(sum(x == 1, na.rm = TRUE)), 100 * mean(x == 1, na.rm = TRUE))
fmt_p_txt <- function(p) ifelse(is.na(p), "–", ifelse(p < 0.001, "<0.001", ifelse(p >= 0.9995, ">0.999", ifelse(p < 0.05 & round(p, 3) >= 0.05, sprintf("%.4f", p), sprintf("%.3f", p)))))
step_en <- c("ICU stays in the database", "Excluded: no sepsis by Sepsis-3 criteria with suspected infection from 24 h before to 24 h after ICU admission", "Excluded: not the first ICU stay with sepsis", "Excluded: aged < 18 years", "Excluded: ICU stay < 24 h", "Excluded: end-stage renal disease or chronic dialysis", "Excluded: no serum creatinine for baseline or after 24 h", "Excluded: AKI or renal replacement therapy within 24 h of ICU admission", "Excluded: incomplete daily in-hospital platelet counts from day 0 to day 7")
make_fig1 <- function(cn) {
  d <- dat %>% dplyr::filter(cohort == cn, included == 1)
  f <- flow_tab %>% dplyr::filter(cohort == cn) %>% dplyr::arrange(step)
  design <- data.frame(Section = "Cohort", Item = c("Database", "Data period", "Time zero", "Exposure", "Primary outcome", "Mortality follow-up"), Value = c(cohort_title[[cn]], ifelse(cn == "MIMIC-IV", "2008–2022", "2001–2008"), "ICU admission", "Daily platelet counts, day 0 to day 7", "New-onset AKI, 24 h to day 7", "In-hospital, 28 days and 1 year"), Note = "")
  flow <- data.frame(Section = "Flowchart", Item = step_en, Value = c(fmt_n(f$n_stays[1]), fmt_n(f$n_excluded[-1])), Note = c(paste0("Patients: ", fmt_n(f$n_patients[1])), paste0("Remaining: ", fmt_n(f$n_stays[-1]))))
  elig <- data.frame(Section = "Flowchart", Item = "Eligible patients", Value = fmt_n(f$n_stays[8]), Note = "")
  final <- data.frame(Section = "Flowchart", Item = c("Final analytic sample", "Group: no AKI", "Group: AKI"), Value = c(fmt_n(nrow(d)), fmt_np(1 - d$aki), fmt_np(d$aki)), Note = "")
  outcome <- data.frame(Section = "Outcome", Item = c("AKI, KDIGO stage 1", "AKI, KDIGO stage 2–3", "In-hospital death", "28-day death", "1-year death"), Value = c(fmt_np(as.numeric(d$aki_stage == 1)), fmt_np(d$severe_aki), fmt_np(d$hos_outcome), fmt_np(d$day28_outcome), fmt_np(d$year1_outcome)), Note = "")
  dplyr::bind_rows(design, flow[1:8, ], elig, flow[9, ], final, outcome) %>% dplyr::mutate(Section = paste0(cohort_title[[cn]], ": ", Section))
}
fig1_tab <- dplyr::bind_rows(lapply(cohort_levels, make_fig1)) %>% dplyr::mutate(Order = dplyr::row_number(), .before = 1)
print(fig1_tab, row.names = FALSE)

# Supplementary Table 1: included versus excluded patients ----
var_spec <- tibble::tribble(
  ~var, ~label, ~type, ~digits, ~section,
  "age", "Age, years", "num", 0, "Demographics",
  "male", "Male sex", "bin", 1, "Demographics",
  "weight", "Weight, kg", "num", 1, "Demographics",
  "bmi", "BMI, kg/m²", "num", 1, "Demographics",
  "apsiii", "APS III score", "num", 0, "Severity scores",
  "sapsii", "SAPS II score", "num", 0, "Severity scores",
  "oasis", "OASIS score", "num", 0, "Severity scores",
  "lods", "LODS score", "num", 0, "Severity scores",
  "sofa", "SOFA score", "num", 0, "Severity scores",
  "modified_sofa", "Modified SOFA score", "num", 0, "Severity scores",
  "gcs_min", "GCS score", "num", 0, "Severity scores",
  "charlson", "Charlson index", "num", 0, "Severity scores",
  "mbp", "MAP, mmHg", "num", 0, "Vital signs (first 24 h)",
  "sbp", "Systolic BP, mmHg", "num", 0, "Vital signs (first 24 h)",
  "dbp", "Diastolic BP, mmHg", "num", 0, "Vital signs (first 24 h)",
  "heart_rate", "Heart rate, bpm", "num", 0, "Vital signs (first 24 h)",
  "temperature", "Temperature, °C", "num", 1, "Vital signs (first 24 h)",
  "resp_rate", "Respiratory rate, /min", "num", 0, "Vital signs (first 24 h)",
  "spo2", "SpO₂, %", "num", 0, "Vital signs (first 24 h)",
  "baseline_cr", "Baseline creatinine, mg/dL", "num", 2, "Laboratory values (first 24 h)",
  "bun", "BUN, mg/dL", "num", 0, "Laboratory values (first 24 h)",
  "bicarbonate", "Bicarbonate, mmol/L", "num", 0, "Laboratory values (first 24 h)",
  "platelet", "Platelet count, ×10⁹/L", "num", 0, "Laboratory values (first 24 h)",
  "wbc", "White cell count, ×10⁹/L", "num", 1, "Laboratory values (first 24 h)",
  "hemoglobin", "Hemoglobin, g/dL", "num", 1, "Laboratory values (first 24 h)",
  "hematocrit", "Hematocrit, %", "num", 1, "Laboratory values (first 24 h)",
  "inr", "INR", "num", 2, "Laboratory values (first 24 h)",
  "pt", "PT, s", "num", 1, "Laboratory values (first 24 h)",
  "aptt", "aPTT, s", "num", 1, "Laboratory values (first 24 h)",
  "calcium", "Calcium, mg/dL", "num", 1, "Laboratory values (first 24 h)",
  "chloride", "Chloride, mmol/L", "num", 0, "Laboratory values (first 24 h)",
  "sodium", "Sodium, mmol/L", "num", 0, "Laboratory values (first 24 h)",
  "potassium", "Potassium, mmol/L", "num", 1, "Laboratory values (first 24 h)",
  "glucose", "Glucose, mg/dL", "num", 0, "Laboratory values (first 24 h)",
  "mech_vent_24h", "Mechanical ventilation", "bin", 1, "Treatments (first 24 h)",
  "vasoactive_24h", "Vasopressor use", "bin", 1, "Treatments (first 24 h)",
  "sedative_24h", "Sedative use", "bin", 1, "Treatments (first 24 h)",
  "insulin_24h", "Insulin use", "bin", 1, "Treatments (first 24 h)",
  "platelet_transfusion", "Platelet transfusion", "bin", 1, "Treatments (first 24 h)",
  "heparin_use", "Heparin use", "bin", 1, "Treatments (first 24 h)",
  "nephrotoxic_drugs", "Nephrotoxic drugs", "bin", 1, "Treatments (first 24 h)",
  "septic_shock", "Septic shock", "bin", 1, "Comorbidities and sepsis features",
  "diabetes", "Diabetes", "bin", 1, "Comorbidities and sepsis features",
  "hypertension", "Hypertension", "bin", 1, "Comorbidities and sepsis features",
  "heart_failure", "Heart failure", "bin", 1, "Comorbidities and sepsis features",
  "liver_disease", "Liver disease", "bin", 1, "Comorbidities and sepsis features",
  "renal_disease", "Renal disease", "bin", 1, "Comorbidities and sepsis features",
  "any_malignancy", "Any malignancy", "bin", 1, "Comorbidities and sepsis features",
  "chemo_heme_malig", "Chemotherapy or hematological malignancy", "bin", 1, "Comorbidities and sepsis features",
  "asplenia", "Asplenia", "bin", 1, "Comorbidities and sepsis features",
  "iron_deficiency", "Iron deficiency", "bin", 1, "Comorbidities and sepsis features",
  "chronic_inflammatory", "Chronic inflammatory disease", "bin", 1, "Comorbidities and sepsis features",
  "infection_site", "Site of infection", "cat", 1, "Comorbidities and sepsis features"
)
dat <- dat %>% dplyr::mutate(male = as.numeric(gender == "M"))
compare_tab <- function(d, grp, spec) {
  g <- d[[grp]]
  smd_num <- function(x) {v <- abs(mean(x[g == 1], na.rm = TRUE) - mean(x[g == 0], na.rm = TRUE)) / sqrt((stats::var(x[g == 1], na.rm = TRUE) + stats::var(x[g == 0], na.rm = TRUE)) / 2); ifelse(is.finite(v), sprintf("%.2f", v), "–")}
  smd_cat <- function(x) {
    m <- sapply(levels(x)[-1], function(l) x == l) * 1
    t <- colMeans(m[g == 1, , drop = FALSE]) - colMeans(m[g == 0, , drop = FALSE])
    s <- (stats::cov(m[g == 1, , drop = FALSE]) + stats::cov(m[g == 0, , drop = FALSE])) / 2
    tryCatch(sprintf("%.2f", sqrt(drop(t %*% solve(s) %*% t))), error = function(e) "–")
  }
  p_cat <- function(x) {
    tb <- table(x, g)
    tb <- tb[rowSums(tb) > 0, , drop = FALSE]
    if (nrow(tb) < 2 || ncol(tb) < 2) return(NA_real_)
    ct <- suppressWarnings(stats::chisq.test(tb, correct = FALSE))
    if (any(ct$expected < 5)) {set.seed(2026); stats::fisher.test(tb, simulate.p.value = nrow(tb) > 2, B = 10000)$p.value} else ct$p.value
  }
  np <- function(x) sprintf("%s (%.1f)", fmt_n(sum(x, na.rm = TRUE)), 100 * mean(x, na.rm = TRUE))
  rows <- list()
  for (sc in unique(spec$section)) {
    rows[[length(rows) + 1]] <- data.frame(Variable = sc, g0 = "", g1 = "", SMD = "", P = "", head = TRUE)
    for (i in which(spec$section == sc)) {
      x <- d[[spec$var[i]]]
      if (all(is.na(x))) {
        rows[[length(rows) + 1]] <- data.frame(Variable = spec$label[i], g0 = "–", g1 = "–", SMD = "–", P = "–", head = FALSE)
      } else if (spec$type[i] == "num") {
        x <- as.numeric(x)
        f <- paste0("%.", spec$digits[i], "f")
        q <- function(k) {v <- stats::quantile(x[g == k], c(0.5, 0.25, 0.75), na.rm = TRUE); sprintf(paste0(f, " [", f, ", ", f, "]"), v[1], v[2], v[3])}
        p <- tryCatch(stats::wilcox.test(x[g == 0], x[g == 1], exact = FALSE)$p.value, error = function(e) NA_real_)
        rows[[length(rows) + 1]] <- data.frame(Variable = spec$label[i], g0 = q(0), g1 = q(1), SMD = smd_num(x), P = fmt_p_txt(ifelse(is.nan(p), NA, p)), head = FALSE)
      } else if (spec$type[i] == "bin") {
        x <- as.numeric(x)
        rows[[length(rows) + 1]] <- data.frame(Variable = spec$label[i], g0 = np(x[g == 0]), g1 = np(x[g == 1]), SMD = smd_num(x), P = fmt_p_txt(p_cat(x)), head = FALSE)
      } else {
        x <- droplevels(x)
        rows[[length(rows) + 1]] <- data.frame(Variable = spec$label[i], g0 = "", g1 = "", SMD = smd_cat(x), P = fmt_p_txt(p_cat(x)), head = FALSE)
        for (l in site_all) rows[[length(rows) + 1]] <- data.frame(Variable = paste0("\u00a0\u00a0\u00a0", l), g0 = np(x[g == 0] == l), g1 = np(x[g == 1] == l), SMD = "", P = "", head = FALSE)
      }
    }
  }
  dplyr::bind_rows(rows)
}
site_all <- levels(dat$infection_site)
pair_tab <- function(d, grp, spec, labels) {
  tabs <- lapply(cohort_levels, function(cn) compare_tab(d %>% dplyr::filter(cohort == cn), grp, spec))
  n_txt <- lapply(cohort_levels, function(cn) {x <- d[[grp]][d$cohort == cn]; paste0(labels, "\n(n = ", fmt_n(c(sum(x == 0), sum(x == 1))), ")")})
  out <- cbind(tabs[[1]][, c("Variable", "g0", "g1", "SMD", "P")], tabs[[2]][, c("g0", "g1", "SMD", "P")])
  names(out) <- c("Variable", paste0(rep(c("a", "b"), each = 4), 1:4))
  list(tab = out, header = c("Variable", n_txt[[1]], "SMD", "P", n_txt[[2]], "SMD", "P"), head_rows = which(tabs[[1]]$head))
}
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
spec_s1 <- dplyr::bind_rows(var_spec %>% dplyr::filter(section %in% c("Demographics", "Severity scores", "Treatments (first 24 h)", "Comorbidities and sepsis features") | var %in% c("baseline_cr", "platelet", "wbc", "inr")), tibble::tribble(
  ~var, ~label, ~type, ~digits, ~section,
  "platelet_days", "Days with a platelet count (day 0–7)", "num", 0, "Hospital course and outcomes",
  "icu_los", "ICU stay, days", "num", 1, "Hospital course and outcomes",
  "hos_los", "Hospital stay, days", "num", 1, "Hospital course and outcomes",
  "aki", "New-onset AKI (24 h to day 7)", "bin", 1, "Hospital course and outcomes",
  "hos_outcome", "In-hospital death", "bin", 1, "Hospital course and outcomes",
  "day28_outcome", "28-day death", "bin", 1, "Hospital course and outcomes",
  "year1_outcome", "1-year death", "bin", 1, "Hospital course and outcomes"
))
s1 <- pair_tab(dat %>% dplyr::mutate(excluded = 1 - included), "excluded", spec_s1, c("Included", "Excluded"))
save_docx(s1$tab, "Supplementary Table 1.docx", "Supplementary Table 1. Comparison of included patients and patients excluded because of incomplete daily platelet counts between day 0 and day 7.", "Continuous variables are presented as median [IQR] and categorical variables as n (%), based on observed data. SMD, standardized mean difference; –, not available.", s1$header, groups = c(" " = 1, "MIMIC-IV v3.1" = 4, "MIMIC-III CareVue" = 4), head_rows = s1$head_rows, widths = c(5.6, 3.3, 3.3, 1.2, 1.4, 3.3, 3.3, 1.2, 1.4))

# Supplementary Table 2: missing data ----
miss_cell <- function(cn, v) {x <- dat[[v]][dat$cohort == cn & dat$included == 1]; sprintf("%s (%.1f)", fmt_n(sum(is.na(x))), 100 * mean(is.na(x)))}
handle_cell <- function(v) {
  one <- sapply(cohort_levels, function(cn) {
    x <- dat[[v]][dat$cohort == cn & dat$included == 1]
    z <- imp[[cn]][[1]]
    if (all(is.na(x))) "Not available" else if (!any(is.na(x))) "Complete" else if (!any(is.na(z[[v]][z$included == 1]))) "MI" else "Observed values only"
  })
  if (one[1] == one[2]) return(one[[1]])
  paste0(one[[1]], " (MIMIC-IV); ", one[[2]], " (MIMIC-III)")
}
imp <- lapply(imp, function(l) lapply(l, function(z) dplyr::mutate(z, male = as.numeric(gender == "M"))))
cov_vars <- sub("^gender$", "male", adjust_vars)
oth_vars <- setdiff(var_spec$var, cov_vars)
oth_vars <- oth_vars[sapply(oth_vars, function(v) any(is.na(dat[[v]][dat$included == 1])))]
make_rows <- function(vars) data.frame(Variable = var_spec$label[match(vars, var_spec$var)], iv = sapply(vars, function(v) miss_cell("MIMIC-IV", v)), iii = sapply(vars, function(v) miss_cell("MIMIC-III", v)), Handling = sapply(vars, handle_cell), row.names = NULL)
sec_row <- function(x) data.frame(Variable = x, iv = "", iii = "", Handling = "")
ward_cell <- function(cn) {w <- ward_tab[ward_tab$cohort == cn, ]; sprintf("%s (%.1f)", fmt_n(w$n_ward), 100 * w$n_ward / w$n_count)}
s2 <- dplyr::bind_rows(sec_row("Covariates in the multivariable models"), make_rows(cov_vars), sec_row("Other baseline variables"), if (length(oth_vars) > 0) make_rows(oth_vars), sec_row("Platelet counts on days 1–7"), data.frame(Variable = "Drawn on the ward after ICU discharge, n (%) of counts", iv = ward_cell("MIMIC-IV"), iii = ward_cell("MIMIC-III"), Handling = "Retained"))
n_inc <- sapply(cohort_levels, function(cn) sum(dat$cohort == cn & dat$included == 1))
save_docx(s2, "Supplementary Table 2.docx", "Supplementary Table 2. Missing data and their handling for covariates.", paste0("Values are n (%) of patients with missing data unless otherwise stated. MI, multiple imputation (", m_imp, " datasets, performed separately in each cohort)."), c("Variable", paste0("MIMIC-IV v3.1\n(n = ", fmt_n(n_inc[[1]]), ")"), paste0("MIMIC-III CareVue\n(n = ", fmt_n(n_inc[[2]]), ")"), "Handling"), head_rows = which(s2$iv == ""), widths = c(6.5, 3, 3, 4.5), landscape = FALSE, size = 8)

# Supplementary Figure 1: timing of suspected infection relative to ICU admission ----
cohort_cols <- c("MIMIC-IV" = "#3E6C9E", "MIMIC-III" = "#B0603F")
theme_pub <- theme_classic(base_size = 7, base_family = "Arial") + theme(axis.line = element_line(linewidth = 0.3, colour = "black"), axis.ticks = element_line(linewidth = 0.3, colour = "black"), axis.text = element_text(size = 6, colour = "black"), axis.title = element_text(size = 7), plot.title = element_text(size = 7, hjust = 0.5), plot.margin = margin(2, 2, 2, 2, "mm"))
save_pdf <- function(plot, file, width, height) {
  ggplot2::ggsave(paste0(file, ".pdf"), plot, width = width, height = height, units = "mm", device = grDevices::cairo_pdf)
}
onset_dat <- dat %>% dplyr::filter(included == 1) %>% dplyr::transmute(cohort, h = sepsis_onset_h)
if (any(onset_dat$h < -24 | onset_dat$h > 24)) stop(sum(onset_dat$h < -24 | onset_dat$h > 24), " patients outside the 24-h window around ICU admission")
onset_bin <- onset_dat %>% dplyr::mutate(bin = pmin(floor(h), 23)) %>% dplyr::count(cohort, bin, name = "n") %>% dplyr::group_by(cohort) %>% tidyr::complete(bin = -24:23, fill = list(n = 0)) %>% dplyr::mutate(pct = 100 * n / sum(n)) %>% dplyr::ungroup()
y_max <- max(onset_bin$pct) * 1.18
plot_onset <- function(cn) ggplot(onset_bin %>% dplyr::filter(cohort == cn), aes(x = bin + 0.5, y = pct)) + annotate("rect", xmin = -24, xmax = 0, ymin = 0, ymax = y_max, fill = "#F3EDE2") + annotate("rect", xmin = 0, xmax = 24, ymin = 0, ymax = y_max, fill = "#E6ECF0") + geom_col(width = 1, fill = cohort_cols[[cn]], colour = "white", linewidth = 0.1) + annotate("text", x = c(-12, 12), y = y_max * 0.97, label = c("Before ICU admission", "After ICU admission"), vjust = 1, size = 6 / ggplot2::.pt, family = "Arial") + scale_x_continuous(breaks = seq(-24, 24, 6), labels = abs, limits = c(-24, 24), expand = c(0, 0)) + scale_y_continuous(limits = c(0, y_max), expand = c(0, 0)) + labs(x = "Hours before or after ICU admission", y = "Patients (%)", title = cohort_title[[cn]]) + theme_pub
save_pdf(plot_onset("MIMIC-IV"), "Supplementary Figure 1A", width = 60, height = 50)
save_pdf(plot_onset("MIMIC-III"), "Supplementary Figure 1B", width = 60, height = 50)
fmt_h <- function(v) sprintf("%.1f h %s", abs(v), ifelse(v < 0, "before", "after"))
onset_sum <- onset_dat %>% dplyr::group_by(cohort) %>% dplyr::summarise(N = dplyr::n(), Median = stats::median(h), Q1 = stats::quantile(h, 0.25)[[1]], Q3 = stats::quantile(h, 0.75)[[1]], Before_n = sum(h < 0), Before_pct = 100 * mean(h < 0), .groups = "drop") %>% dplyr::mutate(Panel = ifelse(cohort == "MIMIC-IV", "A", "B"), Text = paste0("median ", fmt_h(Median), " ICU admission (IQR ", fmt_h(Q1), " to ", fmt_h(Q3), "); ", sprintf("%.1f%% before ICU admission", Before_pct)))
print(as.data.frame(onset_sum %>% dplyr::select(cohort, N, Text)), row.names = FALSE)

# Table 1: baseline characteristics by AKI status ----
t1 <- pair_tab(dat %>% dplyr::filter(included == 1), "aki", var_spec, c("No AKI", "AKI"))
save_docx(t1$tab, "Table 1.docx", "Table 1. Baseline characteristics of patients with sepsis stratified by AKI status in the MIMIC-IV v3.1 training cohort and the MIMIC-III CareVue temporal validation cohort.", "Continuous variables are presented as median [IQR] and categorical variables as n (%), based on observed data. MIMIC-IV codes patients older than 89 years as 91; the same value was assigned in MIMIC-III. SMD, standardized mean difference; –, not available.", t1$header, groups = c(" " = 1, "MIMIC-IV v3.1" = 4, "MIMIC-III CareVue" = 4), head_rows = t1$head_rows, widths = c(5.6, 3.3, 3.3, 1.2, 1.4, 3.3, 3.3, 1.2, 1.4))
cat("Final cohorts: MIMIC-IV ", n_inc[[1]], ", MIMIC-III ", n_inc[[2]], "\n", sep = "")
