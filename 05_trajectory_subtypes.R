# 05_trajectory_subtypes.R
# Group-based trajectory modelling (flexmix), Supplementary Table 3, Figure 2, Table 2 and Supplementary Table 4; writes trajectory_subtypes.RData

# Supplementary Table 3: four-group trajectory models ----
rm(list = ls())
invisible(gc())
suppressPackageStartupMessages({library(flexmix); library(tidyverse); library(patchwork); library(flextable); library(officer)})
options(stringsAsFactors = FALSE, scipen = 999)
load("analysis_data.RData")
if (.Platform$OS.type == "windows") windowsFonts(Arial = windowsFont("Arial"))
cohort_levels <- c("MIMIC-IV", "MIMIC-III")
cohort_title <- c("MIMIC-IV" = "MIMIC-IV v3.1", "MIMIC-III" = "MIMIC-III CareVue")
K <- 4
group_levels <- c("High-normal", "Normal", "Low", "Very low")
ref_level <- "Normal"
gbtm_dat <- plt_day %>% dplyr::filter(day %in% plt_days) %>% dplyr::inner_join(dat %>% dplyr::filter(included == 1) %>% dplyr::select(cohort, stay_id), by = c("cohort", "stay_id")) %>% dplyr::transmute(cohort, id = stay_id, time = day, platelet = platelet_daily, log_plt = log(platelet_daily)) %>% dplyr::arrange(cohort, id, time)
gbtm_iv <- as.data.frame(gbtm_dat %>% dplyr::filter(cohort == "MIMIC-IV") %>% dplyr::select(id, time, log_plt))
gbtm_iii <- as.data.frame(gbtm_dat %>% dplyr::filter(cohort == "MIMIC-III") %>% dplyr::select(id, time, log_plt))
for (cn in cohort_levels) cat(cn, ": ", dplyr::n_distinct(gbtm_dat$id[gbtm_dat$cohort == cn]), " patients; days per patient: ", unique(table(gbtm_dat$id[gbtm_dat$cohort == cn])), "\n")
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
cat(format(Sys.time(), "%H:%M:%S"), "Fitting MIMIC-IV trajectory model\n")
set.seed(2026)
fit_iv <- fit_gbtm(gbtm_iv)
cat(format(Sys.time(), "%H:%M:%S"), "Done:", fit_iv$n_best, "of", fit_iv$n_start, "starts reached the best solution\n")
cat(format(Sys.time(), "%H:%M:%S"), "Fitting MIMIC-III trajectory model\n")
set.seed(2026)
fit_iii <- fit_gbtm(gbtm_iii)
cat(format(Sys.time(), "%H:%M:%S"), "Done:", fit_iii$n_best, "of", fit_iii$n_start, "starts reached the best solution\n")
fits <- list("MIMIC-IV" = fit_iv, "MIMIC-III" = fit_iii)
extract_fit <- function(cn) {
  fit <- fits[[cn]]
  pp <- as.data.frame(fit$pprob)
  pr <- as.matrix(pp[, paste0("prob", seq_len(K))])
  lev <- gbtm_dat %>% dplyr::filter(cohort == cn) %>% dplyr::group_by(id) %>% dplyr::summarise(m = mean(log_plt), .groups = "drop")
  mean_k <- tapply(lev$m[match(pp$id, lev$id)], factor(pp$class, levels = seq_len(K)), mean)
  if (any(is.na(mean_k))) stop(cn, ": empty trajectory group; increase nrep in fit_gbtm")
  ord <- order(mean_k, decreasing = TRUE)
  pr <- pr[, ord]
  cls <- match(pp$class, ord)
  appa <- sapply(seq_len(K), function(k) mean(pr[cls == k, k]))
  prop <- colMeans(pr)
  occ <- (appa / (1 - appa)) / (prop / (1 - prop))
  ent <- 1 + sum(pr * log(pmax(pr, 1e-300))) / (nrow(pr) * log(K))
  list(class = data.frame(cohort = cn, stay_id = pp$id, subtype = factor(group_levels[cls], levels = group_levels), prob_max = pr[cbind(seq_along(cls), cls)]), n = tabulate(cls, K), appa = appa, occ = occ, entropy = ent, appa_all = mean(pr[cbind(seq_along(cls), cls)]), np = fit$np, logLik = fit$loglik, AIC = fit$AIC, BIC = fit$BIC, conv = ifelse(fit$conv == 1, "Yes", "No"))
}
res <- stats::setNames(lapply(cohort_levels, extract_fit), cohort_levels)
for (cn in cohort_levels) if (res[[cn]]$conv != "Yes") warning(cn, ": trajectory model did not converge; increase nrep in fit_gbtm", call. = FALSE)
class_df <- dplyr::bind_rows(lapply(res, `[[`, "class"))
save(class_df, res, fits, K, group_levels, ref_level, file = "trajectory_subtypes.RData")
fmt_n <- function(n) formatC(n, format = "d", big.mark = ",")
fmt_p_txt <- function(p) ifelse(is.na(p), "–", ifelse(p < 0.001, "<0.001", ifelse(p >= 0.9995, ">0.999", ifelse(p < 0.05 & round(p, 3) >= 0.05, sprintf("%.4f", p), sprintf("%.3f", p)))))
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
col_fun <- function(cn) {
  r <- res[[cn]]
  f1 <- function(x) formatC(x, format = "f", digits = 1, big.mark = ",")
  c("", fmt_n(sum(r$n)), as.character(r$np), f1(r$logLik), f1(r$AIC), f1(r$BIC), sprintf("%.3f", r$entropy), sprintf("%.3f", r$appa_all), r$conv, "", sprintf("%s (%.1f)", fmt_n(r$n), 100 * r$n / sum(r$n)), "", sprintf("%.3f", r$appa), "", sprintf("%.1f", r$occ))
}
sub_rows <- paste0("\u00a0\u00a0\u00a0", group_levels)
s3 <- data.frame(Variable = c("Model fit", "Patients", "Parameters", "Log-likelihood", "AIC", "BIC", "Entropy", "APPA, overall", "Converged", "Patients per subtype, n (%)", sub_rows, "APPA by subtype", sub_rows, "OCC by subtype", sub_rows), iv = col_fun("MIMIC-IV"), iii = col_fun("MIMIC-III"))
save_docx(s3, "Supplementary Table 3.docx", "Supplementary Table 3. Fit and classification statistics of the four-group trajectory models in the MIMIC-IV v3.1 and MIMIC-III CareVue cohorts.", paste0("Group-based trajectory models with quadratic time trends and no random effects, fitted to log-transformed daily platelet counts separately in each cohort (flexmix version ", as.character(utils::packageVersion("flexmix")), "). APPA, average posterior probability of assignment; OCC, odds of correct classification."), c("Index", cohort_title[["MIMIC-IV"]], cohort_title[["MIMIC-III"]]), head_rows = which(s3$iv == ""), widths = c(6, 4, 4), landscape = FALSE, size = 8.5)
print(s3, row.names = FALSE)

# Figure 2: platelet trajectory subtypes ----
theme_pub <- theme_classic(base_size = 7, base_family = "Arial") + theme(axis.line = element_line(linewidth = 0.3, colour = "black"), axis.ticks = element_line(linewidth = 0.3, colour = "black"), axis.text = element_text(size = 6, colour = "black"), axis.title = element_text(size = 7), plot.title = element_text(size = 7, hjust = 0.5), plot.margin = margin(2, 2, 2, 2, "mm"))
subtype_cols <- stats::setNames(c("#C9963A", "#5E9C8B", "#3E6C9E", "#9B2F3F"), group_levels)
save_pdf <- function(plot, file, width, height) {
  ggplot2::ggsave(paste0(file, ".pdf"), plot, width = width, height = height, units = "mm", device = grDevices::cairo_pdf)
}
traj <- gbtm_dat %>% dplyr::inner_join(class_df, by = c("cohort", "id" = "stay_id")) %>% dplyr::group_by(cohort, subtype, day = time) %>% dplyr::summarise(N = dplyr::n(), Mean = mean(platelet), SD = stats::sd(platelet), .groups = "drop") %>% dplyr::mutate(Lower = Mean - 1.96 * SD / sqrt(N), Upper = Mean + 1.96 * SD / sqrt(N))
smooth_fun <- function(d) {
  sp <- function(y) stats::spline(d$day, y, n = 141, method = "natural")
  data.frame(day = sp(d$Mean)$x, Mean = sp(d$Mean)$y, Lower = sp(d$Lower)$y, Upper = sp(d$Upper)$y)
}
traj_sm <- traj %>% dplyr::group_by(cohort, subtype) %>% dplyr::group_modify(~ smooth_fun(.x)) %>% dplyr::ungroup()
y_top <- ceiling(max(traj$Upper) / 100) * 100
plot_traj <- function(cn) {
  n <- res[[cn]]$n
  lab <- stats::setNames(sprintf("%s: %s (%.1f%%)", group_levels, fmt_n(n), 100 * n / sum(n)), group_levels)
  d <- traj %>% dplyr::filter(cohort == cn)
  ds <- traj_sm %>% dplyr::filter(cohort == cn)
  ggplot(ds, aes(x = day, y = Mean, colour = subtype, fill = subtype)) + geom_ribbon(aes(ymin = Lower, ymax = Upper), alpha = 0.2, colour = NA) + geom_line(linewidth = 0.5) + geom_point(data = d, size = 0.9) + scale_colour_manual(values = subtype_cols, labels = lab, name = NULL) + scale_fill_manual(values = subtype_cols, labels = lab, name = NULL) + scale_x_continuous(breaks = plt_days) + scale_y_continuous(limits = c(0, y_top), breaks = seq(0, y_top, 100), expand = c(0, 0)) + guides(colour = guide_legend(nrow = 2, byrow = TRUE), fill = guide_legend(nrow = 2, byrow = TRUE)) + labs(x = "Days since ICU admission", y = expression("Platelet count (×"*10^9*"/L)"), title = cohort_title[[cn]]) + theme_pub + theme(legend.position = "top", legend.background = element_blank(), legend.key = element_blank(), legend.key.size = grid::unit(3, "mm"), legend.text = element_text(size = 6), legend.location = "plot", legend.key.spacing.x = grid::unit(1.5, "mm"), legend.key.spacing.y = grid::unit(0, "mm"), legend.margin = margin(0, 0, 0, 0), legend.box.spacing = grid::unit(1, "mm"))
}
save_pdf(plot_traj("MIMIC-IV"), "Figure 2A", width = 60, height = 68)
save_pdf(plot_traj("MIMIC-III"), "Figure 2B", width = 60, height = 68)
fig2_sum <- traj %>% dplyr::group_by(cohort, subtype) %>% dplyr::summarise(N = N[1], Day0_mean = Mean[day == 0], Nadir_mean = min(Mean), Nadir_day = day[which.min(Mean)], Day7_mean = Mean[day == 7], .groups = "drop") %>% dplyr::group_by(cohort) %>% dplyr::mutate(Percent = 100 * N / sum(N), Panel = ifelse(cohort == "MIMIC-IV", "A", "B"), Text = sprintf("n = %s, %.1f%%; %.1f to %.1f, nadir %.1f on day %d", fmt_n(N), Percent, Day0_mean, Day7_mean, Nadir_mean, as.integer(Nadir_day))) %>% dplyr::ungroup()
print(as.data.frame(fig2_sum %>% dplyr::select(cohort, subtype, Text)), row.names = FALSE)

# Table 2: baseline characteristics by subtype in MIMIC-IV ----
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
base_dat <- dat %>% dplyr::filter(included == 1) %>% dplyr::mutate(male = as.numeric(gender == "M")) %>% dplyr::inner_join(class_df %>% dplyr::select(cohort, stay_id, subtype), by = c("cohort", "stay_id"))
site_all <- levels(base_dat$infection_site)
subtype_tab <- function(cn) {
  d <- base_dat %>% dplyr::filter(cohort == cn)
  g <- d$subtype
  smd_max <- function(x) {
    m <- tapply(x, g, mean, na.rm = TRUE)
    n <- tapply(!is.na(x), g, sum)
    v <- tapply(x, g, stats::var, na.rm = TRUE)
    max(abs(m - mean(x, na.rm = TRUE)), na.rm = TRUE) / sqrt(sum((n - 1) * v, na.rm = TRUE) / (sum(n) - K))
  }
  fmt_smd <- function(v) ifelse(is.finite(v), sprintf("%.2f", v), "–")
  p_cat <- function(x) {
    tb <- table(x, g)
    tb <- tb[rowSums(tb) > 0, , drop = FALSE]
    if (nrow(tb) < 2) return(NA_real_)
    ct <- suppressWarnings(stats::chisq.test(tb, correct = FALSE))
    if (any(ct$expected < 5)) {set.seed(2026); stats::fisher.test(tb, simulate.p.value = TRUE, B = 10000)$p.value} else ct$p.value
  }
  np <- function(x) sprintf("%s (%.1f)", fmt_n(sum(x, na.rm = TRUE)), 100 * mean(x, na.rm = TRUE))
  one <- function(label, vals, smd, p, head = FALSE) data.frame(Variable = label, g1 = vals[1], g2 = vals[2], g3 = vals[3], g4 = vals[4], SMD = smd, P = p, head = head, row.names = NULL)
  rows <- list()
  for (sc in unique(var_spec$section)) {
    rows[[length(rows) + 1]] <- one(sc, rep("", K), "", "", TRUE)
    for (i in which(var_spec$section == sc)) {
      x <- d[[var_spec$var[i]]]
      if (all(is.na(x))) next
      if (var_spec$type[i] == "num") {
        x <- as.numeric(x)
        f <- paste0("%.", var_spec$digits[i], "f")
        vals <- sapply(group_levels, function(k) {v <- stats::quantile(x[g == k], c(0.5, 0.25, 0.75), na.rm = TRUE); sprintf(paste0(f, " [", f, ", ", f, "]"), v[1], v[2], v[3])})
        p <- tryCatch(stats::kruskal.test(x, g)$p.value, error = function(e) NA_real_)
        rows[[length(rows) + 1]] <- one(var_spec$label[i], vals, fmt_smd(smd_max(x)), fmt_p_txt(ifelse(is.nan(p), NA, p)))
      } else if (var_spec$type[i] == "bin") {
        x <- as.numeric(x)
        rows[[length(rows) + 1]] <- one(var_spec$label[i], sapply(group_levels, function(k) np(x[g == k])), fmt_smd(smd_max(x)), fmt_p_txt(p_cat(x)))
      } else {
        s <- sapply(site_all, function(l) smd_max(as.numeric(x == l)))
        rows[[length(rows) + 1]] <- one(var_spec$label[i], rep("", K), fmt_smd(max(s[is.finite(s)])), fmt_p_txt(p_cat(x)))
        for (l in site_all) rows[[length(rows) + 1]] <- one(paste0("\u00a0\u00a0\u00a0", l), sapply(group_levels, function(k) np(x[g == k] == l)), "", "")
      }
    }
  }
  tab <- dplyr::bind_rows(rows)
  hd <- c("Variable", sprintf("%s\n(n = %s)", group_levels, fmt_n(as.integer(table(g)))), "SMD", "P")
  list(tab = tab[, 1:7], header = hd, head_rows = which(tab$head))
}
note_txt <- "Continuous variables are presented as median [IQR] and categorical variables as n (%), based on observed data. SMD is the maximum standardized difference between each subtype and the overall cohort."
t2 <- subtype_tab("MIMIC-IV")
save_docx(t2$tab, "Table 2.docx", "Table 2. Baseline characteristics by platelet trajectory subtype in the MIMIC-IV v3.1 cohort.", note_txt, t2$header, head_rows = t2$head_rows, widths = c(6.5, 3.7, 3.7, 3.7, 3.7, 1.5, 1.6))

# Supplementary Table 4: baseline characteristics by subtype in MIMIC-III ----
t4 <- subtype_tab("MIMIC-III")
save_docx(t4$tab, "Supplementary Table 4.docx", "Supplementary Table 4. Baseline characteristics by platelet trajectory subtype in the MIMIC-III CareVue cohort.", note_txt, t4$header, head_rows = t4$head_rows, widths = c(6.5, 3.7, 3.7, 3.7, 3.7, 1.5, 1.6))
print(as.data.frame(fig2_sum %>% dplyr::select(cohort, subtype, Text)), row.names = FALSE)
cat("Trajectory subtypes completed\n")
