# 07_trajectory_and_mortality.R
# Figure 5 and Supplementary Table 6; writes mortality_models.RData

# Figure 5: in-hospital, 28-day and 1-year mortality ----
rm(list = ls())
invisible(gc())
suppressPackageStartupMessages({library(tidyverse); library(patchwork); library(flextable); library(officer); library(survival); library(cmprsk)})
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
theme_pub <- theme_classic(base_size = 7, base_family = "Arial") + theme(axis.line = element_line(linewidth = 0.3, colour = "black"), axis.ticks = element_line(linewidth = 0.3, colour = "black"), axis.text = element_text(size = 6, colour = "black"), axis.title = element_text(size = 7), plot.title = element_text(size = 7, hjust = 0.5), plot.margin = margin(2, 2, 2, 2, "mm"), plot.tag = element_text(size = 11, face = "bold", family = "Arial"), legend.background = element_blank(), legend.key = element_blank(), legend.key.size = grid::unit(3, "mm"), legend.text = element_text(size = 6), legend.title = element_text(size = 6))
save_pdf <- function(plot, file, width, height) {
  ggplot2::ggsave(paste0(file, ".pdf"), plot, width = width, height = height, units = "mm", device = grDevices::cairo_pdf)
}
landmark <- 7
outs <- list(
  hosp = list(time = "hos_los_icu", status = "hos_outcome", label = "In-hospital death", xmax = 60, brk = c(7, 20, 40, 60), cuts = c(14, 28)),
  d28 = list(time = "day28_los", status = "day28_outcome", label = "28-day death", xmax = 28, brk = c(7, 14, 21, 28), cuts = 14),
  y1 = list(time = "year1_los", status = "year1_outcome", label = "1-year death", xmax = 365, brk = c(7, 120, 240, 365), cuts = c(30, 90))
)
prep <- function(d, o) d %>% dplyr::mutate(t_day = .data[[o$time]], status = .data[[o$status]]) %>% dplyr::filter(!is.na(t_day), t_day >= landmark) %>% dplyr::mutate(time_lm = pmax(t_day - landmark, 1 / 24))
drop_tab <- dplyr::bind_rows(lapply(cohort_levels, function(cn) dplyr::bind_rows(lapply(names(outs), function(k) {
  d <- ana %>% dplyr::filter(cohort == cn)
  data.frame(cohort = cn, outcome = outs[[k]]$label, N_total = nrow(d), N_used = nrow(prep(d, outs[[k]])))
}))))
print(drop_tab, row.names = FALSE)
calc_curve <- function(cn, k) {
  o <- outs[[k]]
  d <- prep(ana %>% dplyr::filter(cohort == cn), o)
  if (k == "hosp") {
    d2 <- d %>% dplyr::mutate(time_fg = ifelse(status == 1, time_lm, max(time_lm) + 1))
    f <- survival::survfit(survival::Surv(time_fg, status) ~ subtype, data = d2)
    p <- cmprsk::cuminc(d$time_lm, ifelse(d$status == 1, 1, 2), d$subtype)$Tests["1", "pv"]
    test <- "Gray's test"
  } else {
    f <- survival::survfit(survival::Surv(time_lm, status) ~ subtype, data = d)
    lr <- survival::survdiff(survival::Surv(time_lm, status) ~ subtype, data = d)
    p <- stats::pchisq(lr$chisq, length(lr$n) - 1, lower.tail = FALSE)
    test <- "Log-rank test"
  }
  st <- sub("^subtype=", "", rep(names(f$strata), f$strata))
  curve <- dplyr::bind_rows(data.frame(subtype = group_levels, time = landmark, est = 0), data.frame(subtype = st, time = f$time + landmark, est = 100 * (1 - f$surv))) %>% dplyr::filter(time <= o$xmax | k == "hosp")
  end <- curve %>% dplyr::group_by(subtype) %>% dplyr::summarise(est_end = max(est), .groups = "drop")
  curve <- curve %>% dplyr::filter(time <= o$xmax) %>% dplyr::group_by(subtype) %>% dplyr::group_modify(~ dplyr::bind_rows(.x, data.frame(time = o$xmax, est = max(.x$est)))) %>% dplyr::ungroup() %>% dplyr::mutate(subtype = factor(subtype, levels = group_levels)) %>% dplyr::arrange(subtype, time, est)
  risk <- tidyr::expand_grid(subtype = factor(group_levels, levels = group_levels), time = o$brk) %>% dplyr::rowwise() %>% dplyr::mutate(n = sum(d$subtype == subtype & d$t_day >= time), est = max(curve$est[curve$subtype == subtype & curve$time <= time])) %>% dplyr::ungroup()
  list(curve = curve, risk = risk, end = end, p = p, test = test)
}
keys <- expand.grid(k = names(outs), cn = cohort_levels, stringsAsFactors = FALSE)
cv <- lapply(seq_len(nrow(keys)), function(i) calc_curve(keys$cn[i], keys$k[i]))
plot_curve <- function(i) {
  o <- outs[[keys$k[i]]]
  y_top <- max(cv[[i]]$curve$est)
  y_max <- ceiling(y_top * 1.45 / 10) * 10
  ggplot(cv[[i]]$curve, aes(x = time, y = est, colour = subtype)) + geom_step(linewidth = 0.5) + annotate("text", x = o$xmax, y = y_max * 0.03, label = fmt_p(cv[[i]]$p), parse = TRUE, hjust = 1, vjust = 0, size = sz6, family = "Arial") + scale_colour_manual(values = subtype_cols, name = NULL) + scale_x_continuous(breaks = o$brk) + scale_y_continuous(breaks = seq(0, y_max, ifelse(y_max > 40, 20, 10))) + coord_cartesian(xlim = c(landmark, o$xmax), ylim = c(0, y_max), expand = FALSE, clip = "off") + labs(x = "Days since ICU admission", y = "Cumulative incidence (%)", title = paste0(keys$cn[i], ": ", sub("^I", "i", o$label)), tag = LETTERS[i]) + theme_pub + theme(legend.position = "inside", legend.position.inside = c(0.02, 1.02), legend.justification = c(0, 1), legend.key.size = grid::unit(2.6, "mm"), legend.key.spacing.y = grid::unit(0, "mm"), plot.margin = margin(1, 2.5, 1, 1, "mm"))
}
plot_risk <- function(i) {
  o <- outs[[keys$k[i]]]
  ggplot(cv[[i]]$risk, aes(x = time, y = subtype, label = n, colour = subtype)) + geom_text(size = sz6, family = "Arial") + scale_colour_manual(values = subtype_cols, guide = "none") + scale_y_discrete(limits = rev(group_levels), labels = rep("—", length(group_levels))) + coord_cartesian(xlim = c(landmark, o$xmax), ylim = c(0.4, length(group_levels) + 0.6), expand = FALSE, clip = "off") + labs(x = NULL, y = NULL, title = "Number at risk") + theme_pub + theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_blank(), axis.text.y = suppressWarnings(element_text(size = 8, face = "bold", colour = rev(unname(subtype_cols)), margin = margin(r = 2.5, unit = "mm"))), plot.title = element_text(size = 6, hjust = 0), plot.margin = margin(0, 2.5, 2, 1, "mm"))
}
for (i in seq_len(nrow(keys))) save_pdf(plot_curve(i) / plot_risk(i) + plot_layout(heights = c(3.2, 1.1)), paste0("Figure 5", LETTERS[i]), width = 40, height = 68)
fig5_tab <- dplyr::bind_rows(lapply(seq_len(nrow(keys)), function(i) {
  d <- prep(ana %>% dplyr::filter(cohort == keys$cn[i]), outs[[keys$k[i]]])
  s <- d %>% dplyr::group_by(subtype) %>% dplyr::summarise(N = dplyr::n(), Events = sum(status), .groups = "drop") %>% dplyr::mutate(subtype = as.character(subtype))
  w <- cv[[i]]$risk %>% dplyr::transmute(subtype = as.character(subtype), time, v = sprintf("%.1f%% (at risk %d)", est, n)) %>% tidyr::pivot_wider(names_from = time, values_from = v, names_prefix = "Day_")
  s %>% dplyr::left_join(cv[[i]]$end, by = "subtype") %>% dplyr::transmute(Panel = LETTERS[i], Category = paste(keys$cn[i], outs[[keys$k[i]]]$label, sep = ": "), Group = subtype, N, Events, Estimate = est_end, P_raw = cv[[i]]$p, Method = cv[[i]]$test, Text = sprintf("%.1f%% (%s/%s)", est_end, fmt_n(as.integer(Events)), fmt_n(N))) %>% dplyr::left_join(w, by = c("Group" = "subtype"))
}))
print(as.data.frame(fig5_tab %>% dplyr::transmute(Panel, Category, Group, Text, P = fmt_p_txt(P_raw))), row.names = FALSE)

# Supplementary Table 6: mortality models ----
expand_x <- function(d) {
  x <- stats::model.matrix(stats::as.formula(paste("~", paste(adjust_vars, collapse = " + "))), d)[, -1, drop = FALSE]
  colnames(x) <- make.names(colnames(x))
  x[, apply(x, 2, stats::sd) > 0, drop = FALSE]
}
cov_lab <- c(age = "age", genderM = "sex", bmi = "BMI", modified_sofa = "modified SOFA score", charlson = "Charlson index", baseline_cr = "baseline creatinine", mech_vent_24h = "mechanical ventilation", vasoactive_24h = "vasopressor use", liver_disease = "liver disease", platelet_transfusion = "platelet transfusion", heparin_use = "heparin use", nephrotoxic_drugs = "nephrotoxic drugs", chemo_heme_malig = "chemotherapy or hematological malignancy")
fit_mort <- function(cn, k) {
  o <- outs[[k]]
  ds <- lapply(imp_use[[cn]], function(z) {
    d <- prep(z, o)
    if (k == "hosp") d$time_lm <- ifelse(d$status == 1, d$time_lm, max(d$time_lm) + 1)
    cbind(d[, c("stay_id", "time_lm", "status", "subtype")], expand_x(d))
  })
  xs <- setdiff(names(ds[[1]]), c("stay_id", "time_lm", "status", "subtype"))
  f0 <- summary(survival::coxph(survival::Surv(time_lm, status) ~ subtype, data = ds[[1]]))
  form1 <- stats::as.formula(paste("survival::Surv(time_lm, status) ~ subtype +", paste(xs, collapse = " + ")))
  z1 <- survival::cox.zph(survival::coxph(form1, data = ds[[1]]))$table
  viol <- intersect(rownames(z1)[z1[, "p"] < 0.05], xs)
  if (length(viol) > 0) {
    ds <- lapply(ds, function(d) {
      s <- survival::survSplit(Surv(time_lm, status) ~ ., data = d, cut = o$cuts - landmark, episode = "period")
      for (v in viol) for (j in seq_len(length(o$cuts) + 1)) s[[paste0(v, "_t", j)]] <- s[[v]] * (s$period == j)
      s
    })
    xs2 <- c(setdiff(xs, viol), as.vector(outer(viol, seq_len(length(o$cuts) + 1), function(a, b) paste0(a, "_t", b))))
    form2 <- stats::as.formula(paste("survival::Surv(tstart, time_lm, status) ~ subtype +", paste(xs2, collapse = " + ")))
  } else {
    form2 <- form1
  }
  fits <- lapply(ds, function(d) survival::coxph(form2, data = d))
  d1 <- ds[[1]]
  z2 <- tryCatch(survival::cox.zph(survival::coxph(form2, data = d1))$table["GLOBAL", "p"], error = function(e) NA_real_)
  sub <- dplyr::bind_rows(lapply(setdiff(group_levels, ref_level), function(g) {
    tm <- paste0("subtype", g)
    r <- rubin_pool(sapply(fits, function(f) stats::coef(f)[[tm]]), sapply(fits, function(f) stats::vcov(f)[tm, tm]))
    data.frame(subtype = g, cHR = f0$conf.int[tm, 1], cLo = f0$conf.int[tm, 3], cHi = f0$conf.int[tm, 4], cP = f0$coefficients[tm, "Pr(>|z|)"], HR = exp(r$est), Lo = exp(r$lo), Hi = exp(r$hi), P = r$p)
  }))
  cnt <- prep(imp_use[[cn]][[1]], o) %>% dplyr::group_by(subtype = as.character(subtype)) %>% dplyr::summarise(N = dplyr::n(), Events = sum(status), .groups = "drop")
  vn <- unique(ifelse(grepl("^infection_site", viol), "site of infection", unname(cov_lab[viol])))
  data.frame(subtype = group_levels) %>% dplyr::left_join(cnt, by = "subtype") %>% dplyr::left_join(sub, by = "subtype") %>% dplyr::mutate(cohort = cn, k = k, outcome = o$label, zph_sub = z1["subtype", "p"], zph_global = z1["GLOBAL", "p"], zph_after = if (length(viol) > 0) z2 else NA_real_, viol = paste(vn, collapse = ", "), P_adj = stats::p.adjust(P, method = "BH"))
}
mort <- dplyr::bind_rows(lapply(seq_len(nrow(keys)), function(i) fit_mort(keys$cn[i], keys$k[i])))
mort <- mort %>% dplyr::left_join(dplyr::bind_rows(lapply(seq_len(nrow(keys)), function(i) cv[[i]]$end %>% dplyr::mutate(cohort = keys$cn[i], k = keys$k[i]))), by = c("subtype", "cohort", "k"))
save(mort, file = "mortality_models.RData")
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
s6 <- dplyr::bind_rows(lapply(seq_len(nrow(keys)), function(i) {
  r <- mort %>% dplyr::filter(cohort == keys$cn[i], k == keys$k[i]) %>% dplyr::arrange(match(subtype, group_levels))
  ref <- r$subtype == ref_level
  dplyr::bind_rows(data.frame(a = paste0(cohort_title[[keys$cn[i]]], ": ", sub("^I", "i", r$outcome[1])), h = fmt_p_txt(r$zph_sub[1]), i = fmt_p_txt(r$zph_global[1]), j = ifelse(is.na(r$zph_after[1]), "–", fmt_p_txt(r$zph_after[1])), head = TRUE), data.frame(a = paste0("\u00a0\u00a0\u00a0", r$subtype), b = sprintf("%s/%s", fmt_n(as.integer(r$Events)), fmt_n(r$N)), c = sprintf("%.1f", r$est_end), d = ifelse(ref, "Reference", fmt_ci(r$cHR, r$cLo, r$cHi)), e = ifelse(ref, "", fmt_p_txt(r$cP)), f = ifelse(ref, "Reference", fmt_ci(r$HR, r$Lo, r$Hi)), g = ifelse(ref, "", fmt_p_txt(r$P)), head = FALSE))
})) %>% dplyr::select(a, b, c, d, e, f, g, h, i, j, head)
hd6 <- which(s6$head)
s6 <- s6 %>% dplyr::select(-head)
s6[is.na(s6)] <- ""
viol_txt <- mort %>% dplyr::distinct(cohort, outcome, viol) %>% dplyr::filter(viol != "") %>% dplyr::mutate(t = paste0(cohort, ", ", tolower(outcome), ": ", viol))
drop_txt <- drop_tab %>% dplyr::filter(N_used < N_total) %>% dplyr::mutate(t = paste0(cohort, ", ", tolower(outcome), ": ", N_total - N_used))
note6 <- paste0("In-hospital death was analysed with Fine–Gray subdistribution hazard models (discharge alive as the competing event) and 28-day and 1-year death with Cox models, from day 7 after ICU admission; estimates were pooled across five imputed datasets. PH, proportional hazards (Schoenfeld residual tests); HR, hazard ratio (subdistribution HR for in-hospital death).", if (nrow(viol_txt) > 0) paste0(" Covariates that violated the PH assumption were entered with time-period interactions (", paste(viol_txt$t, collapse = "; "), ").") else "", if (nrow(drop_txt) > 0) paste0(" Patients no longer under follow-up on day 7 were not included (", paste(drop_txt$t, collapse = "; "), ").") else "")
save_docx(s6, "Supplementary Table 6.docx", "Supplementary Table 6. Association of platelet trajectory subtypes with in-hospital, 28-day and 1-year mortality from day 7 after ICU admission, with the Normal subtype as reference.", note6, c("Cohort and outcome", "Events/N", "Cumulative\nincidence, %", "Unadjusted HR\n(95% CI)", "P", "Adjusted HR\n(95% CI)", "P", "PH test P,\nsubtype", "PH test P,\nglobal", "PH test P, global\nafter interactions"), head_rows = hd6, widths = c(6, 2.2, 2, 3.2, 1.4, 3.2, 1.4, 1.9, 1.9, 2.5))
bad <- mort %>% dplyr::distinct(cohort, outcome, zph_sub) %>% dplyr::filter(zph_sub < 0.05)
if (nrow(bad) > 0) warning("Subtype term violates proportional hazards in: ", paste(bad$cohort, bad$outcome, collapse = "; "), call. = FALSE)
print(as.data.frame(mort %>% dplyr::transmute(cohort, outcome, subtype, Events, N, HR = fmt_ci(HR, Lo, Hi), P = fmt_p_txt(P), zph_global = fmt_p_txt(zph_global), viol)), row.names = FALSE)
cat("Mortality analyses completed\n")
