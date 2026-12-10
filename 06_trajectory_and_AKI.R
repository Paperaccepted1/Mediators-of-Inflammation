# 06_trajectory_and_AKI.R
# Figure 3, Figure 4 and Supplementary Table 5; writes AKI_models.RData

# Figure 3: AKI incidence and adjusted effects ----
rm(list = ls())
invisible(gc())
suppressPackageStartupMessages({library(tidyverse); library(patchwork); library(flextable); library(officer); library(survival); library(logistf); library(splines); library(pROC)})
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
stage_levels <- c("No AKI", "Stage 1", "Stage 2–3")
stage_cols <- stats::setNames(c("#C9D8E2", "#D9A45F", "#8E2F3C"), stage_levels)
ana <- ana %>% dplyr::mutate(stage = factor(stage_levels[1 + (aki_stage >= 1) + (aki_stage >= 2)], levels = stage_levels))
inc <- ana %>% dplyr::group_by(cohort, subtype) %>% dplyr::summarise(N = dplyr::n(), n_s1 = sum(aki_stage == 1), n_severe = sum(severe_aki == 1), n_aki = sum(aki == 1), .groups = "drop") %>% dplyr::rowwise() %>% dplyr::mutate(rate = 100 * n_aki / N, lo = 100 * stats::binom.test(n_aki, N)$conf.int[1], hi = 100 * stats::binom.test(n_aki, N)$conf.int[2]) %>% dplyr::ungroup()
pw <- dplyr::bind_rows(lapply(cohort_levels, function(cn) {
  d <- ana %>% dplyr::filter(cohort == cn)
  p <- sapply(setdiff(group_levels, ref_level), function(g) {
    tb <- table(droplevels(d$subtype[d$subtype %in% c(g, ref_level)]), d$aki[d$subtype %in% c(g, ref_level)])
    ct <- suppressWarnings(stats::chisq.test(tb, correct = FALSE))
    if (any(ct$expected < 5)) stats::fisher.test(tb)$p.value else ct$p.value
  })
  data.frame(cohort = cn, subtype = names(p), P_raw = unname(p), P_adj = stats::p.adjust(p, method = "bonferroni"), P_overall = suppressWarnings(stats::chisq.test(table(d$subtype, d$aki)))$p.value)
}))
plot_bar <- function(cn) {
  d <- ana %>% dplyr::filter(cohort == cn) %>% dplyr::count(subtype, stage) %>% dplyr::group_by(subtype) %>% dplyr::mutate(pct = 100 * n / sum(n)) %>% dplyr::ungroup() %>% dplyr::mutate(stage = factor(stage, levels = rev(stage_levels)))
  l <- inc %>% dplyr::filter(cohort == cn) %>% dplyr::mutate(lab = sprintf("%.1f%%\n%s/%s", rate, fmt_n(n_aki), fmt_n(N)))
  p <- ggplot(d, aes(x = subtype, y = pct, fill = stage)) + geom_col(width = 0.65, colour = "white", linewidth = 0.2) + geom_text(data = l, aes(x = subtype, y = 103, label = lab), inherit.aes = FALSE, vjust = 0, size = sz6, lineheight = 0.9, family = "Arial") + scale_fill_manual(values = stage_cols, breaks = stage_levels, name = NULL) + scale_y_continuous(limits = c(0, 164), breaks = seq(0, 100, 25), expand = c(0, 0)) + guides(y = guide_axis(cap = "upper")) + labs(x = NULL, y = "Patients (%)", title = cohort_title[[cn]]) + theme_pub + theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = grid::unit(1, "mm"))
  x_ref <- match(ref_level, group_levels)
  g_ord <- setdiff(group_levels, ref_level)
  g_ord <- g_ord[order(abs(match(g_ord, group_levels) - x_ref), -match(g_ord, group_levels))]
  for (j in seq_along(g_ord)) {
    x_g <- match(g_ord[j], group_levels)
    y_j <- 125 + (j - 1) * 13
    p <- p + annotate("segment", x = x_g, xend = x_ref, y = y_j, yend = y_j, linewidth = 0.3) + annotate("text", x = (x_g + x_ref) / 2, y = y_j + 1.5, label = fmt_p(pw$P_adj[pw$cohort == cn & pw$subtype == g_ord[j]]), parse = TRUE, vjust = 0, size = sz6, family = "Arial")
  }
  p
}
fit_one <- function(d, outcome, firth) {
  form <- stats::as.formula(paste(outcome, "~ subtype +", paste(adjust_vars, collapse = " + ")))
  if (firth) {
    f <- logistf::logistf(form, data = d, pl = FALSE, control = logistf::logistf.control(maxit = 200))
    list(b = f$coefficients, v = f$var, form = form)
  } else {
    f <- stats::glm(form, data = d, family = stats::binomial())
    list(b = stats::coef(f), v = stats::vcov(f), form = form)
  }
}
fit_adj <- function(cn, outcome, firth, label) {
  ds <- imp_use[[cn]]
  fits <- lapply(ds, fit_one, outcome = outcome, firth = firth)
  nm <- names(fits[[1]]$b)
  dfcom <- nrow(ds[[1]]) - length(nm)
  risk <- function(d, f, g) {
    d$subtype <- factor(g, levels = levels(d$subtype))
    x <- stats::model.matrix(stats::delete.response(stats::terms(f$form)), d)[, nm, drop = FALSE]
    pr <- stats::plogis(drop(x %*% f$b))
    list(r = mean(pr), g = colMeans(pr * (1 - pr) * x))
  }
  out <- dplyr::bind_rows(lapply(setdiff(group_levels, ref_level), function(g) {
    j <- match(paste0("subtype", g), nm)
    o <- rubin_pool(sapply(fits, function(f) f$b[j]), sapply(fits, function(f) f$v[j, j]), dfcom)
    rd <- lapply(seq_along(ds), function(i) {
      r1 <- risk(ds[[i]], fits[[i]], g)
      r0 <- risk(ds[[i]], fits[[i]], ref_level)
      gr <- r1$g - r0$g
      c(r1$r - r0$r, drop(t(gr) %*% fits[[i]]$v %*% gr))
    })
    r <- rubin_pool(sapply(rd, `[`, 1), sapply(rd, `[`, 2), dfcom)
    data.frame(subtype = g, OR = exp(o$est), OR_lo = exp(o$lo), OR_hi = exp(o$hi), P_raw = o$p, RD = 100 * r$est, RD_lo = 100 * r$lo, RD_hi = 100 * r$hi)
  }))
  cnt <- ds[[1]] %>% dplyr::group_by(subtype = as.character(subtype)) %>% dplyr::summarise(N = dplyr::n(), Events = sum(.data[[outcome]] == 1), .groups = "drop")
  data.frame(subtype = group_levels) %>% dplyr::left_join(cnt, by = "subtype") %>% dplyr::left_join(out, by = "subtype") %>% dplyr::mutate(P_adj = stats::p.adjust(P_raw, method = "BH"), cohort = cn, outcome = label, N_total = nrow(ds[[1]]), Method = ifelse(firth, "Firth logistic regression, MI (m = 5)", "Logistic regression, MI (m = 5)"))
}
cat("Fitting multivariable models\n")
mod <- dplyr::bind_rows(lapply(cohort_levels, function(cn) dplyr::bind_rows(fit_adj(cn, "aki", FALSE, "AKI of any stage"), fit_adj(cn, "severe_aki", TRUE, "Severe AKI (stage 2–3)"))))
save(mod, inc, pw, file = "AKI_models.RData")
plot_forest <- function(lab) {
  d <- dplyr::bind_rows(lapply(cohort_levels, function(cn) dplyr::bind_rows(data.frame(name = cohort_title[[cn]], head = TRUE), mod %>% dplyr::filter(cohort == cn, outcome == lab) %>% dplyr::arrange(match(subtype, group_levels)) %>% dplyr::mutate(name = subtype, head = FALSE)))) %>% dplyr::mutate(y = rev(dplyr::row_number()), is_ref = !head & is.na(OR), ev = ifelse(head, "", sprintf("%s/%s", fmt_n(Events), fmt_n(N))), or_txt = ifelse(head, "", ifelse(is_ref, "Reference", fmt_ci(OR, OR_lo, OR_hi))), rd_txt = ifelse(head, "", ifelse(is_ref, "Reference", fmt_ci(RD, RD_lo, RD_hi, 1, " to "))), p_txt = ifelse(head | is_ref, "", fmt_p_txt(P_raw)))
  y_lim <- c(0.4, nrow(d) + 1.6)
  y_hd <- nrow(d) + 1
  col_txt <- function(v, header, x = 0.5, hj = 0.5, parse = FALSE) ggplot(d, aes(y = y)) + geom_text(aes(x = x, label = .data[[v]], fontface = ifelse(head, "bold", "plain")), hjust = hj, size = sz6, family = "Arial") + annotate("text", x = x, y = y_hd, label = header, parse = parse, fontface = if (parse) "plain" else "bold", hjust = hj, size = sz6, family = "Arial") + scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = y_lim, expand = c(0, 0)) + coord_cartesian(clip = "off") + theme_void()
  e <- d %>% dplyr::filter(!is.na(OR))
  rng <- range(c(e$OR_lo, e$OR_hi, 1))
  brk <- c(0.0625, 0.125, 0.25, 0.5, 1, 2, 4, 8, 16)
  brk <- brk[brk >= rng[1] / 1.2 & brk <= rng[2] * 1.2]
  if (length(brk) > 4) brk <- brk[brk %in% c(0.0625, 0.25, 1, 4, 16)]
  p_f <- ggplot(e, aes(y = y, colour = subtype)) + annotate("segment", x = 1, xend = 1, y = 0.4, yend = nrow(d) + 0.5, linetype = "dashed", linewidth = 0.3) + geom_segment(aes(x = OR_lo, xend = OR_hi, yend = y), linewidth = 0.5) + geom_point(aes(x = OR), shape = 15, size = 1.3) + scale_x_log10(breaks = brk, labels = function(x) format(x, drop0trailing = TRUE, trim = TRUE)) + scale_y_continuous(limits = y_lim, expand = c(0, 0)) + scale_colour_manual(values = subtype_cols, guide = "none") + labs(x = "Adjusted odds ratio", y = NULL) + theme_pub + theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_blank(), plot.margin = margin(0, 1, 1, 1, "mm"))
  full <- col_txt("name", "Subtype", 0, 0) + col_txt("ev", "Events/N") + p_f + col_txt("or_txt", "OR (95% CI)") + col_txt("p_txt", "italic(P)", parse = TRUE) + col_txt("rd_txt", "Risk difference (%)") + plot_layout(widths = c(1.25, 0.8, 1.7, 1.15, 0.5, 1.4)) + plot_annotation(title = lab, theme = theme(plot.title = element_text(size = 7, hjust = 0.5, family = "Arial"), plot.margin = margin(1, 1, 1, 4, "mm")))
  wrap_elements(full = full)
}
save_pdf(plot_bar("MIMIC-IV"), "Figure 3A", width = 60, height = 58)
save_pdf(plot_bar("MIMIC-III"), "Figure 3B", width = 60, height = 58)
save_pdf(plot_forest("AKI of any stage"), "Figure 3C", width = 120, height = 46)
save_pdf(plot_forest("Severe AKI (stage 2–3)"), "Figure 3D", width = 120, height = 46)
fig3_mod <- mod %>% dplyr::transmute(Panel = ifelse(outcome == "AKI of any stage", "C", "D"), Category = paste(cohort, outcome, sep = ": "), Group = subtype, N, Events, Estimate = OR, Lower_95CI = OR_lo, Upper_95CI = OR_hi, P_raw, P_adj, RD, RD_lo, RD_hi, N_model = N_total, Method, OR_text = ifelse(is.na(OR), "Reference", fmt_ci(OR, OR_lo, OR_hi)), P_text = fmt_p_txt(P_raw), RD_text = ifelse(is.na(OR), "Reference", fmt_ci(RD, RD_lo, RD_hi, 1, " to ")))
print(as.data.frame(fig3_mod %>% dplyr::select(Category, Group, Events, N, OR_text, P_text, RD_text)), row.names = FALSE)

# Figure 4: AKI timing and platelet nadir ----
ana <- ana %>% dplyr::mutate(aki_day = ifelse(aki == 1, aki_onset_hour / 24, 7))
t_breaks <- 1:7
calc_ci <- function(cn) {
  d <- ana %>% dplyr::filter(cohort == cn)
  f <- survival::survfit(survival::Surv(aki_day, aki) ~ subtype, data = d)
  st <- sub("^subtype=", "", rep(names(f$strata), f$strata))
  curve <- dplyr::bind_rows(data.frame(subtype = group_levels, time = 1, ci = 0), data.frame(subtype = st, time = f$time, ci = 100 * (1 - f$surv)), ) %>% dplyr::group_by(subtype) %>% dplyr::group_modify(~ dplyr::bind_rows(.x, data.frame(time = 7, ci = max(.x$ci)))) %>% dplyr::ungroup() %>% dplyr::mutate(subtype = factor(subtype, levels = group_levels)) %>% dplyr::arrange(subtype, time, ci)
  risk <- tidyr::expand_grid(subtype = factor(group_levels, levels = group_levels), time = t_breaks) %>% dplyr::rowwise() %>% dplyr::mutate(n = sum(d$subtype == subtype & d$aki_day >= time), cum = sum(d$subtype == subtype & d$aki == 1 & d$aki_day <= time), N = sum(d$subtype == subtype)) %>% dplyr::ungroup()
  lr <- survival::survdiff(survival::Surv(aki_day, aki) ~ subtype, data = d)
  list(curve = curve, risk = risk, p = stats::pchisq(lr$chisq, length(lr$n) - 1, lower.tail = FALSE))
}
ci <- stats::setNames(lapply(cohort_levels, calc_ci), cohort_levels)
y_max <- ceiling(max(sapply(ci, function(x) max(x$curve$ci))) * 1.35 / 10) * 10
plot_ci <- function(cn, tag) ggplot(ci[[cn]]$curve, aes(x = time, y = ci, colour = subtype)) + geom_step(linewidth = 0.5) + annotate("text", x = 7, y = y_max * 0.04, label = fmt_p(ci[[cn]]$p), parse = TRUE, hjust = 1, vjust = 0, size = sz6, family = "Arial") + scale_colour_manual(values = subtype_cols, name = NULL) + scale_x_continuous(breaks = t_breaks) + scale_y_continuous(breaks = seq(0, y_max, 10)) + coord_cartesian(xlim = c(1, 7), ylim = c(0, y_max), expand = FALSE, clip = "off") + labs(x = "Days since ICU admission", y = "Cumulative incidence of AKI (%)", title = cohort_title[[cn]], tag = tag) + theme_pub + theme(legend.position = "inside", legend.position.inside = c(0.02, 1), legend.justification = c(0, 1))
plot_risk <- function(cn) ggplot(ci[[cn]]$risk, aes(x = time, y = subtype, label = n, colour = subtype)) + geom_text(size = sz6, family = "Arial") + scale_colour_manual(values = subtype_cols, guide = "none") + scale_y_discrete(limits = rev(group_levels), labels = rep("—", length(group_levels))) + scale_x_continuous(breaks = t_breaks) + coord_cartesian(xlim = c(1, 7), clip = "off", expand = FALSE, ylim = c(0.4, 4.6)) + labs(x = NULL, y = NULL, title = "Number at risk") + theme_pub + theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_blank(), axis.text.y = suppressWarnings(element_text(size = 8, face = "bold", colour = rev(unname(subtype_cols)), margin = margin(r = 2.5, unit = "mm"))), plot.title = element_text(size = 6, hjust = 0), plot.margin = margin(0, 2, 2, 2, "mm"))
timing_levels <- c("Before", "Same day", "After")
timing_cols <- stats::setNames(c("#4F7CAC", "#CFC6B4", "#C08A3E"), timing_levels)
nadir <- plt_day %>% dplyr::filter(day %in% plt_days) %>% dplyr::group_by(cohort, stay_id) %>% dplyr::summarise(nadir_day = min(day[platelet_daily == min(platelet_daily)]), .groups = "drop")
aki_d <- ana %>% dplyr::filter(aki == 1) %>% dplyr::inner_join(nadir, by = c("cohort", "stay_id")) %>% dplyr::mutate(onset_day = floor(aki_onset_hour / 24), timing = factor(timing_levels[2 + sign(nadir_day - onset_day)], levels = timing_levels))
tim <- dplyr::bind_rows(aki_d %>% dplyr::mutate(group = "All"), aki_d %>% dplyr::mutate(group = as.character(subtype))) %>% dplyr::mutate(group = factor(group, levels = c("All", group_levels))) %>% dplyr::count(cohort, group, timing, .drop = FALSE) %>% dplyr::group_by(cohort, group) %>% dplyr::mutate(N = sum(n), pct = ifelse(N > 0, 100 * n / N, 0)) %>% dplyr::ungroup()
tim_p <- sapply(cohort_levels, function(cn) {
  tb <- table(droplevels(aki_d$subtype[aki_d$cohort == cn]), aki_d$timing[aki_d$cohort == cn])
  ct <- suppressWarnings(stats::chisq.test(tb))
  if (any(ct$expected < 5)) {set.seed(2026); stats::fisher.test(tb, simulate.p.value = TRUE, B = 10000)$p.value} else ct$p.value
})
plot_tim <- function(cn, tag) {
  d <- tim %>% dplyr::filter(cohort == cn) %>% dplyr::mutate(timing = factor(timing, levels = rev(timing_levels)), lab = ifelse(pct >= 7, sprintf("%.0f%%", pct), ""))
  x_lab <- d %>% dplyr::distinct(group, N) %>% dplyr::mutate(l = paste0(sub("High-normal", "High-\nnormal", group), "\n(", fmt_n(N), ")")) %>% dplyr::select(group, l) %>% tibble::deframe()
  ggplot(d, aes(x = group, y = pct, fill = timing)) + geom_col(width = 0.65, colour = "white", linewidth = 0.2) + geom_text(aes(label = lab), position = position_stack(vjust = 0.5), size = sz6, family = "Arial") + scale_x_discrete(labels = x_lab) + scale_fill_manual(values = timing_cols, breaks = timing_levels, name = "Platelet nadir relative to AKI onset") + scale_y_continuous(limits = c(0, 101), breaks = seq(0, 100, 25), expand = c(0, 0)) + guides(fill = guide_legend(title.position = "top", title.hjust = 0.5)) + labs(x = NULL, y = "Patients with AKI (%)", title = cohort_title[[cn]], tag = tag) + theme_pub + theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = grid::unit(1, "mm"))
}
save_pdf(plot_ci("MIMIC-IV", NULL) / plot_risk("MIMIC-IV") + plot_layout(heights = c(3.4, 1.1)), "Figure 4A", width = 60, height = 79)
save_pdf(plot_ci("MIMIC-III", NULL) / plot_risk("MIMIC-III") + plot_layout(heights = c(3.4, 1.1)), "Figure 4B", width = 60, height = 79)
save_pdf(plot_tim("MIMIC-IV", NULL), "Figure 4C", width = 60, height = 56)
save_pdf(plot_tim("MIMIC-III", NULL), "Figure 4D", width = 60, height = 56)

# Supplementary Table 5: incremental value over the day-0 platelet count ----
d0 <- plt_day %>% dplyr::filter(day == 0) %>% dplyr::select(cohort, stay_id, plt_d0 = platelet_daily)
imp_d0 <- stats::setNames(lapply(cohort_levels, function(cn) lapply(imp_use[[cn]], function(z) dplyr::inner_join(z, d0 %>% dplyr::filter(cohort == cn) %>% dplyr::select(stay_id, plt_d0), by = "stay_id"))), cohort_levels)
cov_str <- paste(adjust_vars, collapse = " + ")
forms <- c(M1 = cov_str, M2 = paste(cov_str, "+ splines::ns(plt_d0, df = 3)"), M3 = paste(cov_str, "+ subtype"), M4 = paste(cov_str, "+ splines::ns(plt_d0, df = 3) + subtype"))
comps <- list(c("M1", "M2", "Model 2 vs Model 1"), c("M1", "M3", "Model 3 vs Model 1"), c("M2", "M4", "Model 4 vs Model 2"), c("M3", "M4", "Model 4 vs Model 3"))
d2_pool <- function(chi, k) {
  m <- length(chi)
  r <- (1 + 1 / m) * stats::var(sqrt(chi))
  if (r < 1e-8) return(c(mean(chi), stats::pchisq(mean(chi), k, lower.tail = FALSE)))
  d2 <- max((mean(chi) / k - (m + 1) / (m - 1) * r) / (1 + r), 0)
  c(d2 * k, stats::pf(d2, k, k^(-3 / m) * (m - 1) * (1 + 1 / r)^2, lower.tail = FALSE))
}
nri_idi <- function(p_old, p_new, y) {
  e <- y == 1
  dif <- p_new - p_old
  ue <- mean(dif[e] > 0); de <- mean(dif[e] < 0); un <- mean(dif[!e] > 0); dn <- mean(dif[!e] < 0)
  c(nri = (ue - de) + (dn - un), nri_v = (ue + de - (ue - de)^2) / sum(e) + (un + dn - (dn - un)^2) / sum(!e), idi = mean(dif[e]) - mean(dif[!e]), idi_v = stats::var(dif[e]) / sum(e) + stats::var(dif[!e]) / sum(!e))
}
incr <- function(cn) {
  per <- lapply(imp_d0[[cn]], function(z) {
    fit <- lapply(forms, function(f) stats::glm(stats::as.formula(paste("aki ~", f)), data = z, family = stats::binomial()))
    pr <- lapply(fit, stats::fitted)
    roc <- lapply(pr, function(p) pROC::roc(z$aki, p, levels = c(0, 1), direction = "<", quiet = TRUE))
    list(fit = fit, pr = pr, roc = roc, y = z$aki)
  })
  auc_mean <- sapply(names(forms), function(m) mean(sapply(per, function(q) as.numeric(q$roc[[m]]$auc))))
  dplyr::bind_rows(lapply(comps, function(cm) {
    o <- cm[1]; w <- cm[2]
    da <- rubin_pool(sapply(per, function(q) as.numeric(q$roc[[w]]$auc) - as.numeric(q$roc[[o]]$auc)), sapply(per, function(q) max(pROC::var(q$roc[[o]]) + pROC::var(q$roc[[w]]) - 2 * pROC::cov(q$roc[[o]], q$roc[[w]]), 1e-12)))
    k <- per[[1]]$fit[[o]]$df.residual - per[[1]]$fit[[w]]$df.residual
    lr <- d2_pool(sapply(per, function(q) q$fit[[o]]$deviance - q$fit[[w]]$deviance), k)
    ni <- sapply(per, function(q) nri_idi(q$pr[[o]], q$pr[[w]], q$y))
    nr <- rubin_pool(ni["nri", ], ni["nri_v", ])
    id <- rubin_pool(ni["idi", ], ni["idi_v", ])
    data.frame(Comparison = cm[3], AUC_old = auc_mean[[o]], AUC_new = auc_mean[[w]], dAUC = da$est, dAUC_lo = da$lo, dAUC_hi = da$hi, dAUC_P = da$p, LR = lr[1], df = k, LR_P = lr[2], NRI = nr$est, NRI_lo = nr$lo, NRI_hi = nr$hi, NRI_P = nr$p, IDI = id$est, IDI_lo = id$lo, IDI_hi = id$hi, IDI_P = id$p, N = length(per[[1]]$y), Events = sum(per[[1]]$y))
  }))
}
inc_res <- stats::setNames(lapply(cohort_levels, incr), cohort_levels)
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
s5 <- dplyr::bind_rows(lapply(cohort_levels, function(cn) {
  r <- inc_res[[cn]]
  dplyr::bind_rows(data.frame(a = sprintf("%s (%s/%s)", cohort_title[[cn]], fmt_n(r$Events[1]), fmt_n(r$N[1]))), data.frame(a = r$Comparison, b = sprintf("%.3f", r$AUC_old), c = sprintf("%.3f", r$AUC_new), d = fmt_ci(r$dAUC, r$dAUC_lo, r$dAUC_hi, 3, " to "), e = fmt_p_txt(r$dAUC_P), f = sprintf("%.2f (%d)", r$LR, as.integer(r$df)), g = fmt_p_txt(r$LR_P), h = fmt_ci(r$NRI, r$NRI_lo, r$NRI_hi, 3, " to "), i = fmt_p_txt(r$NRI_P), j = fmt_ci(r$IDI, r$IDI_lo, r$IDI_hi, 4, " to "), k = fmt_p_txt(r$IDI_P)))
}))
s5[is.na(s5)] <- ""
save_docx(s5, "Supplementary Table 5.docx", "Supplementary Table 5. Incremental value of platelet trajectory subtype over the day-0 platelet count for AKI.", "Model 1 included the covariates; Model 2 added the day-0 platelet count (natural spline, 3 df), Model 3 added trajectory subtype, and Model 4 added both. Values in parentheses after the cohort name are AKI events/patients. Estimates were pooled across five imputed datasets. ΔAUC, change in area under the curve; LR, likelihood ratio; NRI, continuous net reclassification improvement; IDI, integrated discrimination improvement.", c("Comparison", "AUC,\nreference model", "AUC,\nnew model", "ΔAUC (95% CI)", "P", "LR χ² (df)", "P", "NRI (95% CI)", "P", "IDI (95% CI)", "P"), head_rows = which(s5$b == ""), widths = c(4.4, 1.9, 1.6, 3.4, 1.3, 2, 1.3, 3.6, 1.3, 4.2, 1.3))
print(s5, row.names = FALSE)
cat("AKI analyses completed\n")
