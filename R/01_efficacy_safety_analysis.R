# ==============================================================================
# 01_efficacy_safety_analysis.R
# Tables 1-5: baseline balance, primary binary endpoint with risk ratios and
# risk differences versus control plus a dose-response trend test,
# time-to-event analysis, secondary endpoints and safety.
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(survival)
})
source(file.path("R", "utils_stats.R"))
dir.create(file.path("output", "tables"), recursive = TRUE, showWarnings = FALSE)

dat <- read.csv(file.path("data", "synthetic_three_arm_rct_n150.csv"))
arms <- c("Control", "Low dose", "High dose")
dat$Group <- factor(dat$Group, levels = arms)

# ---- Effect measures versus control ------------------------------------------
# Risk ratio with Katz log interval (0.5 added to all cells when a cell is zero)
risk_ratio <- function(x1, n1, x0, n0) {
  if (any(c(x1, x0, n1 - x1, n0 - x0) == 0)) { x1 <- x1 + .5; x0 <- x0 + .5; n1 <- n1 + 1; n0 <- n0 + 1 }
  rr <- (x1 / n1) / (x0 / n0)
  se <- sqrt(1 / x1 - 1 / n1 + 1 / x0 - 1 / n0)
  c(rr, exp(log(rr) + c(-1, 1) * 1.96 * se))
}
# Risk difference with Newcombe hybrid score (method 10) interval
wilson <- function(x, n, z = 1.96) {
  p <- x / n; den <- 1 + z^2 / n
  centre <- (p + z^2 / (2 * n)) / den
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / den
  c(centre - half, centre + half)
}
risk_diff <- function(x1, n1, x0, n0) {
  p1 <- x1 / n1; p0 <- x0 / n0; w1 <- wilson(x1, n1); w0 <- wilson(x0, n0)
  d <- p1 - p0
  c(d, d - sqrt((p1 - w1[1])^2 + (w0[2] - p0)^2), d + sqrt((w1[2] - p1)^2 + (p0 - w0[1])^2))
}
binary_vs_control <- function(var, label = var) {
  x <- tapply(dat[[var]], dat$Group, sum); n <- tapply(dat[[var]], dat$Group, length)
  yy <- factor(dat[[var]], levels = c(0, 1))
  fisher_p <- function(tab) if (all(dim(tab) >= 2) && all(colSums(tab) > 0)) fisher.test(tab)$p.value else 1
  overall_p <- fisher_p(table(dat$Group, yy))
  do.call(rbind, lapply(arms[-1], function(a) {
    rr <- risk_ratio(x[a], n[a], x["Control"], n["Control"])
    rd <- risk_diff(x[a], n[a], x["Control"], n["Control"])
    data.frame(Outcome = label, Comparison = paste(a, "vs Control"),
               Arm = sprintf("%d/%d (%.1f%%)", x[a], n[a], 100 * x[a] / n[a]),
               Control = sprintf("%d/%d (%.1f%%)", x["Control"], n["Control"], 100 * x["Control"] / n["Control"]),
               RR_95CI = sprintf("%.2f (%.2f–%.2f)", rr[1], rr[2], rr[3]),
               RD_pp_95CI = sprintf("%.1f (%.1f to %.1f)", 100 * rd[1], 100 * rd[2], 100 * rd[3]),
               P_Fisher_pairwise = fmt_p(fisher_p(table(droplevels(dat$Group[dat$Group %in% c(a, "Control")]),
                                                   yy[dat$Group %in% c(a, "Control")]))),
               P_overall = fmt_p(overall_p))
  }))
}

# ---- Table 1: baseline characteristics by arm --------------------------------
cont <- c("Age_years", "BMI_kg_m2", "SOFA_baseline", "APACHE_II_baseline", "Urine_output_D1_mL_kg_h",
          "MAP_mmHg_0h", "Heart_rate_bpm_0h", "Norepinephrine_mcg_kg_min_0h", "Lactate_mmol_L_D1", "Creatinine_mg_dL_D1")
t1 <- do.call(rbind, lapply(cont, function(v) {
  nrm <- all(tapply(dat[[v]], dat$Group, function(x) shapiro.test(x)$p.value) >= 0.05)
  s <- tapply(dat[[v]], dat$Group, function(x) if (nrm) mean_sd(x, 2) else median_iqr(x, 2))
  p <- if (nrm) summary(aov(dat[[v]] ~ dat$Group))[[1]][1, "Pr(>F)"] else kruskal.test(dat[[v]] ~ dat$Group)$p.value
  data.frame(Variable = v, t(s), Test = ifelse(nrm, "ANOVA", "Kruskal-Wallis"), P_value = fmt_p(p), check.names = FALSE)
}))
bin <- c("Sex", "DM", "HTN", "Renal", "COPD", "Cardiac", "Hepatic", "Primary_infection")
t1b <- do.call(rbind, lapply(bin, function(v) {
  tab <- table(dat[[v]], dat$Group)
  rows <- t(apply(tab, 1, function(r) sprintf("%d (%.0f%%)", r, 100 * r / colSums(tab))))
  colnames(rows) <- arms
  data.frame(Variable = paste0(v, ": ", rownames(tab)), rows,
             Test = c("Fisher", rep("", nrow(tab) - 1)),
             P_value = c(fmt_p(fisher.test(tab, simulate.p.value = nrow(tab) > 2, B = 20000)$p.value), rep("", nrow(tab) - 1)),
             check.names = FALSE)
}))
save_table(rbind(t1, t1b), "Table1_baseline_by_arm")

# ---- Table 2: primary endpoint ------------------------------------------------
t2 <- binary_vs_control("Successful_weaning_24h", "Successful vasopressor weaning")
trend <- prop.trend.test(tapply(dat$Successful_weaning_24h, dat$Group, sum), table(dat$Group))
t2$P_trend_Cochran_Armitage <- c(fmt_p(trend$p.value), "")
save_table(t2, "Table2_primary_endpoint")

# ---- Table 3: time to weaning (censored at 168 h) -----------------------------
km <- survfit(Surv(Weaning_time_h, Weaning_event) ~ Group, data = dat)
lr <- survdiff(Surv(Weaning_time_h, Weaning_event) ~ Group, data = dat)
cox <- coxph(Surv(Weaning_time_h, Weaning_event) ~ Group + SOFA_baseline, data = dat)
zph <- cox.zph(cox)
km_tab <- summary(km)$table
t3 <- data.frame(Arm = arms, Events = km_tab[, "events"],
                 Median_h_95CI = sprintf("%.1f (%.1f–%.1f)", km_tab[, "median"], km_tab[, "0.95LCL"], km_tab[, "0.95UCL"]))
hr <- summary(cox)$conf.int
t3$Adjusted_HR_95CI <- c("Reference", sprintf("%.2f (%.2f–%.2f)", hr[1:2, 1], hr[1:2, 3], hr[1:2, 4]))
t3$Cox_P <- c("", fmt_p(summary(cox)$coefficients[1:2, 5]))
t3$Logrank_P <- c(fmt_p(1 - pchisq(lr$chisq, length(lr$n) - 1)), "", "")
save_table(t3, "Table3_time_to_weaning_KM_Cox")
save_table(data.frame(Term = rownames(zph$table), round(zph$table, 3)), "Table3B_Schoenfeld_PH_test")

# ---- Table 4: secondary endpoints ---------------------------------------------
sec_cont <- c("Vasopressor_free_days", "Central_line_days", "ICU_LOS_days")
t4a <- do.call(rbind, lapply(sec_cont, function(v) {
  pw <- sapply(arms[-1], function(a) {
    s <- dat$Group %in% c(a, "Control")
    suppressWarnings(wilcox.test(dat[[v]][s] ~ droplevels(dat$Group[s]), exact = FALSE)$p.value)
  })
  data.frame(Outcome = v, t(tapply(dat[[v]], dat$Group, median_iqr, d = 1)),
             P_overall_KW = fmt_p(kruskal.test(dat[[v]] ~ dat$Group)$p.value),
             P_low_vs_control_Holm = fmt_p(p.adjust(pw, "holm")[1]),
             P_high_vs_control_Holm = fmt_p(p.adjust(pw, "holm")[2]), check.names = FALSE)
}))
save_table(t4a, "Table4_secondary_continuous")
save_table(rbind(binary_vs_control("Vasopressor_reinitiation", "Vasopressor re-initiation"),
                 binary_vs_control("ICU_mortality_28d", "28-day ICU mortality")),
           "Table4B_secondary_binary")

# ---- Table 5: safety ------------------------------------------------------------
ae <- c(Any_study_drug_related_AE = "Any drug-related adverse event", Bradycardia_lt40 = "Bradycardia (<40 bpm)",
        Hypertension_SBP_gt180 = "Hypertension (SBP >180 mmHg)", Ischemia = "Ischaemic event",
        Study_drug_held_or_stopped = "Study drug held or stopped")
save_table(do.call(rbind, lapply(names(ae), function(v) binary_vs_control(v, ae[[v]]))), "Table5_safety")

message("Tables written to output/tables")
