# ==============================================================================
# 02_repeated_measures_lmm.R
# Linear mixed-effects models for repeated haemodynamic and laboratory
# measurements: arm x time fixed effects, random patient intercept, REML with
# Satterthwaite df, and Holm-adjusted arm-versus-control contrasts at each time.
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(lme4)
  library(lmerTest)
  library(emmeans)
})
source(file.path("R", "utils_stats.R"))

dat <- read.csv(file.path("data", "synthetic_three_arm_rct_n150.csv"))
dat$Group <- factor(dat$Group, levels = c("Control", "Low dose", "High dose"))

to_long <- function(prefix, times) {
  dat %>%
    select(Patient_ID, Group, all_of(paste0(prefix, "_", times))) %>%
    pivot_longer(-c(Patient_ID, Group), names_to = "Time", values_to = "Value") %>%
    mutate(Time = factor(sub(paste0(prefix, "_"), "", Time), levels = times)) %>%
    filter(!is.na(Value))
}

outcomes <- list(
  MAP = list(prefix = "MAP_mmHg", times = c("0h", "1st", "6h", "12h", "24h")),
  Norepinephrine = list(prefix = "Norepinephrine_mcg_kg_min", times = c("0h", "6h", "12h", "24h")),
  Lactate = list(prefix = "Lactate_mmol_L", times = c("D1", "D2", "D3", "D7"))
)

anova_rows <- list(); contrast_rows <- list(); emm_rows <- list()
for (nm in names(outcomes)) {
  long <- to_long(outcomes[[nm]]$prefix, outcomes[[nm]]$times)
  fit <- lmer(Value ~ Group * Time + (1 | Patient_ID), data = long, REML = TRUE)
  a <- anova(fit, type = 3, ddf = "Satterthwaite")
  anova_rows[[nm]] <- data.frame(Outcome = nm, Term = rownames(a), F = round(a$`F value`, 2),
                                 NumDF = a$NumDF, DenDF = round(a$DenDF, 1), P_value = fmt_p(a$`Pr(>F)`))
  emm <- emmeans(fit, ~ Group | Time)
  emm_rows[[nm]] <- data.frame(Outcome = nm, as.data.frame(emm))
  ct <- as.data.frame(summary(contrast(emm, method = "trt.vs.ctrl", ref = 1, adjust = "none"), infer = TRUE))
  ct$P_Holm <- p.adjust(ct$p.value, "holm")
  contrast_rows[[nm]] <- data.frame(Outcome = nm, Time = ct$Time, Contrast = ct$contrast,
                                    Estimate = round(ct$estimate, 3), Lower_95CI = round(ct$lower.CL, 3),
                                    Upper_95CI = round(ct$upper.CL, 3), P_Holm = fmt_p(ct$P_Holm))
}
save_table(do.call(rbind, anova_rows), "Table6_LMM_typeIII_anova")
save_table(do.call(rbind, contrast_rows), "Table7_LMM_arm_vs_control_Holm")
emm_all <- do.call(rbind, emm_rows)
write.csv(emm_all, file.path("output", "tables", "Table7B_LMM_estimated_marginal_means.csv"), row.names = FALSE)
message("Mixed-model tables written to output/tables")
