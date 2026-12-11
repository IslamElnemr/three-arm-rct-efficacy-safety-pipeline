# ==============================================================================
# 03_generate_figures.R
# 300-dpi figures: Kaplan-Meier cumulative weaning, estimated marginal mean
# trajectories, and a forest plot of risk ratios versus control.
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(survival)
})
dir.create(file.path("output", "figures"), recursive = TRUE, showWarnings = FALSE)
theme_set(theme_classic(base_size = 12))
arm_cols <- c(Control = "#999999", `Low dose` = "#56B4E9", `High dose` = "#0072B2")

dat <- read.csv(file.path("data", "synthetic_three_arm_rct_n150.csv"))
dat$Group <- factor(dat$Group, levels = names(arm_cols))

# Figure 1: cumulative probability of weaning (1 - KM)
km <- survfit(Surv(Weaning_time_h, Weaning_event) ~ Group, data = dat)
km_df <- data.frame(time = km$time, surv = km$surv, strata = rep(names(km$strata), km$strata))
km_df$Group <- factor(sub("Group=", "", km_df$strata), levels = names(arm_cols))
start <- data.frame(time = 0, surv = 1, strata = NA, Group = factor(names(arm_cols), levels = names(arm_cols)))
km_df <- rbind(start, km_df)
f1 <- ggplot(km_df %>% filter(time <= 72), aes(time, 1 - surv, colour = Group)) +
  geom_step(linewidth = 0.9) +
  scale_colour_manual(values = arm_cols) +
  scale_x_continuous(breaks = seq(0, 72, 12)) +
  labs(x = "Hours from randomisation", y = "Cumulative probability of weaning", colour = NULL) +
  theme(legend.position = c(0.8, 0.25))
ggsave(file.path("output", "figures", "Figure1_cumulative_weaning_KM.png"), f1, width = 7, height = 5, dpi = 300)

# Figure 2: model-based trajectories
emm <- read.csv(file.path("output", "tables", "Table7B_LMM_estimated_marginal_means.csv"))
traj <- function(nm, ylab) {
  d <- emm %>% filter(Outcome == nm) %>%
    mutate(Group = factor(Group, levels = names(arm_cols)), Time = factor(Time, levels = unique(Time)))
  ggplot(d, aes(Time, emmean, colour = Group, group = Group)) +
    geom_line(position = position_dodge(0.25)) +
    geom_pointrange(aes(ymin = lower.CL, ymax = upper.CL), position = position_dodge(0.25), size = 0.3) +
    scale_colour_manual(values = arm_cols) +
    labs(x = NULL, y = ylab, colour = NULL)
}
f2 <- (traj("MAP", "MAP (mmHg)") | traj("Norepinephrine", "Norepinephrine (mcg/kg/min)") |
         traj("Lactate", "Lactate (mmol/L)")) + plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A") & theme(legend.position = "bottom")
ggsave(file.path("output", "figures", "Figure2_LMM_trajectories.png"), f2, width = 13, height = 4.8, dpi = 300)

# Figure 3: forest plot of risk ratios versus control
parse_rr <- function(file) {
  t <- read.csv(file.path("output", "tables", file))
  m <- regmatches(t$RR_95CI, regexec("([0-9.]+) \\(([0-9.]+)\u2013([0-9.]+)\\)", t$RR_95CI))
  t$RR <- as.numeric(sapply(m, `[`, 2)); t$L <- as.numeric(sapply(m, `[`, 3)); t$U <- as.numeric(sapply(m, `[`, 4))
  t
}
fp <- rbind(parse_rr("Table2_primary_endpoint.csv")[, c("Outcome", "Comparison", "RR", "L", "U")],
            parse_rr("Table4B_secondary_binary.csv")[, c("Outcome", "Comparison", "RR", "L", "U")],
            parse_rr("Table5_safety.csv")[, c("Outcome", "Comparison", "RR", "L", "U")])
fp$Outcome <- factor(fp$Outcome, levels = rev(unique(fp$Outcome)))
f3 <- ggplot(fp, aes(RR, Outcome, colour = Comparison)) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  geom_pointrange(aes(xmin = L, xmax = U), position = position_dodge(0.5)) +
  scale_x_log10() +
  scale_colour_manual(values = c("Low dose vs Control" = "#56B4E9", "High dose vs Control" = "#0072B2")) +
  labs(x = "Risk ratio versus control (log scale, 95% CI)", y = NULL, colour = NULL) +
  theme(legend.position = "bottom")
ggsave(file.path("output", "figures", "Figure3_risk_ratio_forest.png"), f3, width = 8, height = 5.5, dpi = 300)

message("Figures written to output/figures")
