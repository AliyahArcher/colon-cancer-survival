# =============================================================================
# Does adjuvant chemotherapy improve survival in stage III colon cancer?
# Author: Aliyah Archer
# Data: survival::colon (Moertel et al., 1990 & 1995; N Engl J Med / Ann Intern Med)
#       Randomised trial of adjuvant chemotherapy after surgery:
#         Obs     = observation only (no chemotherapy)
#         Lev     = levamisole alone
#         Lev+5FU = levamisole + 5-fluorouracil
#
# Question: Does levamisole + 5-FU reduce the risk of death compared with
#           observation, after adjusting for tumour characteristics?
#
# Workflow: clean -> describe -> Kaplan-Meier curves -> log-rank test ->
#           Cox proportional hazards model -> check assumptions -> figures
# =============================================================================

# 1. Setup --------------------------------------------------------------------

library(tidyverse)   # data handling (dplyr) and plotting (ggplot2)
library(here)        # project-relative file paths
library(survival)    # survival analysis + the colon dataset (comes with R)
library(broom)       # tidy model outputs (hazard ratios)

dir.create(here("data", "processed"), recursive = TRUE, showWarnings = FALSE)
dir.create(here("figures"), showWarnings = FALSE)

# 2. Load and inspect raw data ------------------------------------------------

colon_raw <- survival::colon
glimpse(colon_raw)

# Each patient appears TWICE: etype = 1 (recurrence) and etype = 2 (death)
colon_raw |> count(etype)

# 3. Clean data ---------------------------------------------------------------

# DECISION 1: keep only the death records (etype == 2)
# WHY: overall survival is the main outcome; keeping both rows would count
#      each patient twice.
# ALTERNATIVE: analyse recurrence (etype == 1) instead, or both together
#              in a competing-risks framework.
colon_clean <- colon_raw |>
  filter(etype == 2)

# DECISION 2: recode numeric codes into labelled factors
# WHY: codes like extent = 3 are meaningless in tables and plots.
colon_clean <- colon_clean |>
  mutate(
    rx      = factor(rx, levels = c("Obs", "Lev", "Lev+5FU")),  # Obs = reference
    sex     = factor(sex, levels = c(0, 1), labels = c("Female", "Male")),
    node4   = factor(node4, levels = c(0, 1),
                     labels = c("0-4 nodes", "More than 4 nodes")),
    extent  = factor(extent, levels = 1:4,
                     labels = c("Submucosa", "Muscle", "Serosa", "Contiguous")),
    obstruct = factor(obstruct, levels = c(0, 1), labels = c("No", "Yes")),
    time_years = time / 365.25            # follow-up time in years
  ) |>
  select(id, rx, sex, age, node4, extent, obstruct, time, time_years, status)

# DECISION 3: check for duplicates and missing values
sum(duplicated(colon_clean$id))           # should be 0 after filtering
colon_clean |> summarise(across(everything(), ~ sum(is.na(.x))))

# No missing values in the variables used, so no rows are removed.

write_csv(colon_clean, here("data", "processed", "colon_clean.csv"))

# 4. Descriptive statistics ---------------------------------------------------

# Patients and deaths per treatment arm
colon_clean |>
  group_by(rx) |>
  summarise(
    n = n(),
    deaths = sum(status),
    percent_died = round(100 * deaths / n, 1),
    median_age = median(age),
    percent_over4_nodes = round(100 * mean(node4 == "More than 4 nodes"), 1),
    .groups = "drop"
  )

# Randomisation check: groups should look similar at baseline

# 5. Kaplan-Meier survival curves ---------------------------------------------

km_fit <- survfit(Surv(time_years, status) ~ rx, data = colon_clean)

# Estimated survival at 5 years in each arm
summary(km_fit, times = 5)

# Turn the fit into a data frame for ggplot (one row per time point per arm)
km_data <- tidy(km_fit) |>
  mutate(rx = str_remove(strata, "rx="),
         rx = factor(rx, levels = c("Obs", "Lev", "Lev+5FU")))

# Add a starting point at time 0 (100% survival) for each arm
km_data <- bind_rows(
  tibble(rx = factor(levels(km_data$rx), levels = levels(km_data$rx)),
         time = 0, estimate = 1, conf.low = 1, conf.high = 1),
  km_data
)

km_plot <- km_data |>
  ggplot(aes(x = time, y = estimate, colour = rx)) +
  geom_step(aes(y = conf.low), linetype = "dotted", alpha = 0.6) +
  geom_step(aes(y = conf.high), linetype = "dotted", alpha = 0.6) +
  geom_step(linewidth = 1) +
  scale_colour_manual(values = c("Obs" = "#999999", "Lev" = "#0072B2",
                                 "Lev+5FU" = "#D55E00"),
                      labels = c("Observation", "Levamisole",
                                 "Levamisole + 5-FU")) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(x = "Years since randomisation",
       y = "Overall survival",
       colour = "Treatment",
       title = "Overall survival by treatment arm",
       caption = "Kaplan-Meier estimates; dotted lines show 95% confidence intervals.") +
  theme_classic(base_size = 14) +
  theme(legend.position = "bottom")

km_plot

ggsave(here("figures", "km_survival_curves.png"),
       plot = km_plot, width = 180, height = 140, units = "mm", dpi = 300)

# 6. Log-rank test ------------------------------------------------------------

# Do the survival curves differ between the three arms? (unadjusted)
survdiff(Surv(time_years, status) ~ rx, data = colon_clean)

# 7. Cox proportional hazards model -------------------------------------------

# DECISION 4: adjust for known prognostic factors
# WHY: number of positive nodes, tumour extent and bowel obstruction strongly
#      predict survival; adjusting gives a more precise treatment effect.
# NOTE: in a randomised trial the unadjusted effect is also valid; we report
#       both to show the result is robust.

cox_unadj <- coxph(Surv(time_years, status) ~ rx, data = colon_clean)

cox_adj <- coxph(Surv(time_years, status) ~ rx + age + sex + node4 +
                   extent + obstruct,
                 data = colon_clean)

summary(cox_adj)

# Hazard ratios with 95% CIs (HR < 1 = lower risk of death)
hr_table <- tidy(cox_adj, exponentiate = TRUE, conf.int = TRUE) |>
  select(term, estimate, conf.low, conf.high, p.value) |>
  mutate(across(c(estimate, conf.low, conf.high), ~ round(.x, 2)),
         p.value = signif(p.value, 3))

hr_table

# Compare treatment HRs with and without adjustment
tidy(cox_unadj, exponentiate = TRUE, conf.int = TRUE)

# 8. Check the proportional hazards assumption --------------------------------

# Tests whether each hazard ratio is constant over time.
# p > 0.05 = no evidence the assumption is violated.
ph_check <- cox.zph(cox_adj)
ph_check

png(here("figures", "ph_assumption_checks.png"),
    width = 12, height = 9, units = "in", res = 300)
par(mfrow = c(2, 3))
plot(ph_check)
dev.off()

# DECISION 5: node4 and obstruct violate the assumption (p < 0.05), but the
# treatment variable (rx) does not. Stratifying by the violating variables
# lets each stratum have its own baseline hazard, so their HRs are no longer
# assumed constant. If the treatment HR barely changes, the conclusion is robust.
cox_strat <- coxph(Surv(time_years, status) ~ rx + age + sex + extent +
                     strata(node4) + strata(obstruct),
                   data = colon_clean)

cox.zph(cox_strat)

# Treatment HRs from the main vs stratified model
bind_rows(
  main       = tidy(cox_adj,   exponentiate = TRUE, conf.int = TRUE),
  stratified = tidy(cox_strat, exponentiate = TRUE, conf.int = TRUE),
  .id = "model"
) |>
  filter(str_starts(term, "rx")) |>
  select(model, term, estimate, conf.low, conf.high, p.value)

# 9. Forest plot of hazard ratios ---------------------------------------------

forest_data <- tidy(cox_adj, exponentiate = TRUE, conf.int = TRUE) |>
  mutate(term = term |>
           str_replace("rxLev\\+5FU", "Levamisole + 5-FU (vs Obs)") |>
           str_replace("rxLev", "Levamisole alone (vs Obs)") |>
           str_replace("^age$", "Age (per year)") |>
           str_replace("sexMale", "Male (vs Female)") |>
           str_replace("node4More than 4 nodes", "More than 4 positive nodes") |>
           str_replace("extentMuscle", "Extent: muscle (vs submucosa)") |>
           str_replace("extentSerosa", "Extent: serosa (vs submucosa)") |>
           str_replace("extentContiguous", "Extent: contiguous (vs submucosa)") |>
           str_replace("obstructYes", "Bowel obstruction"),
         term = fct_rev(fct_inorder(term)))

forest_plot <- forest_data |>
  ggplot(aes(x = estimate, y = term)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(xmin = conf.low, xmax = conf.high), width = 0.2, orientation = "y") +
  geom_point(size = 2.5, colour = "#D55E00") +
  scale_x_log10() +
  labs(x = "Hazard ratio (95% CI, log scale)", y = NULL,
       title = "Adjusted hazard ratios for death",
       caption = "HR < 1 = lower risk of death. Cox proportional hazards model.") +
  theme_classic(base_size = 13)

forest_plot

ggsave(here("figures", "forest_plot_hazard_ratios.png"),
       plot = forest_plot, width = 190, height = 120, units = "mm", dpi = 300)
