# Adjuvant chemotherapy and survival in stage III colon cancer

A reproducible survival analysis in R, using data from a landmark randomised trial of chemotherapy after colon cancer surgery (Moertel et al., 1990, *New England Journal of Medicine*). The data ship with R's `survival` package.

## Question
Does adjuvant levamisole + 5-fluorouracil (5-FU) reduce the risk of death compared with observation alone, after accounting for tumour characteristics?

## Data
929 patients with resected stage III colon cancer, randomised to:
- **Obs**: observation only (no chemotherapy)
- **Lev**: levamisole alone
- **Lev+5FU**: levamisole + 5-FU

Outcome: overall survival (time to death from any cause).

## Methods
- **Data cleaning:** kept one record per patient (death outcome), recoded numeric codes into labelled factors, checked duplicates and missing values (`tidyverse`)
- **Kaplan–Meier estimation:** survival curves and 5-year survival by treatment arm (`survival`, `ggplot2`)
- **Log-rank test:** unadjusted comparison of survival between arms
- **Cox proportional hazards regression:** hazard ratios adjusted for age, sex, number of positive lymph nodes, tumour extent and bowel obstruction (`survival`, `broom`)
- **Assumption checks:** Schoenfeld residual tests for proportional hazards (`cox.zph`)
- **Sensitivity analysis:** stratified Cox model for covariates that violated the proportional hazards assumption

## Key results
- **5-year overall survival:** 63% with levamisole + 5-FU vs 53% with observation and 54% with levamisole alone.
- Survival differed between arms (log-rank χ² = 11.7, df = 2, p = 0.003).
- **Levamisole + 5-FU reduced the risk of death by about 31%** compared with observation (adjusted HR 0.69, 95% CI 0.55–0.87, p = 0.002).
- **Levamisole alone had no clear benefit** (HR 0.97, 95% CI 0.78–1.20, p = 0.76).
- More than 4 positive lymph nodes was the strongest predictor of death (HR 2.59, 95% CI 2.14–3.14).
- Lymph node status and bowel obstruction violated the proportional hazards assumption. A model stratified by these variables gave almost the same treatment effect (HR 0.70, 95% CI 0.55–0.88), so the conclusion is robust.

![Kaplan-Meier survival curves](figures/km_survival_curves.png)

![Forest plot of hazard ratios](figures/forest_plot_hazard_ratios.png)

## Interpretation
Adding 5-FU to levamisole after surgery improved survival in stage III colon cancer, while levamisole alone did not. The benefit came from the 5-FU, which is consistent with the original trial and with 5-FU-based regimens becoming standard adjuvant care.

**Limitations:** this is a trial from the late 1980s, before modern regimens such as FOLFOX; follow-up is limited to around 9 years; and the analysis uses overall survival only, not recurrence.

## How to run
1. Clone this repository and open the `.Rproj` file in RStudio.
2. Install packages (the `survival` package comes with R):
   ```r
   install.packages(c("tidyverse", "here", "broom"))
   ```
3. Run `colon_survival_analysis.R`. Outputs are saved to `data/processed/` and `figures/`.

## Reference
Moertel CG, et al. (1990). Levamisole and fluorouracil for adjuvant therapy of resected colon carcinoma. *New England Journal of Medicine*, 322(6), 352–358.

## Author
Aliyah Archer, BSc Biochemistry, University of East Anglia
