# Health care use and spending in US adults treated with levothyroxine (MEPS 2021–2023)

**Status: preliminary analysis.** Not peer reviewed. See *Limitations* before citing.

Author: Alae-Eddine Abbassi, clinical research associate and epidemiologist (DU Méthodes Statistiques en Santé, ISPED Bordeaux)

Analysis in **R** with the `survey` package (design-based inference).

![Ratio of means for health care use and spending, levothyroxine users vs untreated adults](figure_burden.png)

**Figure.** Ratio of mean annual health care use and spending, adults on levothyroxine (n = 4,360) vs adults on no thyroid hormone (n = 49,814), MEPS 2021–2023. Circles: adjusted for age, sex, race/ethnicity, poverty, insurance and year. Squares: additionally adjusted for seven reported chronic conditions and antidepressant use. Bars: 95 % confidence intervals from Taylor linearisation with MEPS strata and PSUs; log scale.

## Question

Levothyroxine is inexpensive: about US$100 per user per year in these data. Yet treated patients often report persistent symptoms. This analysis asks what levothyroxine users cost the US health system overall, in which types of care, and how much of the excess remains after accounting for their other chronic conditions.

## Key findings

1. **About 18.0 million US adults** bought levothyroxine in a given year (4,360 respondents). They spent on average **US$15,975** on health care per year, against US$7,671 for untreated adults.
2. **After adjustment for demographics**, spending was **37 % higher** (ratio 1.37, 95 % CI 1.26–1.50): **US$4,345 more per user per year** (3,014–5,677).
3. **After further adjustment** for seven chronic conditions and antidepressant use, an excess of **22 %** remained (1.22, 1.12–1.32): **US$2,840 per user per year** (1,568–4,112). Levothyroxine itself accounts for about US$100 of this.
4. **Where the excess lies:** office-based visits +12 % (1.07–1.18), hospital outpatient visits +32 % (1.19–1.48), prescription drugs +21 % (1.04–1.41), out-of-pocket spending +16 % (1.06–1.27), all after full adjustment. Emergency visits (0.99, 0.89–1.10), hospital stays (1.11, 0.98–1.25) and work days missed (1.12, 0.98–1.28) did not differ clearly.
5. **Nationally**, the fully adjusted excess corresponds to about **US$51 billion per year** (28–74). This is an association, not a cost caused by treatment (see *Limitations*).

**Interpretation.** Levothyroxine users are heavy users of routine, planned care (office and outpatient visits, other prescriptions) rather than of acute care. A substantial part of their excess spending is not explained by the major chronic conditions recorded in MEPS. This fits the picture of a population that keeps seeking care, consistent with persistent symptoms, though this design cannot show why.

## Data

Public-use MEPS Household Component files (AHRQ), Stata format, unzipped into `data/`:

| Year | Full-Year Consolidated | Prescribed Medicines |
|---|---|---|
| 2021 | HC-233 (`h233.dta`) | HC-229A (`h229a.dta`) |
| 2022 | HC-243 (`h243.dta`) | HC-239A (`h239a.dta`) |
| 2023 | HC-251 (`h251.dta`) | HC-248A (`h248a.dta`) |

Download page: https://meps.ahrq.gov/mepsweb/data_stats/download_data_files.jsp
URL pattern: `https://meps.ahrq.gov/data_files/pufs/<file>/<file>dta.zip`

## Methods

- **Sample (`results/flow.csv`).** 69,686 persons → adults (56,148) → positive person weight (54,466) → no liothyronine or desiccated thyroid (54,174), of whom **4,360 levothyroxine users**.
- **Exposure.** At least one levothyroxine purchase in the year (Prescribed Medicines file).
- **Outcomes.** Annual total, non-prescription, prescription and out-of-pocket expenditure; spending excluding levothyroxine's own cost; office-based, hospital outpatient and emergency visits; hospital discharges; work days missed due to illness or injury (employed adults).
- **Design.** `svydesign(ids = ~VARPSU, strata = ~year:VARSTR, weights = ~PERWT/3, nest = TRUE)`. The analytic population is a subset of the full design, so variance estimation uses every PSU.
- **Models.** `svyglm` with quasi-Poisson family (log link), the standard choice for skewed costs and counts including zeros. Ratio of means = exp(coefficient). Adjusted excess per user = average treatment effect on the treated, from recycled predictions (each user predicted with and without levothyroxine), with delta-method confidence intervals. National excess = per-user excess × weighted number of users.
- **Covariates.** Model 1: age, age², sex, race/ethnicity, poverty category, insurance, year. Model 2: + hypertension, coronary heart disease, stroke, cancer, diabetes, arthritis, asthma, antidepressant use.

## Outputs

| File | Content |
|---|---|
| `results/flow.csv` | Participant flow |
| `results/table1_characteristics.csv` | Characteristics by group |
| `results/table2_use_expenditure.csv` | Weighted means, ratio of means, excess per user, both models, all outcomes |
| `results/table3_excess_spending.csv` | Excess spending per user and nationally |
| `figure_burden.png` | Ratio of means, both models |

## Limitations

- **Association, not cost of treatment.** Residual confounding is likely: MEPS does not record thyroid cancer history separately, obesity, or many other conditions linked to both hypothyroidism and health care use. Model 2 should not be read as the cost caused by hypothyroidism.
- **Adjusting for antidepressants** may remove part of a true effect if they are prescribed for symptoms of inadequately treated hypothyroidism.
- **No TSH** in MEPS: users are not split by biochemical control.
- **Nominal dollars** pooled over 2021–2023 with year adjustment; not inflated to a single year.
- **Pooled years:** some respondents appear in two consecutive years. Strata are kept distinct by year rather than with AHRQ's pooled variance linkage file, a common approximation.
- **Self-reported** use and work absence; expenditures are partly verified with providers in MEPS but remain subject to recall error.

## Related repositories

- `meps-levothyroxine-qol`: quality of life in levothyroxine users, MEPS 2021–2023.
- `nhanes-levothyroxine-phq9`, `nhanes-ft3ft4-symptoms`, `nhanes-levothyroxine-diet`: NHANES 2007–2012 analyses.

## Reproduce

```r
install.packages(c("survey", "haven", "dplyr", "ggplot2"))
```

```bash
Rscript analysis.R
```

## Licence

Code: MIT. MEPS public-use files are distributed by AHRQ, which asks users to cite MEPS as the data source.
