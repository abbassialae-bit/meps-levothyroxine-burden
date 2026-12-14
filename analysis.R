# Health care use, expenditures and lost work days in US adults treated with levothyroxine
# Medical Expenditure Panel Survey (MEPS) 2021-2023 - preliminary analysis
#
# Author: Alae-Eddine Abbassi
#
# Usage:
#   1. Put the MEPS Stata files listed in README.md (unzipped .dta) in data/
#   2. install.packages(c("survey", "haven", "dplyr", "ggplot2"))
#   3. Rscript analysis.R        (tables in results/, figure_burden.png)
#
# Design-based inference with the survey package: Taylor-series linearisation
# with MEPS strata (VARSTR) and PSUs (VARPSU), weights divided by 3 to pool years.

suppressPackageStartupMessages({
  library(survey); library(haven); library(dplyr); library(ggplot2)
})
options(survey.lonely.psu = "adjust")

here <- if (nzchar(Sys.getenv("REPO_DIR"))) Sys.getenv("REPO_DIR") else "."
data_dir <- file.path(here, "data"); out_dir <- file.path(here, "results")
dir.create(out_dir, showWarnings = FALSE)

years <- list(`2021` = c("h233", "h229a"), `2022` = c("h243", "h239a"), `2023` = c("h251", "h248a"))
comorb <- c("HIBPDX", "CHDDX", "STRKDX", "CANCERDX", "DIABDX_M18", "ARTHDX", "ASTHDX")
antidepressant_class <- 249               # Multum therapeutic sub-class "antidepressants"
other_th <- "THYROID DESICCATED|LIOTHYRONINE|LIOTRIX"

# ------------------------------------------------------------------ data
frames <- list()
for (yr in names(years)) {
  yy <- substr(yr, 3, 4); f <- years[[yr]]
  v <- function(x) paste0(x, yy)
  fy <- read_dta(file.path(data_dir, paste0(f[1], ".dta")),
                 col_select = any_of(c("DUPERSID", "VARSTR", "VARPSU", "AGELAST", "SEX", "RACETHX",
                                       "EMPST31H", "EMPST42H", "EMPST53H", paste0("PERWT", yy, "F"),
                                       v("POVCAT"), v("INSCOV"), v("TOTEXP"), v("RXEXP"), v("TOTSLF"),
                                       v("OBTOTV"), v("OPTOTV"), v("ERTOT"), v("IPDIS"), v("DDNWRK"),
                                       comorb))) |> zap_labels()
  fy <- fy |> rename(W = !!paste0("PERWT", yy, "F"), POVCAT = !!v("POVCAT"), INSCOV = !!v("INSCOV"),
                     totexp = !!v("TOTEXP"), rxexp = !!v("RXEXP"), oop = !!v("TOTSLF"),
                     office = !!v("OBTOTV"), outpatient = !!v("OPTOTV"), er = !!v("ERTOT"),
                     hosp = !!v("IPDIS"), days_missed = !!v("DDNWRK"))
  rx <- read_dta(file.path(data_dir, paste0(f[2], ".dta")),
                 col_select = c("DUPERSID", "RXDRGNAM", "TC1S1", "TC2S1", "TC3S1", paste0("RXXP", yy, "X"))) |>
    zap_labels()
  rx$name <- toupper(rx$RXDRGNAM); rx$cost <- rx[[paste0("RXXP", yy, "X")]]
  is_lt4 <- grepl("LEVOTHYROXINE", rx$name)
  lt4_cost <- rx[is_lt4, ] |> group_by(DUPERSID) |> summarise(lt4_cost = sum(cost), .groups = "drop")
  adep <- unique(rx$DUPERSID[rx$TC1S1 == antidepressant_class | rx$TC2S1 == antidepressant_class |
                               rx$TC3S1 == antidepressant_class])
  fy <- fy |> left_join(lt4_cost, by = "DUPERSID") |>
    mutate(year = as.integer(yr),
           LT4 = as.integer(DUPERSID %in% rx$DUPERSID[is_lt4]),
           other_TH = DUPERSID %in% rx$DUPERSID[grepl(other_th, rx$name)],
           antidep = as.integer(DUPERSID %in% adep),
           lt4_cost = coalesce(lt4_cost, 0))
  frames[[yr]] <- fy
}
X <- bind_rows(frames)

for (v in c("totexp", "rxexp", "oop", "office", "outpatient", "er", "hosp", "days_missed"))
  X[[v]][X[[v]] < 0] <- NA
for (v in comorb) X[[v]] <- as.integer(X[[v]] == 1)
X <- X |> mutate(
  W3 = W / 3,
  female = as.integer(SEX == 2),
  stratum = paste(year, VARSTR, sep = "_"),       # strata kept distinct across years
  employed = (EMPST31H == 1) | (EMPST42H == 1) | (EMPST53H == 1),
  n_comorb = rowSums(across(all_of(comorb))),
  exp_excl_lt4 = pmax(totexp - lt4_cost, 0),       # spending minus levothyroxine itself
  nonrx_exp = pmax(totexp - rxexp, 0),
  RACETHX = factor(RACETHX), POVCAT = factor(POVCAT), INSCOV = factor(INSCOV), year = factor(year),
  adult = AGELAST >= 18,
  domain = adult & W > 0 & !other_TH
)

flow <- data.frame(step = c("Persons in the 2021-2023 consolidated files", "Aged 18 or older",
                            "Positive person weight", "No liothyronine or desiccated thyroid",
                            "  of whom levothyroxine users"),
                   n = c(nrow(X), sum(X$adult), sum(X$adult & X$W > 0), sum(X$domain),
                         sum(X$domain & X$LT4 == 1)))
write.csv(flow, file.path(out_dir, "flow.csv"), row.names = FALSE)

# full design first, then subset: keeps every PSU for correct variance
des_all <- svydesign(ids = ~VARPSU, strata = ~stratum, weights = ~W3, nest = TRUE,
                     data = X |> filter(W > 0))
des <- subset(des_all, domain)

# ------------------------------------------------------------------ table 1
t1vars <- c("AGELAST", "female", "employed", "n_comorb", "antidep", "totexp", "lt4_cost")
t1 <- lapply(c(1, 0), function(g) {
  d <- subset(des, LT4 == g)
  m <- sapply(t1vars, function(v) coef(svymean(as.formula(paste0("~as.numeric(", v, ")")), d, na.rm = TRUE)))
  c(n = sum(des$variables$LT4 == g), weighted_N_millions = sum(weights(d)) / 1e6, m)
})
t1 <- data.frame(measure = names(t1[[1]]), levothyroxine = round(t1[[1]], 2), no_thyroid_hormone = round(t1[[2]], 2))
t1$measure <- c("n", "weighted N (millions)", "age, mean", "female, proportion", "employed, proportion",
                "chronic conditions (of 7), mean", "antidepressant use, proportion",
                "total expenditure, mean US$", "levothyroxine spending, mean US$")
write.csv(t1, file.path(out_dir, "table1_characteristics.csv"), row.names = FALSE)

# ------------------------------------------------------------------ models
m1 <- "LT4 + AGELAST + I(AGELAST^2) + female + RACETHX + POVCAT + INSCOV + year"
m2 <- paste(m1, "+", paste(comorb, collapse = " + "), "+ antidep")

fit_one <- function(design, y, rhs) {
  d <- subset(design, !is.na(get(y)))
  fit <- svyglm(as.formula(paste(y, "~", rhs)), design = d, family = quasipoisson())
  b <- coef(fit); V <- vcov(fit)
  rr <- exp(b["LT4"]); ci <- exp(b["LT4"] + c(-1, 1) * qt(0.975, fit$df.residual) * sqrt(V["LT4", "LT4"]))
  # adjusted excess per treated person (ATT), recycled predictions, delta-method SE
  Xm <- model.matrix(fit); w <- weights(d, "sampling")
  tr <- Xm[, "LT4"] == 1
  X1 <- Xm[tr, , drop = FALSE]; X0 <- X1; X0[, "LT4"] <- 0
  mu1 <- exp(drop(X1 %*% b)); mu0 <- exp(drop(X0 %*% b)); wt <- w[tr] / sum(w[tr])
  inc <- sum(wt * (mu1 - mu0))
  grad <- colSums(wt * (mu1 * X1 - mu0 * X0))
  se <- sqrt(drop(t(grad) %*% V %*% grad))
  data.frame(ratio = rr, rr_lo = ci[1], rr_hi = ci[2],
             p = summary(fit)$coefficients["LT4", "Pr(>|t|)"],
             excess = inc, excess_lo = inc - 1.96 * se, excess_hi = inc + 1.96 * se)
}

outcomes <- list(
  c("totexp", "Total health care expenditure (US$)"),
  c("exp_excl_lt4", "Expenditure excluding levothyroxine itself (US$)"),
  c("nonrx_exp", "Non-prescription expenditure (US$)"),
  c("rxexp", "Prescription drug expenditure (US$)"),
  c("oop", "Out-of-pocket expenditure (US$)"),
  c("office", "Office-based visits"),
  c("outpatient", "Hospital outpatient visits"),
  c("er", "Emergency room visits"),
  c("hosp", "Hospital discharges"),
  c("days_missed", "Work days missed (employed adults)"))

rows <- list()
for (o in outcomes) {
  design <- if (o[1] == "days_missed") subset(des, employed) else des
  mean_g <- function(g) coef(svymean(as.formula(paste0("~", o[1])), subset(design, LT4 == g), na.rm = TRUE))
  for (mm in list(c("model 1", m1), c("model 2", m2))) {
    r <- fit_one(design, o[1], mm[2])
    rows[[length(rows) + 1]] <- cbind(data.frame(outcome = o[2], model = mm[1],
                                                 LT4_mean = mean_g(1), controls_mean = mean_g(0)), r)
  }
}
T2 <- bind_rows(rows); rownames(T2) <- NULL
write.csv(T2 |> mutate(across(where(is.numeric), ~ signif(.x, 5))),
          file.path(out_dir, "table2_use_expenditure.csv"), row.names = FALSE)

# national excess spending
lt_N <- sum(weights(subset(des, LT4 == 1)))
T3 <- T2 |> filter(outcome %in% c("Total health care expenditure (US$)",
                                  "Expenditure excluding levothyroxine itself (US$)")) |>
  transmute(outcome, model, excess_per_person = excess, excess_lo, excess_hi,
            national_bn = excess * lt_N / 1e9, national_lo_bn = excess_lo * lt_N / 1e9,
            national_hi_bn = excess_hi * lt_N / 1e9)
write.csv(T3 |> mutate(across(where(is.numeric), ~ round(.x, 2))),
          file.path(out_dir, "table3_excess_spending.csv"), row.names = FALSE)

print(flow); print(t1)
print(T2 |> mutate(across(where(is.numeric), ~ signif(.x, 4))), row.names = FALSE)
print(T3, row.names = FALSE)
cat("Weighted N levothyroxine users (millions):", round(lt_N / 1e6, 2), "\n")

# ------------------------------------------------------------------ figure
short <- c("Total health care expenditure (US$)" = "Total expenditure",
           "Expenditure excluding levothyroxine itself (US$)" = "Expenditure excl. levothyroxine",
           "Non-prescription expenditure (US$)" = "Non-prescription expenditure",
           "Prescription drug expenditure (US$)" = "Prescription drug expenditure",
           "Out-of-pocket expenditure (US$)" = "Out-of-pocket expenditure",
           "Office-based visits" = "Office-based visits",
           "Hospital outpatient visits" = "Hospital outpatient visits",
           "Emergency room visits" = "Emergency room visits",
           "Hospital discharges" = "Hospital stays",
           "Work days missed (employed adults)" = "Work days missed (employed)")
fd <- T2 |> mutate(label = factor(short[outcome], levels = rev(short)),
                   model = factor(model, labels = c("Adjusted for demographics",
                                                    "+ chronic conditions and antidepressants")))
p <- ggplot(fd, aes(x = ratio, y = label, colour = model, shape = model)) +
  geom_vline(xintercept = 1, colour = "#6B6B6B", linewidth = 0.3) +
  geom_errorbar(aes(xmin = rr_lo, xmax = rr_hi), width = 0, linewidth = 0.45, orientation = "y",
                 position = position_dodge(width = -0.55)) +
  geom_point(size = 1.9, fill = "white", position = position_dodge(width = -0.55)) +
  scale_x_log10(breaks = c(0.9, 1, 1.1, 1.25, 1.4, 1.6), labels = c("0.9", "1", "1.1", "1.25", "1.4", "1.6")) +
  scale_colour_manual(values = c("#1f4e79", "#7f9fbd"), name = NULL) +
  scale_shape_manual(values = c(16, 22), name = NULL) +
  labs(x = "Ratio of means, levothyroxine vs untreated adults", y = NULL,
       title = "Higher use of care and spending in levothyroxine users") +
  guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2)) +
  theme_classic(base_size = 9) +
  theme(legend.position = "bottom", legend.justification = "left", plot.title = element_text(size = 9, hjust = 0, face = "plain"),
        plot.title.position = "plot", axis.text = element_text(size = 7, colour = "black"),
        legend.text = element_text(size = 8))
ggsave(file.path(here, "figure_burden.png"), p, width = 5.6, height = 3.9, dpi = 400)
cat("saved figure_burden.png\n")
