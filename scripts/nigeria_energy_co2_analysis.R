# ==============================================================================
# IMPACT OF NON-RENEWABLE ENERGY CONSUMPTION ON CARBON EMISSIONS IN NIGERIA
# Period: 1990 - 2025 (N = 36 Annual Observations)
# Full Replication Script for Chapter Four (Tables 4.1 - 4.8 & Figures 4.1 - 4.2)
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. INSTALL AND LOAD REQUIRED PACKAGES
# ------------------------------------------------------------------------------
required_packages <- c(
  "readr", "dplyr", "tidyr", "moments", "tseries", "urca",
  "ARDL", "lmtest", "sandwich", "car", "strucchange",
  "vars", "aod", "ggplot2", "patchwork"
)

installed <- rownames(installed.packages())
for (pkg in required_packages) {
  if (!(pkg %in% installed)) {
    install.packages(pkg, dependencies = TRUE)
  }
}

invisible(lapply(required_packages, library, character.only = TRUE))

# ------------------------------------------------------------------------------
# 1. LOAD DATASET
# ------------------------------------------------------------------------------
# Ensure 'project_dataset_verified.csv' is in your RStudio working directory
# (Session -> Set Working Directory -> To Source File Location)
df <- read_csv("data/project_dataset_verified.csv", show_col_types = FALSE)

# Verify structure and missing values
cat("\n=== DATASET OVERVIEW ===\n")
print(dim(df))
print(head(df[, c("YEAR", "CO2", "PETCONS", "GASCONS", "COAL_CONS", "GDPPC", "URBANISATION", "TRADE_OPENNESS")]))

# Create time index t = 1, ..., 36 for Objective 1 trend regressions
df <- df %>% mutate(t = row_number())

# Convert to time-series object (ts) starting in 1990
ts_data <- ts(df[, c("LCO2", "LOIL", "LGAS", "LCOL", "LGDP", "LURB", "LTRD")],
              start = 1990, frequency = 1)

# ------------------------------------------------------------------------------
# 2. TABLE 4.1: DESCRIPTIVE STATISTICS (LEVELS & LOGS)
# ------------------------------------------------------------------------------
compute_desc <- function(data, cols) {
  res <- lapply(cols, function(col) {
    x <- data[[col]]
    jb <- jarque.bera.test(x)
    data.frame(
      Variable = col,
      Mean     = round(mean(x, na.rm = TRUE), 4),
      Median   = round(median(x, na.rm = TRUE), 4),
      Maximum  = round(max(x, na.rm = TRUE), 4),
      Minimum  = round(min(x, na.rm = TRUE), 4),
      Std_Dev  = round(sd(x, na.rm = TRUE), 4),
      Skewness = round(skewness(x, na.rm = TRUE), 4),
      Kurtosis = round(kurtosis(x, na.rm = TRUE), 4),
      JB_Stat  = round(as.numeric(jb$statistic), 4),
      JB_Prob  = round(as.numeric(jb$p.value), 4)
    )
  })
  bind_rows(res)
}

level_cols <- c("CO2", "PETCONS", "GASCONS", "COAL_CONS", "GDPPC", "URBANISATION", "TRADE_OPENNESS")
log_cols   <- c("LCO2", "LOIL", "LGAS", "LCOL", "LGDP", "LURB", "LTRD")

cat("\n=== TABLE 4.1 (PANEL A): DESCRIPTIVE STATISTICS — ORIGINAL SERIES ===\n")
print(compute_desc(df, level_cols), row.names = FALSE)

cat("\n=== TABLE 4.1 (PANEL B): DESCRIPTIVE STATISTICS — LOG-TRANSFORMED SERIES ===\n")
print(compute_desc(df, log_cols), row.names = FALSE)

# ------------------------------------------------------------------------------
# 3. TABLE 4.2: PAIRWISE PEARSON CORRELATION MATRIX & P-VALUES
# ------------------------------------------------------------------------------
cat("\n=== TABLE 4.2: PAIRWISE CORRELATION MATRIX (LOGS) ===\n")
cor_mat <- cor(df[, log_cols])
print(round(cor_mat, 4))

p_mat <- matrix(NA, nrow = length(log_cols), ncol = length(log_cols),
                dimnames = list(log_cols, log_cols))
for (i in seq_along(log_cols)) {
  for (j in seq_along(log_cols)) {
    p_mat[i, j] <- cor.test(df[[log_cols[i]]], df[[log_cols[j]]])$p.value
  }
}
cat("\n--- Correlation p-values ---\n")
print(round(p_mat, 4))

# ------------------------------------------------------------------------------
# 4. TABLE 4.3: UNIT ROOT TESTS (ADF & PHILLIPS-PERRON)
# ------------------------------------------------------------------------------
cat("\n=== TABLE 4.3: UNIT ROOT TESTS (ADF & PP) ===\n")
# Using urca::ur.df (AIC lag selection) and urca::ur.pp (Z-tau statistic)
run_unit_root <- function(series, var_name) {
  d_series <- diff(series)
  
  adf_lvl_c  <- ur.df(series, type = "drift", selectlags = "AIC")
  adf_lvl_ct <- ur.df(series, type = "trend", selectlags = "AIC")
  adf_1st_c  <- ur.df(d_series, type = "drift", selectlags = "AIC")
  adf_1st_ct <- ur.df(d_series, type = "trend", selectlags = "AIC")
  
  pp_lvl_c   <- ur.pp(series, type = "Z-tau", model = "constant", lags = "short")
  pp_lvl_ct  <- ur.pp(series, type = "Z-tau", model = "trend", lags = "short")
  pp_1st_c   <- ur.pp(d_series, type = "Z-tau", model = "constant", lags = "short")
  pp_1st_ct  <- ur.pp(d_series, type = "Z-tau", model = "trend", lags = "short")
  
  data.frame(
    Variable   = var_name,
    ADF_Lvl_C  = round(adf_lvl_c@teststat[1], 3),
    ADF_Lvl_CT = round(adf_lvl_ct@teststat[1], 3),
    ADF_1st_C  = round(adf_1st_c@teststat[1], 3),
    ADF_1st_CT = round(adf_1st_ct@teststat[1], 3),
    PP_Lvl_C   = round(pp_lvl_c@teststat, 3),
    PP_Lvl_CT  = round(pp_lvl_ct@teststat, 3),
    PP_1st_C   = round(pp_1st_c@teststat, 3),
    PP_1st_CT  = round(pp_1st_ct@teststat, 3)
  )
}

ur_table <- bind_rows(lapply(log_cols, function(v) run_unit_root(df[[v]], v)))
print(ur_table, row.names = FALSE)
cat("\nNote: 5% Critical Values — Drift (Intercept): -2.95 | Trend & Intercept: -3.54\n")

# ------------------------------------------------------------------------------
# 5. OBJECTIVE 1: TREND ANALYSIS (TABLE 4.4 & FIGURE 4.1)
# ------------------------------------------------------------------------------
cat("\n=== TABLE 4.4: GROWTH RATES & LOG-LINEAR TREND REGRESSIONS (1990-2025) ===\n")

calc_cagr <- function(data, col, start_yr, end_yr) {
  sub <- data %>% filter(YEAR >= start_yr & YEAR <= end_yr)
  n_periods <- nrow(sub) - 1
  ((tail(sub[[col]], 1) / head(sub[[col]], 1))^(1 / n_periods) - 1) * 100
}

trend_pairs <- list(
  c("LCO2", "CO2"),
  c("LOIL", "PETCONS"),
  c("LGAS", "GASCONS"),
  c("LCOL", "COAL_CONS")
)

trend_results <- lapply(trend_pairs, function(pair) {
  lvar <- pair[1]; rvar <- pair[2]
  mod  <- lm(as.formula(paste(lvar, "~ t")), data = df)
  sm   <- summary(mod)
  
  val_1990 <- df[[rvar]][1]
  val_2025 <- tail(df[[rvar]], 1)
  pct_chg  <- ((val_2025 - val_1990) / val_1990) * 100
  
  data.frame(
    Series       = paste0(rvar, " (", lvar, ")"),
    Val_1990     = round(val_1990, 2),
    Val_2025     = round(val_2025, 2),
    Total_Pct    = round(pct_chg, 2),
    CAGR_90_25   = round(calc_cagr(df, rvar, 1990, 2025), 2),
    CAGR_90_00   = round(calc_cagr(df, rvar, 1990, 2000), 2),
    CAGR_01_10   = round(calc_cagr(df, rvar, 2001, 2010), 2),
    CAGR_11_25   = round(calc_cagr(df, rvar, 2011, 2025), 2),
    Trend_Beta   = round(coef(sm)["t", "Estimate"], 4),
    Std_Error    = round(coef(sm)["t", "Std. Error"], 4),
    t_Stat       = round(coef(sm)["t", "t value"], 3),
    p_Value      = round(coef(sm)["t", "Pr(>|t|)"], 4),
    R_Squared    = round(sm$r.squared, 3)
  )
})
print(bind_rows(trend_results), row.names = FALSE)

# Generate Figure 4.1 (2x2 Publication-Quality Time-Series Trend Plot)
make_trend_plot <- function(data, rvar, title_txt, y_lab, line_col) {
  mod <- lm(log(data[[rvar]]) ~ data$t)
  plot_df <- data.frame(
    YEAR = data$YEAR,
    Observed = data[[rvar]],
    Trend = exp(fitted(mod))
  )
  ggplot(plot_df, aes(x = YEAR)) +
    geom_line(aes(y = Observed, color = "Observed Series"), linewidth = 0.9) +
    geom_point(aes(y = Observed, color = "Observed Series"), size = 1.4) +
    geom_line(aes(y = Trend, color = "Log-Linear Trend"), linewidth = 0.85, linetype = "dashed") +
    scale_color_manual(values = c("Observed Series" = line_col, "Log-Linear Trend" = "#D97706")) +
    scale_x_continuous(breaks = seq(1990, 2025, by = 5)) +
    labs(title = title_txt, x = "Year", y = y_lab, color = NULL) +
    theme_minimal(base_size = 10) +
    theme(
      plot.title = element_text(face = "bold", size = 10.5),
      legend.position = c(0.22, 0.86),
      legend.background = element_blank(),
      panel.grid.minor = element_blank()
    )
}

p1 <- make_trend_plot(df, "CO2",       "A. Carbon Dioxide Emissions (CO2)",  "Kilotonnes (kt)",            "#1B365D")
p2 <- make_trend_plot(df, "PETCONS",   "B. Oil Consumption (OIL)",           "Thousand Barrels / Day",     "#8B2635")
p3 <- make_trend_plot(df, "GASCONS",   "C. Natural Gas Consumption (GAS)",   "Billion Cubic Feet / Year",  "#2E6F40")
p4 <- make_trend_plot(df, "COAL_CONS", "D. Coal Consumption (COL)",          "Thousand Short Tons / Year", "#4A4E69")

fig_4_1 <- (p1 | p2) / (p3 | p4)
ggsave("fig_4_1_trends_R.png", plot = fig_4_1, width = 10.5, height = 7.2, dpi = 300, bg = "white")
cat("\nSaved Figure 4.1 to 'fig_4_1_trends_R.png'\n")

# ------------------------------------------------------------------------------
# 6. OBJECTIVE 2: ARDL BOUNDS TEST, LONG-RUN & SHORT-RUN ECM (TABLES 4.5 & 4.6)
# ------------------------------------------------------------------------------
cat("\n=== OBJECTIVE 2: ARDL MODEL ESTIMATION ===\n")

# Optional: Automatic lag selection via AIC (maxlag = 2)
# auto_mod <- auto_ardl(LCO2 ~ LOIL + LGAS + LCOL + LGDP + LURB + LTRD,
#                       data = ts_data, max_order = 2, selection = "AIC")
# print(auto_mod$top_orders)

# Estimate ARDL(1, 0, 2, 2, 0, 1, 2) matching Chapter Four
ardl_mod <- ardl(LCO2 ~ LOIL + LGAS + LCOL + LGDP + LURB + LTRD,
                 data = ts_data, order = c(1, 0, 2, 2, 0, 1, 2))

# Unrestricted Error Correction Model (UECM)
uecm_mod <- uecm(ardl_mod)
cat("\n--- ARDL-UECM Summary ---\n")
print(summary(uecm_mod))

# Table 4.5: Pesaran, Shin & Smith (2001) Bounds F-Test (Case 3: Unrestricted Intercept, No Trend)
cat("\n=== TABLE 4.5: ARDL BOUNDS F-TEST (CASE 3) ===\n")
bounds_res <- bounds_f_test(uecm_mod, case = 3)
print(bounds_res)

# Table 4.6 (Panel A): Long-Run Elasticities
cat("\n=== TABLE 4.6 (PANEL A): LONG-RUN ELASTICITIES ===\n")
lr_mult <- multipliers(ardl_mod, type = "lr")
print(lr_mult)

# Newey-West HAC Robust Inference on UECM (maxlags = 2, per Section 3.6.3.3)
cat("\n--- Newey-West HAC Inference on UECM (lag = 2) ---\n")
print(coeftest(uecm_mod, vcov = NeweyWest(uecm_mod, lag = 2, prewhite = FALSE)))

# Table 4.6 (Panel B): Restricted Error Correction Model (Short-Run ECM)
cat("\n=== TABLE 4.6 (PANEL B): SHORT-RUN ERROR CORRECTION MODEL (ECM) ===\n")
recm_mod <- recm(uecm_mod, case = 3)
print(summary(recm_mod))

# ------------------------------------------------------------------------------
# 7. POST-ESTIMATION DIAGNOSTICS & CUSUM STABILITY (TABLE 4.7 & FIGURE 4.2)
# ------------------------------------------------------------------------------
cat("\n=== TABLE 4.7: POST-ESTIMATION DIAGNOSTICS ===\n")
uecm_lm <- to_lm(uecm_mod)

# 1. Jarque-Bera Normality Test
cat("\n1. Jarque-Bera Normality Test:\n")
print(jarque.bera.test(residuals(uecm_lm)))

# 2. Breusch-Pagan-Godfrey Heteroskedasticity Test
cat("\n2. Breusch-Pagan-Godfrey Heteroskedasticity Test:\n")
print(bptest(uecm_lm))

# 3. Breusch-Godfrey Serial Correlation LM Test (Lags 1 and 2)
cat("\n3. Breusch-Godfrey Serial Correlation Test (Lag 1):\n")
print(bgtest(uecm_lm, order = 1))
cat("\n3b. Breusch-Godfrey Serial Correlation Test (Lag 2):\n")
print(bgtest(uecm_lm, order = 2))

# 4. Ramsey RESET Specification Test (Power = 2)
cat("\n4. Ramsey RESET Functional Form Test:\n")
print(resettest(uecm_lm, power = 2, type = "fitted"))

# 5. Multicollinearity (VIF & Tolerance) on Static Level Regressors (Eq. 3.5)
cat("\n5. Multicollinearity Diagnostics (VIF & Tolerance — Equation 3.5):\n")
static_ols <- lm(LCO2 ~ LOIL + LGAS + LCOL + LGDP + LURB + LTRD, data = df)
vif_vals <- vif(static_ols)
vif_df <- data.frame(
  Variable  = names(vif_vals),
  VIF       = round(as.numeric(vif_vals), 4),
  Tolerance = round(1 / as.numeric(vif_vals), 4)
)
print(vif_df, row.names = FALSE)

# 6. CUSUM Parameter Stability Test & Figure 4.2
cat("\n6. Brown-Durbin-Evans Recursive CUSUM Stability Test:\n")
cusum_test <- efp(formula(uecm_lm), data = model.frame(uecm_lm), type = "Rec-CUSUM")
print(sctest(cusum_test))

png("fig_4_2_cusum_R.png", width = 8, height = 4.5, units = "in", res = 300)
plot(cusum_test, main = "CUSUM Test for ARDL Parameter Stability (5% Significance Level)",
     ylab = "Cumulative Sum of Recursive Residuals", col = "#1B365D", lwd = 2)
dev.off()
cat("\nSaved Figure 4.2 to 'fig_4_2_cusum_R.png'\n")

# ------------------------------------------------------------------------------
# 8. OBJECTIVE 3: TODA-YAMAMOTO GRANGER NON-CAUSALITY TEST (TABLE 4.8)
# ------------------------------------------------------------------------------
cat("\n=== TABLE 4.8: TODA-YAMAMOTO MWALD GRANGER CAUSALITY TEST ===\n")

# Step 1: Select optimal VAR lag order p in levels (maxlags = 2)
var_sel <- VARselect(ts_data, lag.max = 2, type = "const")
cat("\n--- VAR Lag Order Selection Criteria ---\n")
print(var_sel$criteria)

# Function to run Toda-Yamamoto MWALD test on first p lags only (d_max = 1)
run_toda_yamamoto <- function(ts_mat, p, d_max = 1) {
  var_aug <- VAR(ts_mat, p = p + d_max, type = "const")
  
  pairs <- list(
    c("LOIL", "LCO2", "OIL -> CO2"),
    c("LGAS", "LCO2", "GAS -> CO2"),
    c("LCOL", "LCO2", "COL -> CO2"),
    c("LCO2", "LOIL", "CO2 -> OIL"),
    c("LCO2", "LGAS", "CO2 -> GAS"),
    c("LCO2", "LCOL", "CO2 -> COL")
  )
  
  results <- lapply(pairs, function(pr) {
    cause  <- pr[1]
    effect <- pr[2]
    label  <- pr[3]
    
    eq_lm  <- var_aug$varresult[[effect]]
    coefs  <- coef(eq_lm)
    vmat   <- vcov(eq_lm)
    
    # Locate indices of ONLY the first p lags of the causal variable
    lag_names <- paste0(cause, ".l", 1:p)
    idx       <- which(names(coefs) %in% lag_names)
    
    wt <- wald.test(b = coefs, Sigma = vmat, Terms = idx)
    data.frame(
      Direction  = label,
      p_Lags     = p,
      MWALD_Chi2 = round(as.numeric(wt$result$chi2["chi2"]), 4),
      df         = as.numeric(wt$result$chi2["df"]),
      p_Value    = round(as.numeric(wt$result$chi2["P"]), 4)
    )
  })
  bind_rows(results)
}

cat("\n--- Optimal Specification: VAR(3) [p = 2, d_max = 1] ---\n")
print(run_toda_yamamoto(ts_data, p = 2, d_max = 1), row.names = FALSE)

cat("\n--- Robustness Specification: VAR(2) [p = 1, d_max = 1] ---\n")
print(run_toda_yamamoto(ts_data, p = 1, d_max = 1), row.names = FALSE)

cat("\n=== ANALYSIS COMPLETE ===\n")
