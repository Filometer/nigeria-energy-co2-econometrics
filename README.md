# Non-Renewable Energy Consumption and Carbon Emissions in Nigeria (1990–2025)

An empirical time-series econometric investigation into the trends, short- and long-run elasticities, and causal dynamics of disaggregated fossil fuel consumption (**oil, natural gas, and coal**) on **carbon dioxide ($\text{CO}_2$) emissions** in Nigeria, grounded in the **Environmental Kuznets Curve (EKC)** and **STIRPAT** frameworks.

[![R](https://img.shields.io/badge/R-4.x-276DC3?logo=r&logoColor=white)](scripts/nigeria_energy_co2_analysis.R)
[![Method](https://img.shields.io/badge/Method-ARDL%20%7C%20Toda--Yamamoto-1B365D)](reports/Chapter_4_Data_Presentation_and_Analysis.docx)
[![Data](https://img.shields.io/badge/Data-World%20Bank%20WDI%20%7C%20U.S.%20EIA-2E6F40)](data/project_dataset_verified.csv)

---

## Executive Summary & Key Findings

1. **Persistent Upward Trends (1990–2025):** All four core series exhibited statistically significant upward trends ($p < 0.001$): $\text{CO}_2$ emissions rose by **+263.4%**, oil consumption by **+116.4%**, natural gas by **+494.4%**, and coal by **+1,163.4%** (from a low 1990s base).
2. **Long-Run Cointegration & Fuel Asymmetry (ARDL Bounds Test):**
   - Cointegration confirmed at the 1% level ($F = 5.8073 > 4.43$).
   - **Oil consumption** is the primary fossil-fuel driver of long-run emissions ($\beta = +0.5189$, $p = 0.0265$).
   - **Domestic natural gas consumption** exerts a statistically significant *mitigating* long-run effect ($\beta = -0.3839$, $p = 0.0073$), reflecting fuel-switching away from diesel/petrol generators and reduced routine gas flaring.
   - **Urbanisation** is the largest structural amplifier of long-run emissions ($\beta = +5.4602$, $p < 0.0001$).
   - **Rapid Equilibrium Adjustment:** $\text{ECT}_{t-1} = -1.0868$ ($p < 0.0001$), confirming rapid convergence back to long-run equilibrium within ~1 year.
3. **Unidirectional Causality (Toda-Yamamoto MWALD):** Statistically significant unidirectional Granger causality runs from **natural gas consumption to $\text{CO}_2$ emissions** ($\text{GAS} \rightarrow \text{CO}_2$, $\chi^2(2) = 7.9521, p = 0.0188$), with no reverse feedback from emissions to any fossil fuel source.

---

## Visual Highlights

### Historical Trends (1990–2025)
![Trends of CO2 and Fossil Fuels in Nigeria](figures/fig_4_1_trends_R.png)

### ARDL Parameter Stability (CUSUM Test)
![CUSUM Parameter Stability](figures/fig_4_2_cusum_R.png)
---

## Methodology & Econometric Pipeline

| Stage | Technique | R Packages |
| :--- | :--- | :--- |
| **Preliminary Checks** | Descriptive stats, Jarque-Bera, Pearson correlation, ADF & Phillips-Perron unit root tests | `moments`, `tseries`, `urca` |
| **Objective 1 (Trends)** | Sub-period CAGRs (1990–2000, 2001–2010, 2011–2025) & log-linear trend regressions | `dplyr`, `ggplot2`, `patchwork` |
| **Objective 2 (Impact)** | $\text{ARDL}(1,0,2,2,0,1,2)$ Bounds Test, Long-Run Elasticities, Short-Run ECM, Newey-West HAC | `ARDL`, `lmtest`, `sandwich` |
| **Diagnostics** | Breusch-Pagan-Godfrey, Breusch-Godfrey LM, Ramsey RESET, VIF, Recursive CUSUM | `car`, `strucchange` |
| **Objective 3 (Causality)** | Toda-Yamamoto MWALD Granger Non-Causality ($\text{VAR}(3), p=2, d_{\max}=1$) | `vars`, `aod` |

---

## How to Reproduce

1. Clone this repository:
   ```bash
   git clone [https://github.com/Filometer/nigeria-fossil-fuels-co2-econometrics.git](https://github.com/Filometer/nigeria-fossil-fuels-co2-econometrics.git)
   cd nigeria-fossil-fuels-co2-econometrics
   ```
2. Open `scripts/nigeria_energy_co2_analysis.R` in **RStudio**.
3. Run the script — missing CRAN packages are installed automatically, and all tables and 300 DPI figures will be reproduced directly from `data/project_dataset_verified.csv`.

---

## Data Sources
- **World Bank World Development Indicators (WDI):** $\text{CO}_2$ emissions (kt), Real GDP per capita (constant 2015 US$), Urbanisation (% of population), Trade openness (% of GDP).
- **U.S. Energy Information Administration (EIA):** Oil consumption ('000 bbl/day), Natural gas consumption (Bcf), Coal consumption ('000 short tons).
