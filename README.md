# Applying ARFIMA on Causeway Bay FSP Data

Air quality forecasting project conducted as part of research at the Institute of Future Cities (IOFC), The Chinese University of Hong Kong (CUHK).

---

## Project Overview

This project applies a Fractional Autoregressive Integrated Moving Average (ARFIMA) model to forecast daily fine suspended particulate (FSP) concentrations measured at the Causeway Bay air quality monitoring station in Hong Kong. The goal was to evaluate ARFIMA model specifications against a persistence baseline and identify the best-performing model configuration using standard forecasting error measures.

---

## Data

- **Source:** Causeway Bay air quality monitoring station, Hong Kong
- **Period:** January 1, 2016 — December 31, 2018
- **Raw format:** 24 hourly readings per day, 1,096 days total
- **Preprocessing:** Daily means computed from hourly readings; days with all-NA values excluded, yielding 1,093–1,094 usable observations
- **Train/test split:** First 95% (1,038 days) for training; last 5% (55 days) for one-step-ahead forecast testing

> Raw data is not included in this repository as it belongs to IOFC/CUHK. The preprocessing steps are documented in the R script.

---

## Methodology

**Step 1 — Stationarity testing**
Augmented Dickey-Fuller test (`adf.test` from `tseries`) applied to the original series. Test statistic: -6.4235, p-value < 0.01. First-differenced series X1 used in subsequent steps as a conservative choice.

**Step 2 — Fractional differencing order estimation**
Multifractal Detrended Fluctuation Analysis (`MFDFA` package) used to estimate the long-memory parameter d. Settings: m=2, q=2, scale = m+3 : N/4. Estimated d = -0.3660 for FSP.

**Step 3 — ARMA order selection**
ACF and PACF of the d-th differenced series X_d examined to set maximum p and q bounds (both set to 7, adjusted to max q=3 after ACF boundary inspection). `auto.arima()` with ML method and AIC criterion used to select optimal p and q orders.

**Step 4 — Parameter estimation**
`arfima()` function used to estimate AR (phi) and MA (theta) coefficients with fractional order d fixed at -0.366.

**Step 5 — Model comparison**
Three model specifications compared:
- Model 1: ARFIMA(2, -0.366, 1)
- Model 2: ARFIMA(3, -0.366, 0)
- Model 3: ARFIMA(0, -0.366, 3)

---

## Results

**Model comparison — one-step-ahead forecast on test set:**

| Metric | Model 1 | Model 2 | Model 3 |
|--------|---------|---------|---------|
| RMSE   | 7.492   | 7.424   | **7.337** |
| MAPE   | 123.8   | 135.3   | 135.7   |
| MAE    | 5.974   | 5.815   | **5.772** |

Model 3 — ARFIMA(0, -0.366, 3) — outperforms on 2 out of 3 error measures and is the preferred specification.

**Persistence baseline comparison:**

| Metric | Original series | 1st differenced |
|--------|----------------|----------------|
| RMSE   | 10.266         | 15.878         |
| MAPE   | 23.385         | 418.25         |
| MAE    | 7.040          | 10.737         |

All ARFIMA models outperform the persistence baseline on RMSE and MAE.

**Periodic pattern finding:**
The 1st differenced series exhibits a seasonal variance pattern — low variance periods (May–August) alternating with high variance periods (August–May) on an approximately 100/300 observation cycle, suggesting potential for seasonal model extensions.

---

## R Packages Required

```r
install.packages(c(
  "ggplot2",
  "forecast",
  "tseries",
  "MFDFA",
  "fracdiff",
  "tidyr",
  "dplyr",
  "gridExtra",
  "arfima"
))
```

---

## Repository Structure

```
├── README.md
├── IOFC_Rcode.R       # Full analysis script
```

---

## Author

Ivan Fung
Research contributor, Institute of Future Cities, CUHK