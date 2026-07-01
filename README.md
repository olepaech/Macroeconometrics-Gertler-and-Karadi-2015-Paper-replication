# Monetary Policy Identification: Proxy-SVAR Replication & Extensions

**Course**: Macroeconometrics — Tilburg University  
**Authors**: Keienburg & Paech

## Overview

Replication of Gertler & Karadi (2015) Figure 2 and three alternative monetary policy identification strategies using a Proxy Structural VAR framework estimated on monthly U.S. data (1979:7–2012:6).

## Identification Strategies

| # | Method | Instrument / Mechanism |
|---|--------|------------------------|
| Baseline | GK (2015) Proxy-SVAR | FF4 futures surprise (Gürkaynak et al.) |
| Alt. 1 | JK (2020) Sign-Filtered Proxy-SVAR | FF4 filtered by sign restrictions (Jarociński & Karadi) |
| Alt. 2 | Identification through Heteroskedasticity | Variance shift: Volcker era vs. Great Moderation (Lanne-Lütkepohl 2008) |
| Alt. 3 | MPI Proxy-SVAR | Miranda-Agrippino & Ricco (2021) instrument |

## VAR Specification

- **Variables**: 1-year rate (GS1), CPI, Industrial Production (IP), Excess Bond Premium (EBP), Mortgage spread, CP spread
- **Lags**: 12 (monthly data, following GK)
- **Horizon**: 48 months
- **Bootstrap**: 1000 wild bootstrap draws, 95% confidence bands

## Repository Structure

```
code/                Main MATLAB scripts
  Main.m             Entry point — runs all estimations and produces all figures
  Import_Data.m      Data loading and preprocessing
  doVAR.m            Baseline GK Proxy-SVAR estimation
  doProxySVAR_JK.m           Alt. 1: JK sign-filtered Proxy-SVAR
  doHeteroSVAR.m             Alt. 2: Heteroskedasticity-based identification
  doProxySVARbootstrap_*.m   Bootstrap routines
  plot_*.m           Figure generation scripts

data/
  DATASET.mat                Main VAR dataset (GK 2015 vintage)
  VAR_data.csv               VAR variables
  factor_data.csv            Instrument series
  factor_data_modified.xlsx  Extended factors incl. MPI

ReprFiles_GK_2013-0329/   Original GK (2015) replication files

output/              Generated figures (not tracked)
```

## Running the Code

Requires **MATLAB** (tested on R2023b+). From the `code/` directory:

```matlab
Main
```

All seven figures are saved as PDFs to `output/`.

## References

- Gertler & Karadi (2015). *Monetary Policy Surprises, Credit Costs, and Economic Activity*. AEJ: Macroeconomics.
- Jarociński & Karadi (2020). *Deconstructing Monetary Policy Surprises*. AEJ: Macroeconomics.
- Lanne & Lütkepohl (2008). *Identifying Monetary Policy Shocks via Changes in Volatility*. JMCB.
- Miranda-Agrippino & Ricco (2021). *The Transmission of Monetary Policy Shocks*. AEJ: Macroeconomics.
