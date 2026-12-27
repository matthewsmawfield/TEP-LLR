## Unified Results Table

| Estimator | η (×10⁻⁴) | Error (×10⁻⁵) | SNR | N | Method | Status |
|-----------|-----------|----------------|-----|---|--------|--------|
| precision_weighted_full_systematic | -3.50 | 3.10 | 11.27σ | 25,445 | Full-systematic WLS with 1/σ² per-station weights on cosD + cos2D + sin_m + cos_m + sin_y + cos_y + const | PRIMARY HEADLINE ESTIMAND — uses every observation; no data deleted |
| cooks_excised_full_systematic | -3.73 | 4.98 | 7.49σ | 23,833 | Full-systematic OLS with Cook's Distance excision (D > 4/n) on cosD + cos2D + sin_m + cos_m + sin_y + cos_y + const | SECONDARY ROBUSTNESS CHECK — confirms signal persists after removing 1,608 high-leverage points |
| full_systematic_ols | -3.81 | 6.62 | 5.75σ | 25,445 | OLS with full systematic model (cosD + cos2D + sin_m + cos_m + sin_y + cos_y + const) | SYSTEMATIC-CONTROLLED SENSITIVITY - upper bound; most leverage-sensitive |
| ar1_gls_full_model | -4.26 | 2.22 | 19.17σ | 25,445 | Full-model AR(1) GLS with Cochrane-Orcutt on full design matrix + cluster-robust SE (by station) | ROBUSTNESS CHECK - accounts for temporal autocorrelation with systematic controls |
| ar1_gls_cosd_only | -2.96 | 3.29 | 9.01σ | 25,445 | cosD-only AR(1) GLS with Cochrane-Orcutt + cluster-robust SE (by station) | COMPARISON - cosD-only; superseded by full-systematic model |
| full_sample_ols | -2.84 | 6.06 | 4.68σ | 25,445 | cosD-only OLS with 6σ-equivalent (MAD-based) outlier cleaning (step_003) | SECONDARY - cosD-only baseline |
| bayesian_mcmc | -2.78 | 6.65 | 4.17σ | 25,445 | Ensemble MCMC (32 walkers, 5000 steps) | SECONDARY - consistent with primary |
| leverage_excised_ols | -3.07 | 5.85 | 5.25σ | 25,166 | cosD-only OLS with Cook's Distance excision (threshold: 4/n) | DIAGNOSTIC - cosD-only leverage check |

### Robust Estimands

| Estimator | η (×10⁻⁴) | Error (×10⁻⁵) | SNR | Method | Status |
|-----------|-----------|----------------|-----|--------|--------|
| theil_sen | -2.93 | N/A | N/A | Median of pairwise slopes (cosD-only) | NONPARAMETRIC LOWER ENVELOPE - cosD-only; not directly comparable to full-systematic |
| precision_weighted_cosd_only | -3.00 | 5.13 | 5.84σ | cosD-only WLS with 1/σ² station weights | CROSS-STATION VALIDATION - cosD-only baseline |

### Table A: Station-level regression estimates

| Station | N | η (×10⁻⁴) | ση (×10⁻⁴) | η/ση |
|---------|---|-----------|------------|------|
| APO | 2,595 | -2.59 | 0.87 | 2.98 |
| Grasse | 18,742 | -3.38 | 0.66 | 5.11 |
| Haleakala | 666 | 13.92 | 11.64 | 1.20 |
| Matera | 345 | 6.33 | 8.48 | 0.75 |
| McDonald2 | 3,097 | 1.20 | 3.06 | 0.39 |

### Table B: Station-level phase-correlation diagnostics

| Station | r(R, cos D) | p-value | Phase coverage | RMS (cm) |
|---------|-------------|---------|----------------|----------|
| APO | -0.0584 | 2.90e-03 | Good | 3.16 |
| Grasse | -0.0373 | 3.20e-07 | Good | 5.90 |
| Haleakala | 0.0464 | 2.32e-01 | Biased: mean cos(D)=-0.336 | 10.62 |
| Matera | 0.0403 | 4.56e-01 | Biased: mean cos(D)=-0.010 | 5.89 |
| McDonald2 | 0.0070 | 6.96e-01 | Biased: mean cos(D)=-0.318 | 8.07 |