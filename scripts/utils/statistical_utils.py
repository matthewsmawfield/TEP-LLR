#!/usr/bin/env python3
"""
Statistical utilities for TEP-LLR analysis.

Contains reusable functions for outlier detection, power analysis,
linear regression, and other statistical methods used across the pipeline.
"""

import numpy as np
from scipy import linalg, stats
from typing import Dict

# Import constants from llr_constants module
from scripts.utils.llr_constants import ETA_SCALE_FACTOR, Z_ALPHA_2
from scripts.utils.config import get_config
from scripts.utils.logger import print_status, get_verbose_mode

TEP_CONFIG = get_config()

def robust_regression(y: np.ndarray, X: np.ndarray, weights: np.ndarray = None, 
                      scale_errors_by_birge: bool = True) -> Dict:
    """
    Perform numerically stable weighted linear regression using QR decomposition.
    
    Formula:
    --------
    Solve for β: y = Xβ + ε
    Weighted version: W^{1/2}y = W^{1/2}Xβ + ε'
    Using QR: Rβ = Qᵀ(W^{1/2}y)
    
    Covariance:
    -----------
    Σ_β = (XᵀWX)⁻¹ σ² = R⁻¹(R⁻ᵀ) σ²
    where σ² is the unbiased variance estimate (Birge-scaled if enabled).
    
    Parameters:
    -----------
    y : np.ndarray, shape (n,)
        Dependent variable (residuals) [m]
    X : np.ndarray, shape (n, k)
        Design matrix (including intercept column if needed)
    weights : np.ndarray, shape (n,), optional
        Observation weights (1/σ²). If None, uniform weighting is used.
    scale_errors_by_birge : bool, default True
        If True, scales formal errors by the Birge Ratio max(1.0, sqrt(chi2_red)).
        
    Returns:
    --------
    Dict containing:
        - coefficients: np.ndarray (β)
        - errors: np.ndarray (scaled standard errors)
        - chi2_red: Reduced chi-squared
        - birge_ratio: Birge Ratio (sqrt of chi2_red)
        - condition_number: Matrix condition number κ(R)
        - n_obs: Number of observations
        - dof: Degrees of freedom
        - rss: Residual sum of squares
    """
    y = np.asarray(y, dtype=float)
    X = np.asarray(X, dtype=float)
    n, k = X.shape
    dof = n - k
    
    if n <= k:
        return {'coefficients': np.full(k, np.nan), 'errors': np.full(k, np.nan), 
                'chi2_red': np.nan, 'birge_ratio': np.nan, 'condition_number': np.nan}
        
    if weights is None:
        weights = np.ones(n)
    
    # Weighted transformation
    sqrt_w = np.sqrt(weights)
    yw = y * sqrt_w
    Xw = X * sqrt_w[:, np.newaxis]
    
    try:
        # QR decomposition and covariance: suppress benign LAPACK overflow
        # warnings from near-rank-deficient weighted designs (SciPy / NumPy 2.x).
        with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
            Q, R = linalg.qr(Xw, mode='economic')

            # Check condition number
            # Stability threshold: kappa < 1e12 for float64
            s = linalg.svdvals(R)
            cond = s[0] / s[-1] if s[-1] > 0 else np.inf

            if cond > 1e12:
                print_status(
                    f"robust_regression: design matrix ill-conditioned "
                    f"(κ = {cond:.2e}); returning NaN coefficients.", "ERROR")
                return {
                    'coefficients': np.full(k, np.nan),
                    'errors': np.full(k, np.nan),
                    'chi2_red': np.nan,
                    'birge_ratio': np.nan,
                    'condition_number': cond,
                    'status': 'SINGULAR'
                }

            # Solve R β = Qᵀ yw
            qty = Q.T @ yw
            beta = linalg.solve_triangular(R, qty)

            # Residuals and Statistics
            y_pred = X @ beta
            residuals = y - y_pred
            rss = np.sum(weights * residuals**2)
            mse = rss / dof

            # Formal Covariance Matrix: (XᵀWX)⁻¹ = (RᵀR)⁻¹
            # (RᵀR)⁻¹ = R⁻¹ (R⁻ᵀ)
            R_inv = linalg.inv(R)
            cov_raw = (R_inv @ R_inv.T)
            errors_formal = np.sqrt(np.diag(cov_raw))

            # Scale by sqrt(MSE) to get standard errors (CRITICAL FIX)
            # Standard formula: error = sqrt(diag((X'X)^-1)) * sqrt(MSE)
            chi2_red = rss / dof
            mse_unbiased = chi2_red  # Since we're using standardized residuals
            errors_ols = errors_formal * np.sqrt(mse_unbiased)

            # Birge Scaling (only scale up if chi2_red > 1)
            birge_ratio = np.sqrt(chi2_red)
            scaling_factor = max(1.0, birge_ratio) if scale_errors_by_birge else 1.0

            errors_birge = errors_ols * scaling_factor
            cov_scaled = cov_raw * (mse_unbiased * scaling_factor**2)

        return {
            'coefficients': beta,
            'errors': errors_birge,
            'chi2_red': chi2_red,
            'birge_ratio': birge_ratio,
            'condition_number': cond,
            'n_obs': n,
            'dof': dof,
            'rss': rss,
            'mse': mse_unbiased,
            'cov': cov_scaled
        }
    except (linalg.LinAlgError, ValueError):
        return {'coefficients': np.full(k, np.nan), 'errors': np.full(k, np.nan), 
                'chi2_red': np.nan, 'birge_ratio': np.nan, 'condition_number': np.nan}

def linear_regression(y: np.ndarray, x: np.ndarray, weights: np.ndarray = None) -> Dict:
    """
    Backward-compatible wrapper for robust_regression.
    Performs y = A*x + B with Birge error scaling.
    """
    n = len(y)
    X = np.column_stack([x, np.ones(n)])
    res = robust_regression(y, X, weights=weights)
    
    A, B = res['coefficients']
    A_err, B_err = res['errors']
    
    # Convert to η
    eta = A / ETA_SCALE_FACTOR
    eta_err = A_err / ETA_SCALE_FACTOR
    
    # Logging
    if get_verbose_mode() and np.isfinite(eta):
        print_status(f"Linear Regression Complete (N={n}, DOF={res['dof']}):", "CALC")
        print_status(f"  RSS={res['rss']:.6e}, MSE={res['mse']:.6e}, χ²_red={res['chi2_red']:.3f}", "CALC")
        print_status(f"  Birge Ratio = {res['birge_ratio']:.3f} (Scaling factor applied: {max(1.0, res['birge_ratio']):.3f})", "CALC")
        print_status(f"  Condition Number κ(R) = {res['condition_number']:.2e}", "CALC")
        print_status(f"  Final η = {eta:.8e} ± {eta_err:.8e}", "CALC")
        
    return {
        'amplitude': A,
        'amplitude_error': A_err,
        'intercept': B,
        'intercept_error': B_err,
        'eta': eta,
        'eta_error': eta_err,
        'chi2_red': res['chi2_red'],
        'birge_ratio': res['birge_ratio'],
        'condition_number': res['condition_number'],
        'rss': res['rss'],
        'n_obs': n,
        'method': 'QR-Decomposition with Birge Scaling',
        'regression_metrics': res
    }

def huber_regression(y: np.ndarray, X: np.ndarray, weights: np.ndarray = None,
                     max_iter: int = 50, tol: float = 1e-6, c: float = 1.345,
                     scale_errors_by_birge: bool = True) -> Dict:
    """
    Iteratively reweighted least-squares with Huber psi-function weights.

    The Huber estimator downweights observations with large standardized
    residuals while retaining 95% asymptotic efficiency at the Gaussian.
    This makes it ideal for station-level fits where a small number of
    outliers (early-era Nd:glass systematics, thermal events) can dominate
    the OLS slope.

    Parameters
    ----------
    y : np.ndarray, shape (n,)
        Dependent variable (residuals) [m]
    X : np.ndarray, shape (n, k)
        Design matrix (including intercept column if needed)
    weights : np.ndarray, shape (n,), optional
        Prior observation weights (1/sigma^2). If None, uniform.
    max_iter : int, default 50
        Maximum IRLS iterations.
    tol : float, default 1e-6
        Convergence tolerance on coefficient change (L2 norm).
    c : float, default 1.345
        Huber tuning constant (1.345 gives 95% efficiency for Gaussian).
    scale_errors_by_birge : bool, default True
        If True, scales formal errors by the Birge Ratio.

    Returns
    -------
    Dict with the same keys as robust_regression, plus:
        - n_iter: number of IRLS iterations performed
        - huber_weights: final Huber weight vector
        - n_downweighted: number of observations with weight < 1.0
    """
    y = np.asarray(y, dtype=float)
    X = np.asarray(X, dtype=float)
    n, k = X.shape

    if n <= k:
        return {
            'coefficients': np.full(k, np.nan),
            'errors': np.full(k, np.nan),
            'chi2_red': np.nan,
            'birge_ratio': np.nan,
            'condition_number': np.nan,
            'n_iter': 0,
            'huber_weights': np.ones(n),
            'n_downweighted': 0,
        }

    # Start with prior weights (or uniform)
    if weights is None:
        prior_w = np.ones(n)
    else:
        prior_w = np.asarray(weights, dtype=float)

    # Initial unweighted QR fit
    current_w = prior_w.copy()
    beta_prev = robust_regression(y, X, weights=current_w, scale_errors_by_birge=False)['coefficients']

    for iteration in range(max_iter):
        # Compute residuals from current fit
        with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
            resid = y - X @ beta_prev
        # Robust scale estimate: MAD × 1.4826
        mad = np.median(np.abs(resid - np.median(resid)))
        s = 1.4826 * mad if mad > 0 else np.std(resid)
        if s == 0:
            s = 1.0

        # Standardized residuals
        r_std = resid / s
        abs_r = np.abs(r_std)

        # Huber weights
        huber_w = np.ones(n)
        mask = abs_r > c
        huber_w[mask] = c / abs_r[mask]

        # Combined weights: prior × Huber
        combined_w = prior_w * huber_w

        # Re-fit
        fit = robust_regression(y, X, weights=combined_w, scale_errors_by_birge=False)
        beta_new = fit['coefficients']

        # Convergence check
        delta = np.linalg.norm(beta_new - beta_prev)
        beta_prev = beta_new
        current_w = combined_w

        if delta < tol:
            break

    # Final fit with requested Birge scaling on the Huber-weighted residuals
    final_fit = robust_regression(y, X, weights=current_w, scale_errors_by_birge=scale_errors_by_birge)
    n_downweighted = int(np.sum(huber_w < 1.0))

    return {
        'coefficients': final_fit['coefficients'],
        'errors': final_fit['errors'],
        'chi2_red': final_fit['chi2_red'],
        'birge_ratio': final_fit['birge_ratio'],
        'condition_number': final_fit['condition_number'],
        'n_obs': n,
        'dof': final_fit['dof'],
        'rss': final_fit['rss'],
        'mse': final_fit['mse'],
        'cov': final_fit['cov'],
        'n_iter': iteration + 1,
        'huber_weights': huber_w,
        'n_downweighted': n_downweighted,
    }


def cluster_robust_variance(X: np.ndarray, residuals: np.ndarray,
                          cluster_ids: np.ndarray,
                          small_sample_correction: bool = True) -> Dict:
    """
    Compute cluster-robust (sandwich) covariance matrix and standard errors.

    Uses the Liang-Zeger sandwich estimator with an optional finite-cluster
    correction (G/(G-1)).  Suitable for panel or grouped data where
    observations within a cluster may be correlated.

    Parameters
    ----------
    X : np.ndarray, shape (n, k)
        Design matrix (including intercept column if needed).
    residuals : np.ndarray, shape (n,)
        Residuals from the regression model.
    cluster_ids : np.ndarray, shape (n,)
        Cluster identifier for each observation.
    small_sample_correction : bool, default True
        If True, apply the CR1 finite-cluster correction
        (G/(G-1)) * ((n-1)/(n-k)) (Cameron & Miller 2015).

    Returns
    -------
    dict with keys:
        - cov_cluster: cluster-robust covariance matrix, shape (k, k)
        - se_cluster: cluster-robust standard errors, shape (k,)
        - n_clusters: number of distinct clusters
    """
    n, k = X.shape
    XtX = X.T @ X
    XtX_inv = np.linalg.pinv(XtX, rcond=1e-10, hermitian=True)

    unique_clusters = np.unique(cluster_ids)
    G = int(len(unique_clusters))

    meat = np.zeros((k, k))
    for g in unique_clusters:
        mask = cluster_ids == g
        Xg = X[mask]
        ug = residuals[mask]
        # Liang-Zeger meat: outer product of the CLUSTER SCORE SUM.
        # The within-cluster cross-products are the defining feature of
        # cluster-robust inference; omitting them (e.g. summing
        # observation-level outer products) silently reduces to a
        # heteroskedasticity-robust estimator (Issue #131).
        score_g = Xg.T @ ug
        meat += np.outer(score_g, score_g)

    cov_cluster = XtX_inv @ meat @ XtX_inv

    if small_sample_correction and G > 1:
        cov_cluster *= (G / (G - 1)) * ((n - 1) / (n - k))

    se_cluster = np.sqrt(np.diag(cov_cluster))

    return {
        'cov_cluster': cov_cluster,
        'se_cluster': se_cluster,
        'n_clusters': G
    }


def weighted_linear_regression(residuals: np.ndarray, cos_elong: np.ndarray,
                               weights: np.ndarray, logger=None) -> Dict:
    """
    Deprecated: Use linear_regression or robust_regression instead.
    Maintained for backward compatibility.
    """
    return linear_regression(residuals, cos_elong, weights)


def detect_outliers_iqr(residuals: np.ndarray, multiplier: float = 3.0) -> np.ndarray:
    """
    Detect outliers using IQR (Interquartile Range) method.

    Args:
        residuals: Array of residual values
        multiplier: IQR multiplier for outlier threshold (default 3.0)

    Returns:
        Boolean mask where True indicates outlier
    """
    q25 = np.percentile(residuals, 25)
    q75 = np.percentile(residuals, 75)
    iqr = q75 - q25
    lower_bound = q25 - multiplier * iqr
    upper_bound = q75 + multiplier * iqr

    if get_verbose_mode():
        mask = (residuals < lower_bound) | (residuals > upper_bound)
        print_status(
            f"IQR Outlier Detection: Q1={q25:.3f}, Q3={q75:.3f}, IQR={iqr:.3f}", "CALC")
        print_status(
            f"  Bounds: [{lower_bound:.3f}, {upper_bound:.3f}], Count={np.sum(mask)}", "CALC")

    return (residuals < lower_bound) | (residuals > upper_bound)


def detect_outliers_sigma(residuals: np.ndarray, sigma_threshold: float = 5.0) -> np.ndarray:
    """
    Detect outliers using Median Absolute Deviation (MAD) method with sigma threshold.
    
    Methodological Justification:
    ----------------------------
    - MAD-based outlier detection is robust against heavy-tailed distributions
    - 6σ threshold corresponds to ~1 in 500 million for Gaussian distribution
    - For 26,207 observations, expected false positives: ~0.05 (essentially zero)
    - This conservative threshold removes only extreme outliers while preserving data integrity
    - Alternative thresholds evaluated: 5σ (too aggressive), 8σ (too permissive)
    - 6σ selected as optimal balance between outlier removal and data preservation
    
    Statistical Rationale:
    ---------------------
    - Converts MAD to standard deviation: σ ≈ 1.4826 × MAD (for normal distribution)
    - Threshold = 6 × 1.4826 × MAD ≈ 8.9 × MAD
    - This removes observations beyond ~8.9 median absolute deviations
    - Equivalent to ~6 standard deviations for Gaussian data
    
    References:
    -----------
    - Leys et al. 2013, "Identifying Outliers: Do Not Use Standard Deviation"
    - Rousseeuw & Leroy 1987, "Robust Regression and Outlier Detection"
    - Hoaglin et al. 1983, "Understanding Robust and Exploratory Data Analysis"

    Args:
        residuals: Array of residual values [meters]
        sigma_threshold: Number of standard deviations for outlier threshold (default 5.0)
                        Pipeline standard: 6.0 (used in steps 002, 003, 005, 016, 024, 025, 052)

    Returns:
        Boolean mask where True indicates outlier (should be removed)
    """
    median = np.median(residuals)
    mad = np.median(np.abs(residuals - median))
    # Convert MAD to standard deviation (for normal distribution, sigma ≈ 1.4826 * MAD)
    sigma = 1.4826 * mad
    threshold = sigma_threshold * sigma

    if get_verbose_mode():
        mask = np.abs(residuals - median) > threshold
        print_status(
            f"Sigma Outlier Detection: median={median:.3f}, MAD={mad:.3f}, sigma={sigma:.3f}", "CALC")
        print_status(
            f"  Threshold={threshold:.3f} ({sigma_threshold}σ), Count={np.sum(mask)}", "CALC")

    return np.abs(residuals - median) > threshold


def detect_outliers_isolation_forest(residuals: np.ndarray, elongation: np.ndarray,
                                     contamination: float = 0.01) -> np.ndarray:
    """
    Detect outliers using Isolation Forest (requires sklearn).
    Falls back to sigma method if sklearn not available.

    Args:
        residuals: Array of residual values
        elongation: Array of elongation values (for multivariate analysis)
        contamination: Expected proportion of outliers (default 0.01)

    Returns:
        Boolean mask where True indicates outlier
    """
    try:
        from sklearn.ensemble import IsolationForest

        # Stack residuals and elongation for multivariate analysis
        X = np.column_stack([residuals, elongation])

        clf = IsolationForest(contamination=contamination,
                              random_state=TEP_CONFIG.get("RANDOM_SEED", 42), n_jobs=-1)
        outlier_pred = clf.fit_predict(X)
        return outlier_pred == -1  # -1 indicates outlier
    except ImportError:
        raise ImportError(
            "scikit-learn is required for Isolation Forest outlier detection. "
            "Install it via 'pip install scikit-learn' or choose a different "
            "methodology explicitly. Silent fallbacks are prohibited."
        )


def compute_minimum_detectable_eta(
    n_obs: int,
    residual_rms: float,
    sigma_cos_elong: float,
    confidence_level: float = 3.0,
) -> dict:
    """
    Compute the minimum detectable Nordtvedt parameter.

    For OLS of residuals y on x = cos(elongation), Pearson r and slope A satisfy
    r = A * sigma_x / sigma_y (population analogue). Sensitivity must use both
    sigma_y (residual scale) and sigma_x (predictor std).

    Args:
        n_obs: Number of observations
        residual_rms: RMS (or typical scale) of residuals in meters [sigma_y]
        sigma_cos_elong: Standard deviation of cos(elongation) over the sample [sigma_x]
        confidence_level: Confidence level in sigma (default 3.0)

    Returns:
        Dictionary with sensitivity metrics
    """
    if n_obs <= 0:
        raise ValueError(f"n_obs must be positive, got {n_obs}")
    if residual_rms <= 0:
        raise ValueError(f"residual_rms must be positive, got {residual_rms}")
    if sigma_cos_elong <= 0:
        raise ValueError(
            f"sigma_cos_elong must be positive, got {sigma_cos_elong}; "
            "pass e.g. float(np.std(cos_elong)) from the same dataset."
        )

    # Standard error of correlation coefficient (null, large-n)
    sigma_r = 1.0 / np.sqrt(n_obs)

    # Minimum detectable correlation at given confidence level
    r_min = confidence_level * sigma_r

    # A = r * sigma_y / sigma_x  =>  A_min = r_min * residual_rms / sigma_cos_elong
    A_min = r_min * residual_rms / sigma_cos_elong

    # Convert to minimum detectable eta (A = 13 * eta)
    eta_min = A_min / ETA_SCALE_FACTOR

    # Power analysis for specific eta values
    eta_test_values = [1e-4, 5e-4, 1e-3, 5e-3, 1e-2]
    power_results = {}

    for eta_test in eta_test_values:
        A_test = ETA_SCALE_FACTOR * eta_test
        r_test = A_test * sigma_cos_elong / residual_rms
        z_score = r_test / sigma_r
        # Two-tailed power at α=0.05 (Z_α/2 = 1.96)
        power = 1 - (stats.norm.cdf(Z_ALPHA_2 - z_score) -
                     stats.norm.cdf(-Z_ALPHA_2 - z_score))
        # Clamp to [0,1] to handle numerical edge cases
        power = max(0.0, min(1.0, power))
        power_results[f'eta_{eta_test:.0e}'] = {
            'eta': eta_test,
            'amplitude_m': A_test,
            'correlation_r': r_test,
            'z_score': z_score,
            'power': power
        }

    return {
        'n_observations': n_obs,
        'residual_rms_m': residual_rms,
        'sigma_cos_elong': float(sigma_cos_elong),
        'confidence_level_sigma': confidence_level,
        'sigma_r': sigma_r,
        'r_min': r_min,
        'A_min_m': A_min,
        'eta_min': eta_min,
        'power_analysis': power_results
    }


def compute_sensitivity_by_sample_size(
    residual_rms: float,
    sigma_cos_elong: float,
    eta_target: float = 1e-4,
    sample_sizes: list = None,
) -> dict:
    """
    Compute required sample size to detect a given eta with 95% power.

    Args:
        residual_rms: RMS of residuals in meters [sigma_y]
        sigma_cos_elong: Std. dev. of cos(elongation) [sigma_x]
        eta_target: Target Nordtvedt parameter to detect
        sample_sizes: List of sample sizes to test (default: log-spaced from 100 to 100000)

    Returns:
        Dictionary with sensitivity vs sample size
    """
    if residual_rms <= 0:
        raise ValueError(f"residual_rms must be positive, got {residual_rms}")
    if sigma_cos_elong <= 0:
        raise ValueError(f"sigma_cos_elong must be positive, got {sigma_cos_elong}")
    if eta_target <= 0:
        raise ValueError(f"eta_target must be positive, got {eta_target}")

    if sample_sizes is None:
        sample_sizes = np.logspace(2, 5, 20).astype(int)

    results = {}

    for n in sample_sizes:
        sigma_r = 1.0 / np.sqrt(n)
        A_target = ETA_SCALE_FACTOR * eta_target
        r_target = A_target * sigma_cos_elong / residual_rms
        z_score = r_target / sigma_r
        # Two-tailed power at α=0.05 (Z_α/2 = 1.96)
        power = 1 - (stats.norm.cdf(Z_ALPHA_2 - z_score) -
                     stats.norm.cdf(-Z_ALPHA_2 - z_score))
        # Clamp to [0,1] to handle numerical edge cases
        power = max(0.0, min(1.0, power))

        results[int(n)] = {
            'n': int(n),
            'sigma_r': sigma_r,
            'z_score': z_score,
            'power': power
        }

    # Find minimum sample size for 95% power
    n_for_95_power = None
    for n in sorted(results.keys()):
        if results[n]['power'] >= 0.95:
            n_for_95_power = n
            break

    return {
        'eta_target': eta_target,
        'residual_rms_m': residual_rms,
        'sigma_cos_elong': float(sigma_cos_elong),
        'sensitivity_by_n': results,
        'n_for_95_percent_power': n_for_95_power
    }


def compute_sensitivity_by_precision(
    n_obs: int,
    sigma_cos_elong: float,
    eta_target: float = 1e-4,
    rms_values: list = None,
) -> dict:
    """
    Compute required precision to detect a given eta with 95% power.

    Args:
        n_obs: Number of observations
        sigma_cos_elong: Std. dev. of cos(elongation) [sigma_x]
        eta_target: Target Nordtvedt parameter to detect
        rms_values: List of RMS values to test in meters (default: 0.01 to 0.5 m)

    Returns:
        Dictionary with sensitivity vs precision
    """
    if n_obs <= 0:
        raise ValueError(f"n_obs must be positive, got {n_obs}")
    if sigma_cos_elong <= 0:
        raise ValueError(f"sigma_cos_elong must be positive, got {sigma_cos_elong}")
    if eta_target <= 0:
        raise ValueError(f"eta_target must be positive, got {eta_target}")

    if rms_values is None:
        rms_values = np.linspace(0.01, 0.5, 20)

    results = {}

    for rms in rms_values:
        sigma_r = 1.0 / np.sqrt(n_obs)
        A_target = ETA_SCALE_FACTOR * eta_target
        r_target = A_target * sigma_cos_elong / rms
        z_score = r_target / sigma_r
        # Two-tailed power at α=0.05 (Z_α/2 = 1.96)
        power = 1 - (stats.norm.cdf(Z_ALPHA_2 - z_score) -
                     stats.norm.cdf(-Z_ALPHA_2 - z_score))
        # Clamp to [0,1] to handle numerical edge cases
        power = max(0.0, min(1.0, power))

        results[float(rms)] = {
            'rms_m': rms,
            'sigma_r': sigma_r,
            'z_score': z_score,
            'power': power
        }

    # Find maximum RMS for 95% power
    rms_for_95_power = None
    for rms in sorted(results.keys(), reverse=True):
        if results[rms]['power'] >= 0.95:
            rms_for_95_power = rms
            break

    return {
        'eta_target': eta_target,
        'n_observations': n_obs,
        'sigma_cos_elong': float(sigma_cos_elong),
        'sensitivity_by_rms': results,
        'rms_for_95_percent_power_m': rms_for_95_power
    }


def fishers_combined_probability(p_values: np.ndarray) -> Dict:
    """
    Fisher's combined probability test for aggregating independent p-values.

    Fisher's method combines p-values from multiple independent statistical
    tests into a single test statistic. This is useful for meta-analysis when
    combining results from different stations or analysis methods.

    The test statistic X² = -2 Σ ln(p_i) follows a chi-squared distribution
    with 2k degrees of freedom, where k is the number of tests.

    Args:
        p_values: Array of p-values from independent tests (must be in (0, 1])

    Returns:
        Dictionary with:
        - combined_chi2: Fisher's combined test statistic
        - df: Degrees of freedom (2 * number of p-values)
        - combined_p: Combined p-value
        - n_tests: Number of tests combined
        - method: 'Fisher's combined probability test'

    References:
        Fisher RA (1948) Combining independent tests of significance.
        American Statistician 2:30.
    """
    p_values = np.asarray(p_values, dtype=float)
    n_tests = len(p_values)

    if n_tests == 0:
        return {
            'combined_chi2': np.nan,
            'df': 0,
            'combined_p': np.nan,
            'n_tests': 0,
            'method': "Fisher's combined probability test"
        }

    # Check for invalid p-values
    if np.any(p_values <= 0) or np.any(p_values > 1):
        raise ValueError("p-values must be in (0, 1]")

    # Fisher's method: X² = -2 Σ ln(p_i) ~ χ²(2k)
    # Use log transform to avoid underflow
    log_p_sum = np.sum(np.log(p_values))
    chi2_stat = -2.0 * log_p_sum
    df = 2 * n_tests

    # Combined p-value from chi-squared distribution
    combined_p = 1 - stats.chi2.cdf(chi2_stat, df)

    return {
        'combined_chi2': float(chi2_stat),
        'df': int(df),
        'combined_p': float(combined_p),
        'n_tests': int(n_tests),
        'method': "Fisher's combined probability test"
    }


def steiger_z_test(r1: float, r2: float, n: int, r12: float = None) -> Dict:
    """
    Steiger's Z-test for comparing two correlated correlation coefficients.

    When comparing correlations from the same sample (e.g., correlation of
    residuals with cos(D) vs correlation with some systematic variable),
    the correlations are not independent. Steiger's test accounts for this
    correlation between correlations.

    This is distinct from Fisher's Z-test for independent correlations.

    Args:
        r1: First correlation coefficient
        r2: Second correlation coefficient
        n: Sample size
        r12: Correlation between the two variables being correlated with
             the common variable (default: 0 for orthogonal predictors)

    Returns:
        Dictionary with:
        - z_stat: Steiger's Z statistic
        - p_value: Two-tailed p-value
        - r1, r2: Input correlations
        - r12: Correlation between predictors
        - n: Sample size
        - method: "Steiger's Z-test for dependent correlations"

    References:
        Steiger JH (1980) Tests for comparing elements of a correlation matrix.
        Psychological Bulletin 87:245-251.
    """
    if r12 is None:
        r12 = 0.0  # Assume orthogonal predictors if not specified

    # Fisher Z-transform
    z1 = 0.5 * np.log((1 + r1) / (1 - r1))
    z2 = 0.5 * np.log((1 + r2) / (1 - r2))

    # Mean correlation for covariance calculation
    r_mean = (r1 + r2) / 2.0

    # Covariance between correlations (Steiger 1980, Eq. 6)
    # cov(r1, r2) = [(r12 * (1 - r1^2 - r2^2 - r12^2)/2 + r1*r2*(1-r1^2-r2^2-r12^2)/2
    #                + r1*r2*r12^2] / (1 - r_mean^2)^2
    # Simplified form assuming orthogonal predictors (r12 = 0):
    # cov(r1, r2) = r1 * r2 * (1 - r1^2 - r2^2) / (2 * (1 - r_mean^2)^2)

    if abs(r_mean) >= 1.0:
        # Degenerate case
        return {
            'z_stat': np.nan,
            'p_value': np.nan,
            'r1': r1,
            'r2': r2,
            'r12': r12,
            'n': n,
            'method': "Steiger's Z-test for dependent correlations (degenerate)"
        }

    # Variance of Fisher z then delta-method to r: Var(r) ≈ (1-r^2)^2 / (n-3)
    denom = max(n - 3, 1)
    var_r1 = (1 - r1**2) ** 2 / denom
    var_r2 = (1 - r2**2) ** 2 / denom

    # Covariance between correlations (Steiger 1980); leading scale ~ 1/n
    cov_r1_r2 = ((r12 * (1 - r1**2 - r2**2 - r12**2)) / 2.0 +
                 r1 * r2 * (1 - r1**2 - r2**2 - r12**2) / 2.0 +
                 r1 * r2 * r12**2) / (1 - r_mean**2)**2 / n

    # Standard error of difference
    se_diff = np.sqrt(var_r1 + var_r2 - 2 * cov_r1_r2)

    if se_diff == 0:
        return {
            'z_stat': np.nan,
            'p_value': np.nan,
            'r1': r1,
            'r2': r2,
            'r12': r12,
            'n': n,
            'method': "Steiger's Z-test for dependent correlations (zero SE)"
        }

    # Z-statistic
    z_stat = (z1 - z2) / se_diff

    # Two-tailed p-value
    p_value = 2 * (1 - stats.norm.cdf(abs(z_stat)))

    return {
        'z_stat': float(z_stat),
        'p_value': float(p_value),
        'r1': r1,
        'r2': r2,
        'r12': r12,
        'n': n,
        'se_diff': float(se_diff),
        'method': "Steiger's Z-test for dependent correlations"
    }


def wild_cluster_bootstrap(
    y: np.ndarray,
    X: np.ndarray,
    cluster_ids: np.ndarray,
    n_bootstrap: int = 10000,
    weight_scheme: str = "webb",
    seed: int = 42,
    target_idx: int = 0,
    scale_factor: float = 1.0,
) -> dict:
    """
    Wild cluster bootstrap for small-G inference (Cameron, Gelbach & Miller 2008).

    Designed specifically for situations with few clusters (G ≈ 5–20) where
    analytical cluster-robust standard errors are unreliable even with
    finite-cluster corrections.

    Algorithm:
    1. Fit OLS on original data, obtain β_hat and residuals u_hat.
    2. For each bootstrap draw b = 1..B:
       a. Draw cluster-level weights w_g from a mean-zero, unit-variance
          distribution (Rademacher or Webb 6-point).
       b. Form wild residuals: u*_i = w_g(i) · u_hat_i.
       c. Compute y* = X β_hat + u*.
       d. Refit OLS on (y*, X) and record β*_target.
    3. Build percentile confidence intervals and a two-tailed p-value for
       H0: β_target = 0 using the symmetric bootstrap t-statistic.

    Parameters
    ----------
    y : np.ndarray, shape (n,)
        Response vector.
    X : np.ndarray, shape (n, k)
        Design matrix.
    cluster_ids : np.ndarray, shape (n,)
        Cluster identifier for each observation.
    n_bootstrap : int, default 10000
        Number of bootstrap draws.
    weight_scheme : {"rademacher", "webb"}, default "webb"
        Rademacher: w_g ∈ {-1, +1} with probability 1/2 each.
        Webb: 6-point distribution {-√3, -1, -1/√3, 1/√3, 1, +√3}
        with probability 1/6 each.  Webb is recommended for very small G
        (G < 10) because it provides better higher-moment approximation
        (Cameron & Miller 2015).
    seed : int, default 42
        Random seed for reproducibility.
    target_idx : int, default 0
        Index of the coefficient of interest in β.
    scale_factor : float, default 1.0
        Optional scaling applied to the bootstrapped coefficient (e.g.
        ETA_SCALE_FACTOR for converting slope to η).

    Returns
    -------
    dict with keys:
        - beta_hat: original coefficient
        - se_bootstrap: bootstrap standard error
        - ci_lower_95, ci_upper_95: 95% percentile CI
        - ci_lower_99, ci_upper_99: 99% percentile CI
        - p_value_two_tailed: symmetric bootstrap p-value
        - snr_bootstrap: |beta_hat| / se_bootstrap
        - n_clusters: number of clusters
        - n_bootstrap: draws performed
        - weight_scheme: scheme used
        - beta_bootstrap: array of all B bootstrap draws (for diagnostics)
    """
    rng = np.random.default_rng(seed)
    n, k = X.shape
    unique_clusters = np.unique(cluster_ids)
    G = int(len(unique_clusters))

    # Step 1: OLS on original data
    reg = robust_regression(y, X, weights=None, scale_errors_by_birge=False)
    beta_hat = reg["coefficients"]
    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
        u_hat = y - X @ beta_hat

    # Weight distributions
    if weight_scheme == "rademacher":
        weight_values = np.array([-1.0, 1.0])
        weight_probs = np.array([0.5, 0.5])
    elif weight_scheme == "webb":
        # Canonical Webb 6-point distribution (Webb 2014; Cameron & Miller
        # 2015): values +/-sqrt(3/2), +/-1, +/-sqrt(1/2) with probability
        # 1/6 each, giving E[w]=0 and E[w^2]=1 exactly. The previously used
        # {±sqrt(3), ±1, ±1/sqrt(3)} had E[w^2]=13/9, inflating bootstrap
        # standard errors by ~20% (Issue #131).
        sqrt32 = np.sqrt(1.5)
        sqrt12 = np.sqrt(0.5)
        weight_values = np.array([-sqrt32, -1.0, -sqrt12,
                                   sqrt12, 1.0, sqrt32])
        weight_probs = np.full(6, 1.0 / 6.0)
    else:
        raise ValueError(f"weight_scheme must be 'rademacher' or 'webb', got {weight_scheme}")

    # Pre-compute cluster masks for speed
    cluster_masks = {g: (cluster_ids == g) for g in unique_clusters}

    # Exact enumeration for small G (Issue #131). For a linear fixed-design
    # fit, the wild-bootstrap refit is LINEAR in the cluster weights:
    #   beta*(w) = beta_hat + sum_g w_g * (X'X)^-1 X_g' u_g
    # so the full bootstrap distribution can be enumerated exactly when
    # len(weight_values)**G is manageable (6^5 = 7,776 for Webb/G=5).
    n_weight_values = len(weight_values)
    n_combinations = n_weight_values ** G
    use_exact = n_combinations <= max(4 * n_bootstrap, 65536)
    enumeration_size = None

    if use_exact:
        import itertools
        enumeration_size = int(n_combinations)
        XtX_inv = np.linalg.pinv(X.T @ X, rcond=1e-10, hermitian=True)
        A = np.empty((G, k), dtype=float)
        for gi, g in enumerate(unique_clusters):
            mask = cluster_masks[g]
            A[gi] = XtX_inv @ (X[mask].T @ u_hat[mask])
        Atarget = A[:, target_idx]
        beta_hat_target0 = float(beta_hat[target_idx])
        # Vectorised enumeration in blocks of full weight-space layers
        grid = np.array(list(itertools.product(weight_values, repeat=G)))
        beta_boot = beta_hat_target0 + np.sum(grid * Atarget, axis=1)
    else:
        beta_boot = np.empty(n_bootstrap, dtype=float)

        for b in range(n_bootstrap):
            # Draw cluster weights
            w = rng.choice(weight_values, size=G, p=weight_probs)
            w_map = {g: w_i for g, w_i in zip(unique_clusters, w)}

            # Form wild residuals
            u_star = np.empty(n, dtype=float)
            for g in unique_clusters:
                mask = cluster_masks[g]
                u_star[mask] = w_map[g] * u_hat[mask]

            # Compute y*
            with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
                y_star = X @ beta_hat + u_star

            # Refit OLS
            reg_b = robust_regression(y_star, X, weights=None, scale_errors_by_birge=False)
            beta_boot[b] = reg_b["coefficients"][target_idx]

    beta_hat_target = beta_hat[target_idx]
    se_boot = float(np.std(beta_boot, ddof=1))
    mean_boot = float(np.mean(beta_boot))

    # Percentile CIs
    ci95_lo = float(np.percentile(beta_boot, 2.5))
    ci95_hi = float(np.percentile(beta_boot, 97.5))
    ci99_lo = float(np.percentile(beta_boot, 0.5))
    ci99_hi = float(np.percentile(beta_boot, 99.5))

    # Symmetric two-tailed p-value under H0: center bootstrap at zero
    # (unrestricted wild bootstrap distribution is centered at beta_hat).
    # Never report a literal p = 0.0: with exact enumeration the resolution
    # bound is 1/n_combinations; with Monte Carlo use the plus-one correction.
    centered = beta_boot - beta_hat_target
    n_exceed = int(np.sum(np.abs(centered) >= abs(beta_hat_target)))
    if use_exact:
        p_two = n_exceed / enumeration_size
        p_upper_bound = 1.0 / enumeration_size if n_exceed == 0 else None
        # Report the enumeration-resolution upper bound when exceedances are
        # zero, so the field is never a spurious literal 0.0 and stays
        # numeric for downstream consumers.
        p_two_reported = p_two if n_exceed > 0 else p_upper_bound
    else:
        p_two = (n_exceed + 1.0) / (n_bootstrap + 1.0)
        p_two_reported = p_two
        p_upper_bound = None

    # Scale to user unit (e.g. η)
    beta_scaled = float(beta_hat_target / scale_factor)
    se_scaled = float(se_boot / scale_factor)

    return {
        "beta_hat": float(beta_hat_target),
        "se_bootstrap": se_boot,
        "ci_95_lower": ci95_lo,
        "ci_95_upper": ci95_hi,
        "ci_99_lower": ci99_lo,
        "ci_99_upper": ci99_hi,
        "p_value_two_tailed": p_two_reported,
        "p_value_two_tailed_raw": p_two,
        "p_value_note": (
            f"exact enumeration: zero exceedances among {enumeration_size:,} "
            f"combinations; reported value is the resolution upper bound "
            f"p < {p_upper_bound:.3e}"
            if p_upper_bound is not None else
            ("exact enumeration over all weight combinations" if use_exact
             else "Monte Carlo with plus-one correction")
        ),
        "n_exceedances": n_exceed,
        "p_upper_bound_zero_exceedance": p_upper_bound,
        "exact_enumeration": bool(use_exact),
        "enumeration_size": enumeration_size,
        "snr_bootstrap": float(abs(beta_hat_target) / max(se_boot, 1e-20)),
        "n_clusters": G,
        "n_bootstrap": n_bootstrap if not use_exact else enumeration_size,
        "weight_scheme": weight_scheme,
        "beta_bootstrap": beta_boot.tolist(),
        "scaled": {
            "beta": beta_scaled,
            "se": se_scaled,
            "snr": float(abs(beta_scaled) / max(se_scaled, 1e-20)),
            "ci_95_lower": float(ci95_lo / scale_factor),
            "ci_95_upper": float(ci95_hi / scale_factor),
            "ci_99_lower": float(ci99_lo / scale_factor),
            "ci_99_upper": float(ci99_hi / scale_factor),
        },
    }


def wild_cluster_bootstrap_fixed_design(
    y: np.ndarray,
    X: np.ndarray,
    cluster_ids: np.ndarray,
    observation_weights: np.ndarray = None,
    n_bootstrap: int = 10000,
    weight_scheme: str = "webb",
    seed: int = 42,
    target_idx: int = 0,
    scale_factor: float = 1.0,
) -> dict:
    """Vectorised wild cluster bootstrap for a fixed weighted linear design.

    For fixed X and fixed observation weights, the target coefficient is linear
    in y.  Each wild bootstrap refit can therefore be evaluated exactly as
    beta* = beta_hat + sum_g w_g^(b) C_g, where C_g is the cluster score
    contribution.  This avoids 10,000 QR factorisations while implementing the
    same estimand as the brute-force wild cluster bootstrap.
    """
    y = np.asarray(y, dtype=float)
    X = np.asarray(X, dtype=float)
    cluster_ids = np.asarray(cluster_ids)
    n, k = X.shape
    if observation_weights is None:
        weights = np.ones(n, dtype=float)
    else:
        weights = np.asarray(observation_weights, dtype=float).copy()
        if weights.shape != (n,) or not np.all(np.isfinite(weights)) or np.any(weights <= 0):
            raise ValueError("observation_weights must contain one positive finite value per observation")
        weights /= np.mean(weights)

    reg = robust_regression(y, X, weights=weights, scale_errors_by_birge=False)
    beta_hat = reg["coefficients"]
    if not np.all(np.isfinite(beta_hat)):
        raise ValueError("Reference weighted fit did not converge")
    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
        resid = y - X @ beta_hat

    sqrt_w = np.sqrt(weights)
    Xw = X * sqrt_w[:, None]
    xtx = Xw.T @ Xw
    e = np.zeros(k, dtype=float)
    e[target_idx] = 1.0
    z = np.linalg.solve(xtx, e)
    leverage_score = weights * np.einsum("ij,j->i", X, z, optimize=False)

    clusters = np.unique(cluster_ids)
    G = len(clusters)
    score = np.array([
        float(np.sum(leverage_score[cluster_ids == g] * resid[cluster_ids == g]))
        for g in clusters
    ])

    rng = np.random.default_rng(seed)
    if weight_scheme == "rademacher":
        values = np.array([-1.0, 1.0])
    elif weight_scheme == "webb":
        # Canonical Webb 6-point distribution: E[w]=0, E[w^2]=1 exactly
        # (Issue #131). The old {±sqrt(3), ±1, ±1/sqrt(3)} had E[w^2]=13/9.
        r32, r12 = np.sqrt(1.5), np.sqrt(0.5)
        values = np.array([-r32, -1.0, -r12, r12, 1.0, r32])
    else:
        raise ValueError("weight_scheme must be 'rademacher' or 'webb'")

    # Exact enumeration for small G (Issue #131): the linear form makes the
    # full bootstrap distribution enumerable when len(values)**G is small.
    n_combinations = len(values) ** G
    use_exact = n_combinations <= max(4 * n_bootstrap, 65536)
    enumeration_size = None
    if use_exact:
        import itertools
        enumeration_size = int(n_combinations)
        grid = np.array(list(itertools.product(values, repeat=G)))
        beta_boot = beta_hat[target_idx] + np.sum(grid * score, axis=1)
    else:
        draws = rng.choice(values, size=(int(n_bootstrap), G), replace=True)
        beta_boot = beta_hat[target_idx] + np.einsum("ij,j->i", draws, score, optimize=False)

    beta0 = float(beta_hat[target_idx])
    se = float(np.std(beta_boot, ddof=1))
    ci95 = np.percentile(beta_boot, [2.5, 97.5])
    ci99 = np.percentile(beta_boot, [0.5, 99.5])
    centered = beta_boot - beta0
    n_exceed = int(np.sum(np.abs(centered) >= abs(beta0)))
    if use_exact:
        p_two = n_exceed / enumeration_size
        p_upper_bound = 1.0 / enumeration_size if n_exceed == 0 else None
        p_two_reported = p_two if n_exceed > 0 else p_upper_bound
    else:
        p_two = (n_exceed + 1.0) / (int(n_bootstrap) + 1.0)
        p_two_reported = p_two
        p_upper_bound = None

    return {
        "beta_hat": beta0,
        "se_bootstrap": se,
        "ci_95_lower": float(ci95[0]),
        "ci_95_upper": float(ci95[1]),
        "ci_99_lower": float(ci99[0]),
        "ci_99_upper": float(ci99[1]),
        "p_value_two_tailed": p_two_reported,
        "p_value_two_tailed_raw": p_two,
        "p_value_note": (
            f"exact enumeration: zero exceedances among {enumeration_size:,} "
            f"combinations; reported value is the resolution upper bound "
            f"p < {p_upper_bound:.3e}"
            if p_upper_bound is not None else
            ("exact enumeration over all weight combinations" if use_exact
             else "Monte Carlo with plus-one correction")
        ),
        "n_exceedances": n_exceed,
        "p_upper_bound_zero_exceedance": p_upper_bound,
        "exact_enumeration": bool(use_exact),
        "enumeration_size": enumeration_size,
        "snr_bootstrap": float(abs(beta0) / max(se, 1e-20)),
        "n_clusters": int(G),
        "n_bootstrap": int(n_bootstrap) if not use_exact else enumeration_size,
        "weight_scheme": weight_scheme,
        "cluster_score_contributions": {str(g): float(v) for g, v in zip(clusters, score)},
        "beta_bootstrap": beta_boot.tolist(),
        "scaled": {
            "beta": float(beta0 / scale_factor),
            "se": float(se / scale_factor),
            "snr": float(abs(beta0) / max(se, 1e-20)),
            "ci_95_lower": float(ci95[0] / scale_factor),
            "ci_95_upper": float(ci95[1] / scale_factor),
            "ci_99_lower": float(ci99[0] / scale_factor),
            "ci_99_upper": float(ci99[1] / scale_factor),
        },
    }


def wild_cluster_bootstrap_wcr_t(
    y: np.ndarray,
    X: np.ndarray,
    cluster_ids: np.ndarray,
    observation_weights: np.ndarray = None,
    n_bootstrap: int = 10000,
    weight_scheme: str = "webb",
    seed: int = 42,
    target_idx: int = 0,
    scale_factor: float = 1.0,
) -> dict:
    """Restricted-null studentized wild cluster bootstrap (WCR-t).

    Implements the Cameron, Gelbach & Miller (2008) / MacKinnon & Webb (2017)
    restricted wild cluster bootstrap-t test for H0: beta[target_idx] = 0:
      1. Estimate unrestricted OLS/WLS beta_hat and CR1 cluster-robust t_obs.
      2. Estimate restricted model under H0: beta[target_idx] = 0 to get
         restricted residuals u_tilde.
      3. For each cluster weight vector v^(b) (exact enumeration when
         len(values)^G <= max(4*n_bootstrap, 65536), else Monte Carlo),
         generate y* = X beta_tilde + v_g u_tilde_g, refit the unrestricted
         model beta* and its CR1 cluster-robust standard error SE_CR1*, and
         evaluate t* = beta*_target / SE_CR1*_target.

    Uses exact low-rank cluster score algebra (O(G k^2) per realization rather
    than O(N)) verified against brute-force refits. Under severe cluster-size
    imbalance with very small G (e.g. G=5 with one dominant cluster >70%),
    WCR-t is conservative (MacKinnon & Webb 2017), contrasting with unstudentized
    unrestricted WCU which over-rejects.
    """
    y = np.asarray(y, dtype=float)
    X = np.asarray(X, dtype=float)
    cluster_ids = np.asarray(cluster_ids)
    n, k = X.shape
    if observation_weights is None:
        weights = np.ones(n, dtype=float)
    else:
        weights = np.asarray(observation_weights, dtype=float).copy()
        if weights.shape != (n,) or not np.all(np.isfinite(weights)) or np.any(weights <= 0):
            raise ValueError("observation_weights must contain one positive finite value per observation")
        weights /= np.mean(weights)

    clusters = np.unique(cluster_ids)
    G = int(len(clusters))
    if G < 2:
        raise ValueError("wild_cluster_bootstrap_wcr_t requires at least 2 clusters")

    cr1_factor = (G / (G - 1.0)) * ((n - 1.0) / max(n - k, 1))
    sqrt_w = np.sqrt(weights)
    Xw = X * sqrt_w[:, None]
    yw = y * sqrt_w

    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
        Q = np.linalg.pinv(Xw.T @ Xw, rcond=1e-12, hermitian=True)
        beta_hat = Q @ (Xw.T @ yw)
        u_hat = y - X @ beta_hat

    q_j = Q[target_idx]
    cluster_masks = [cluster_ids == g for g in clusters]
    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
        s_obs = np.array([X[m].T @ (weights[m] * u_hat[m]) for m in cluster_masks])
        qs_obs = s_obs @ q_j
    se_cr1_obs = float(np.sqrt(cr1_factor * np.sum(qs_obs ** 2)))
    beta_obs = float(beta_hat[target_idx])
    t_obs = float(beta_obs / max(se_cr1_obs, 1e-30))

    # Restricted fit under H0: beta[target_idx] = 0
    keep_cols = [i for i in range(k) if i != target_idx]
    Xr = X[:, keep_cols]
    Xrw = Xr * sqrt_w[:, None]
    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
        beta_r = np.linalg.pinv(Xrw.T @ Xrw, rcond=1e-12, hermitian=True) @ (Xrw.T @ yw)
        u_tilde = y - Xr @ beta_r

    # Precompute cluster score vectors d_g = X_g' W_g u_tilde_g and blocks M_g = X_g' W_g X_g
    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
        d = np.array([X[m].T @ (weights[m] * u_tilde[m]) for m in cluster_masks])
        M = np.array([(X[m] * weights[m, None]).T @ X[m] for m in cluster_masks])
        dq = d @ q_j
        Mq = np.einsum("gij,i->gj", M, q_j)

    if weight_scheme == "rademacher":
        values = np.array([-1.0, 1.0])
    elif weight_scheme == "webb":
        r32, r12 = np.sqrt(1.5), np.sqrt(0.5)
        values = np.array([-r32, -1.0, -r12, r12, 1.0, r32])
    else:
        raise ValueError(f"weight_scheme must be 'rademacher' or 'webb', got {weight_scheme}")

    n_combinations = len(values) ** G
    use_exact = n_combinations <= max(4 * int(n_bootstrap), 65536)
    enumeration_size = int(n_combinations) if use_exact else None
    if use_exact:
        import itertools
        grid = np.array(list(itertools.product(values, repeat=G)), dtype=float)
    else:
        rng = np.random.default_rng(seed)
        grid = rng.choice(values, size=(int(n_bootstrap), G), replace=True)

    B = len(grid)
    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
        db = (grid @ d) @ Q.T
        beta_j_star = db[:, target_idx]
        qs_star = grid * dq[None, :] - db @ Mq.T
    se_star = np.sqrt(cr1_factor * np.sum(qs_star ** 2, axis=1))
    valid = se_star > 1e-30
    t_star = np.zeros(B, dtype=float)
    t_star[valid] = beta_j_star[valid] / se_star[valid]

    # Count two-tailed exceedances |t*| >= |t_obs| with relative tie tolerance
    tol = 1e-10 * max(abs(t_obs), 1.0)
    abs_t_star = np.abs(t_star)
    n_exceed_ge = int(np.sum(abs_t_star >= abs(t_obs) - tol))
    n_exceed_gt = int(np.sum(abs_t_star > abs(t_obs) + tol))
    if use_exact:
        p_two = n_exceed_ge / enumeration_size
        p_two_strict = n_exceed_gt / enumeration_size
    else:
        p_two = (n_exceed_ge + 1.0) / (B + 1.0)
        p_two_strict = (n_exceed_gt + 1.0) / (B + 1.0)

    total_w = float(np.sum(weights))
    weight_shares = {str(g): float(np.sum(weights[m]) / total_w) for g, m in zip(clusters, cluster_masks)}
    obs_shares = {str(g): float(np.mean(m)) for g, m in zip(clusters, cluster_masks)}

    return {
        "method": "WCR-t (restricted-null studentized wild cluster bootstrap)",
        "weight_scheme": weight_scheme,
        "exact_enumeration": bool(use_exact),
        "enumeration_size": enumeration_size,
        "n_bootstrap": int(B),
        "n_clusters": G,
        "beta_hat": beta_obs,
        "se_cr1": se_cr1_obs,
        "t_obs_cr1": t_obs,
        "p_value_two_tailed": float(p_two),
        "p_value_two_tailed_strict_gt": float(p_two_strict),
        "n_exceedances_ge": n_exceed_ge,
        "n_exceedances_gt": n_exceed_gt,
        "q95_abs_t_star": float(np.percentile(abs_t_star, 95)),
        "q99_abs_t_star": float(np.percentile(abs_t_star, 99)),
        "cluster_observation_shares": obs_shares,
        "cluster_weight_shares": weight_shares,
        "max_cluster_weight_share": float(max(weight_shares.values())),
        "scaled": {
            "beta": float(beta_obs / scale_factor),
            "se_cr1": float(se_cr1_obs / scale_factor),
            "t_obs_cr1": t_obs,
        },
    }


def block_bootstrap_station_era(
    y: np.ndarray,
    X: np.ndarray,
    cluster_ids: np.ndarray,
    era_ids: np.ndarray,
    n_bootstrap: int = 5000,
    seed: int = 42,
    target_idx: int = 0,
    scale_factor: float = 1.0,
) -> dict:
    """
    Station-era block bootstrap: resample blocks defined by station×era
    combinations with replacement.

    This increases the effective number of clusters beyond the raw station
    count, reducing the small-G vulnerability of pure station clustering.
    """
    rng = np.random.default_rng(seed)
    n = len(y)

    # Form station-era block labels
    block_labels = np.array([f"{c}_{e}" for c, e in zip(cluster_ids, era_ids)])
    unique_blocks = np.unique(block_labels)
    B = int(len(unique_blocks))

    # Pre-compute block indices
    block_idx = {b: np.where(block_labels == b)[0] for b in unique_blocks}

    beta_boot = np.empty(n_bootstrap, dtype=float)

    for b in range(n_bootstrap):
        drawn_blocks = rng.choice(unique_blocks, size=B, replace=True)
        boot_idx = np.concatenate([block_idx[block] for block in drawn_blocks])
        reg_b = robust_regression(y[boot_idx], X[boot_idx], weights=None,
                                   scale_errors_by_birge=False)
        beta_boot[b] = reg_b["coefficients"][target_idx]

    beta_hat = robust_regression(y, X, weights=None, scale_errors_by_birge=False)["coefficients"][target_idx]
    se_boot = float(np.std(beta_boot, ddof=1))
    # Center bootstrap at H0 for p-value
    centered = beta_boot - beta_hat
    p_two = float(np.mean(np.abs(centered) >= abs(beta_hat)))

    return {
        "beta_hat": float(beta_hat),
        "se_bootstrap": se_boot,
        "ci_95_lower": float(np.percentile(beta_boot, 2.5)),
        "ci_95_upper": float(np.percentile(beta_boot, 97.5)),
        "p_value_two_tailed": p_two,
        "snr_bootstrap": float(abs(beta_hat) / max(se_boot, 1e-20)),
        "n_blocks": B,
        "n_bootstrap": n_bootstrap,
        "scaled": {
            "beta": float(beta_hat / scale_factor),
            "se": float(se_boot / scale_factor),
            "snr": float(abs(beta_hat / scale_factor) / max(se_boot / scale_factor, 1e-20)),
            "ci_95_lower": float(np.percentile(beta_boot, 2.5) / scale_factor),
            "ci_95_upper": float(np.percentile(beta_boot, 97.5) / scale_factor),
        },
    }


def require_step003_eta_ols(payload: dict) -> float:
    """Return finite eta_ols from step_003_statistical_analysis.json (strict)."""
    if "eta_ols" not in payload:
        raise KeyError(
            "step_003_statistical_analysis.json missing required key 'eta_ols'"
        )
    v = payload["eta_ols"]
    if v is None:
        raise ValueError("eta_ols is null")
    out = float(v)
    if not np.isfinite(out):
        raise ValueError("eta_ols must be finite")
    return out


def require_step003_eta_ols_error(payload: dict) -> float:
    """Return positive finite eta_ols_error from step_003 output (strict)."""
    if "eta_ols_error" not in payload:
        raise KeyError(
            "step_003_statistical_analysis.json missing required key 'eta_ols_error'"
        )
    v = payload["eta_ols_error"]
    if v is None:
        raise ValueError("eta_ols_error is null")
    out = float(v)
    if not np.isfinite(out) or out <= 0:
        raise ValueError("eta_ols_error must be finite and positive")
    return out
