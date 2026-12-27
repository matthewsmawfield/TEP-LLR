"""Regression tests for Issue #131: Liang-Zeger cluster meat, canonical Webb
weights, and exact small-G enumeration in the wild cluster bootstrap."""
import sys
from pathlib import Path

import numpy as np
import pytest

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from scripts.utils.statistical_utils import (
    cluster_robust_variance,
    wild_cluster_bootstrap,
    wild_cluster_bootstrap_wcr_t,
)


def _two_cluster_data(seed=0, n_per=200, rho_within=0.9):
    """Two clusters with strong positive within-cluster residual correlation.

    The design has an intercept and one regressor; noise is a shared cluster
    shift (rho_within of variance) plus idiosyncratic noise. The correct
    cluster meat must be much larger than the observation-level (old) meat.
    """
    rng = np.random.default_rng(seed)
    n = 2 * n_per
    x = rng.normal(size=n)
    X = np.column_stack([x, np.ones(n)])
    cluster = np.repeat([0, 1], n_per)
    shift = np.array([3.0, -3.0])[cluster] * np.sqrt(rho_within)
    u = shift + rng.normal(scale=np.sqrt(1 - rho_within), size=n)
    beta = np.array([0.5, 0.1])
    y = X @ beta + u
    resid = y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
    return X, resid, cluster


def test_cluster_meat_includes_within_cluster_cross_products():
    X, resid, cluster = _two_cluster_data()
    cr = cluster_robust_variance(X, resid, cluster, small_sample_correction=False)
    se_correct = cr["se_cluster"]

    # Old (defective) observation-level meat for comparison
    n, k = X.shape
    XtX_inv = np.linalg.pinv(X.T @ X, rcond=1e-10, hermitian=True)
    meat_old = np.zeros((k, k))
    for g in np.unique(cluster):
        m = cluster == g
        Xg_ug = X[m] * resid[m, np.newaxis]
        meat_old += Xg_ug.T @ Xg_ug
    se_old = np.sqrt(np.diag(XtX_inv @ meat_old @ XtX_inv))

    # With strong positive within-cluster correlation the correct meat is
    # dominated by the cross-products for the cluster-level (intercept)
    # coefficient, so its correct SE must exceed the old observation-level
    # SE by a wide margin. (The slope regressor varies within clusters, so
    # its cluster-robust SE is legitimately different — cluster-robust is
    # not uniformly larger than HC0; it is larger precisely for
    # cluster-correlated score components.)
    assert se_correct[1] > 5.0 * se_old[1]

    # And the correct meat equals the explicit cluster-sum form
    meat_new = np.zeros((k, k))
    for g in np.unique(cluster):
        m = cluster == g
        s = X[m].T @ resid[m]
        meat_new += np.outer(s, s)
    np.testing.assert_allclose(
        XtX_inv @ meat_new @ XtX_inv, cr["cov_cluster"], rtol=1e-10)


def test_cr1_correction_factor():
    X, resid, cluster = _two_cluster_data()
    n, k = X.shape
    G = 2
    cr0 = cluster_robust_variance(X, resid, cluster, small_sample_correction=False)
    cr1 = cluster_robust_variance(X, resid, cluster, small_sample_correction=True)
    factor = (G / (G - 1)) * ((n - 1) / (n - k))
    np.testing.assert_allclose(cr1["cov_cluster"], cr0["cov_cluster"] * factor,
                               rtol=1e-12)


def test_webb_weights_have_unit_second_moment():
    sqrt32, sqrt12 = np.sqrt(1.5), np.sqrt(0.5)
    w = np.array([-sqrt32, -1.0, -sqrt12, sqrt12, 1.0, sqrt32])
    assert abs(w.mean()) < 1e-15
    assert abs(np.mean(w**2) - 1.0) < 1e-15


def test_exact_enumeration_matches_explicit_refits():
    """Enumerated linear-form beta values must match explicit OLS refits."""
    rng = np.random.default_rng(3)
    G, n_per = 5, 60
    n = G * n_per
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    X = np.column_stack([x1, x2, np.ones(n)])
    cluster = np.repeat(np.arange(G), n_per)
    beta = np.array([0.3, -0.2, 0.05])
    u = np.repeat(rng.normal(size=G), n_per) + 0.3 * rng.normal(size=n)
    y = X @ beta + u

    out = wild_cluster_bootstrap(y, X, cluster, n_bootstrap=500,
                                 weight_scheme="webb", seed=1, target_idx=0)
    assert out["exact_enumeration"] is True
    assert out["enumeration_size"] == 6 ** G

    # Recompute a sample of explicit refits and compare
    sqrt32, sqrt12 = np.sqrt(1.5), np.sqrt(0.5)
    wvals = np.array([-sqrt32, -1.0, -sqrt12, sqrt12, 1.0, sqrt32])
    beta_hat = np.linalg.lstsq(X, y, rcond=None)[0]
    u_hat = y - X @ beta_hat
    boots = np.array(out["beta_bootstrap"])
    checked = 0
    for combo in [(0, 1, 2, 3, 4), (5, 5, 5, 5, 5), (2, 2, 2, 2, 2)]:
        w = wvals[list(combo)]
        u_star = np.repeat(w, n_per) * u_hat
        y_star = X @ beta_hat + u_star
        beta_ref = np.linalg.lstsq(X, y_star, rcond=None)[0][0]
        # find this combination in the enumeration grid (same ordering:
        # itertools.product over weight_values with repeat=G)
        import itertools
        grid_index = None
        for idx, c in enumerate(itertools.product(range(6), repeat=G)):
            if tuple(c) == combo:
                grid_index = idx
                break
        assert abs(boots[grid_index] - beta_ref) < 1e-10
        checked += 1
    assert checked == 3


def test_p_value_never_literal_zero():
    rng = np.random.default_rng(11)
    G, n_per = 5, 80
    n = G * n_per
    X = np.column_stack([rng.normal(size=n), np.ones(n)])
    cluster = np.repeat(np.arange(G), n_per)
    # strong signal so exceedances are zero
    u = np.repeat(0.1 * rng.normal(size=G), n_per) + 0.05 * rng.normal(size=n)
    y = X @ np.array([2.0, 0.0]) + u
    out = wild_cluster_bootstrap(y, X, cluster, n_bootstrap=500,
                                 weight_scheme="webb", seed=2, target_idx=0)
    assert out["p_value_two_tailed"] > 0.0
    assert out["n_exceedances"] == 0
    assert abs(out["p_value_two_tailed"] - 1.0 / out["enumeration_size"]) < 1e-18


def test_wcr_t_matches_bruteforce_and_uniform_weight_identity():
    """Restricted-null studentized WCR-t matches brute-force OLS/WLS refits."""
    import itertools

    rng = np.random.default_rng(7)
    G, n_per = 5, 50
    n = G * n_per
    X = np.column_stack([rng.normal(size=n), rng.normal(size=n), np.ones(n)])
    cluster = np.repeat(np.arange(G), n_per)
    w_obs = rng.uniform(0.5, 2.5, size=n)
    u = np.repeat(rng.normal(size=G), n_per) + 0.5 * rng.normal(size=n)
    y = X @ np.array([0.8, -0.3, 0.2]) + u

    out = wild_cluster_bootstrap_wcr_t(
        y, X, cluster, observation_weights=w_obs,
        n_bootstrap=500, weight_scheme="rademacher", seed=1, target_idx=0,
    )
    assert out["exact_enumeration"] is True
    assert out["enumeration_size"] == 2 ** G

    # Brute-force check over all 32 Rademacher realizations
    w = w_obs / np.mean(w_obs)
    k = X.shape[1]
    cr1 = (G / (G - 1.0)) * ((n - 1.0) / (n - k))
    Xw = X * np.sqrt(w)[:, None]
    Q = np.linalg.pinv(Xw.T @ Xw, hermitian=True)
    beta_hat = Q @ (X.T @ (w * y))
    u_hat = y - X @ beta_hat
    s_obs = np.array([X[cluster == g].T @ (w[cluster == g] * u_hat[cluster == g]) for g in range(G)])
    se_obs = np.sqrt(cr1 * np.sum((s_obs @ Q[0]) ** 2))
    t_obs = beta_hat[0] / se_obs
    assert abs(out["t_obs_cr1"] - t_obs) < 1e-10

    Xr = X[:, [1, 2]]
    Xrw = Xr * np.sqrt(w)[:, None]
    beta_r = np.linalg.pinv(Xrw.T @ Xrw, hermitian=True) @ (Xr.T @ (w * y))
    u_tilde = y - Xr @ beta_r

    t_stars = []
    for v in itertools.product([-1.0, 1.0], repeat=G):
        u_s = np.repeat(v, n_per) * u_tilde
        y_s = Xr @ beta_r + u_s
        b_s = Q @ (X.T @ (w * y_s))
        u_bs = y_s - X @ b_s
        s_bs = np.array([X[cluster == g].T @ (w[cluster == g] * u_bs[cluster == g]) for g in range(G)])
        se_bs = np.sqrt(cr1 * np.sum((s_bs @ Q[0]) ** 2))
        t_stars.append(b_s[0] / se_bs)
    t_stars = np.array(t_stars)
    # Uniform weight vectors (+1,...,+1) and (-1,...,-1) must satisfy |t*| = |t_obs|
    assert abs(abs(t_stars[0]) - abs(t_obs)) < 1e-10
    assert abs(abs(t_stars[-1]) - abs(t_obs)) < 1e-10
    tol = 1e-10 * max(abs(t_obs), 1.0)
    assert out["n_exceedances_ge"] == int(np.sum(np.abs(t_stars) >= abs(t_obs) - tol))
    assert out["n_exceedances_ge"] >= 2  # at least the two uniform weight vectors
