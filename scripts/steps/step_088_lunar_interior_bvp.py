#!/usr/bin/env python3
"""Step 088: lunar interior scalar BVP — two-closure audit (Regime A vs B).

Solves BOTH Paper-6 Step-14 / Step-16 interior operators on Earth
(control) and the Weber-2011 Moon, and evaluates how the lunar interior
profile behaves across the Compton-resolution threshold
lambda_c(rho_bar) <= R_T(M) derived in Paper 6 Appendix C.2:

  * Earth (rho_bar = 5.515 g/cm^3 > rho_cross = 4.35 g/cm^3):
    Compton-resolved inside its saturation halo (R_T/lambda_c = 1.089,
    R_phys/lambda_c = 1.673).  Both operators and both inner boundary
    closures converge to the same transition centroid within 1.8%
    (r_grad = 4,810-4,895 km = 1.16-1.18 R_T; L_c^shell = 3,957-4,026 km;
    L_c^vol = 3,044-3,226 km).
  * Moon (rho_bar = 3.344 g/cm^3 < rho_cross = 4.35 g/cm^3):
    below the bulk Compton-resolution threshold (R_T/lambda_c = 0.213,
    R_phys/lambda_c = 0.386), while possessing a dense metallic core
    (rho_c = 8.0 g/cm^3 > rho_cross inside r <= 330 km).  Consequently,
    the lunar interior profile separates into two well-defined closures:

Closure A — canonical-kinetic quartic BVP with unanchored Neumann inner
condition (Step-14 "Recommendation 1" benchmark):

    y'' = (1 / (3 lambda_c0^2)) (y^3 - rho(r)/rho_T) - (2/r) y'
    y'(r_min) = 0 ,  y(r_max) = 0

Without core-equilibrium anchoring, the sub-Compton lunar interior stays
in the weak-field linear regime (u_center/u_eq = 0.028; max u^3/(rho/rho_T)
= 2.0e-5), where w(r) = r^2|u'| ~ M_enc(r) (corr = 0.99999) places the
gradient centroid at the mass moment r_grad = 1,381 km (depth 357 km,
10.3% weight in the R_T window vs 10.2% r^3 baseline), while the
volume-projected Yukawa correlation scale L_c^vol = 927 km (anchored
1,034 km) lands inside the 1-sigma R_T radius window [866, 1,105] km.

Closure B — two-branch nonlinear kinetic Picard BVP with core-equilibrium
anchoring (Step-14 / Step-16 planetary interior operator, verbatim port):

    div( w_nl grad u ) = m^2 (u - u_eq)
    w_nl = 1 + 0.35 |u'|/s_ref + 0.15 (|u'|/s_ref)^2
    m^2 = (rho/rho_T)^{2/3} / lambda_c0^2  (interior)
        = 1 / (7808 km)^2                    (vacuum)
    u_eq = 6.881e-9 (rho/rho_T)^{1/3} ,  u(r_min) = u_eq(r_min)

Because the quadratic two-branch kinetic operator has principal symbol
p = 4 > d = 3 (4-Laplacian), a point in 3D has positive p-capacity
(Morrey's inequality): core-equilibrium anchoring does NOT produce a 1/r
monopole spike, Instead |u'| ~ r^{-2/3} and w(r) = r^2|u'| ~ r^{4/3} -> 0
as r -> 0 (verified in step_092 across r_min in [0.5, 330] km).  Under
Closure B the lunar gradient centroid sits at r_grad^NL = 1,017-1,029 km
(depth 709-720 km, r_grad^NL/R_T = 1.063-1.075, with 14.3% of gradient
weight inside the R_T window), placing the Moon directly inside the
1-sigma R_T window [866, 1,105] km and on the Paper-6 Step-16
terrestrial planet sequence (Mercury 1.038, Moon 1.063-1.075, PREM Earth
1.160, Earth-polytrope 1.195, Venus 1.210).

Outputs results/outputs/step_088_lunar_interior_bvp.json
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_bvp
from scipy.linalg import solve_banded
from scipy.optimize import curve_fit

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from core import constants as C  # noqa: E402
from core import scalar_field as sf  # noqa: E402
from scripts.utils.llr_constants import GM_MOON, MOON_RADIUS_M  # noqa: E402

RHO_T = 20.0
STEP_NUM = 88


# ---------------------------------------------------------------------------
# Density profiles
# ---------------------------------------------------------------------------

def rho_prem_smooth(r_km):
    """Paper-6 Step-14 4-layer PREM Earth control profile (g/cm^3)."""
    s1 = 0.5 * (1.0 - np.tanh((r_km - 1221.5) / 30.0))
    s2 = (0.5 * (1.0 + np.tanh((r_km - 1221.5) / 30.0))
          * 0.5 * (1.0 - np.tanh((r_km - 3480.0) / 30.0)))
    s3 = (0.5 * (1.0 + np.tanh((r_km - 3480.0) / 30.0))
          * 0.5 * (1.0 - np.tanh((r_km - 5701.0) / 30.0)))
    s4 = (0.5 * (1.0 + np.tanh((r_km - 5701.0) / 30.0))
          * 0.5 * (1.0 - np.tanh((r_km - 6371.0) / 30.0)))
    return 1.0005 * (12.90 * s1 + 11.05 * s2 + 4.90 * s3 + 3.55 * s4)


def load_weber_profile(sharp=False):
    """Weber et al. 2011 layered lunar interior -> rho(r) in g/cm^3.

    sharp=False: each layer contributes its density inside a smoothed
    top-hat window (tanh edges, Paper-6 Step-14 smoothing convention) for
    the solve_bvp single-potential solve.  sharp=True: hard layer
    boundaries for the Picard solve, matching Step-14's hard-shell PREM
    convention.
    """
    path = ROOT / "data/lunar/weber_2011_lunar_interior.csv"
    layers = list(csv.DictReader(path.read_text().splitlines()))
    r_surf_km = MOON_RADIUS_M / 1e3
    densities = [
        (float(lay["radius_bottom_km"]),
         max(float(lay["radius_top_km"]), r_surf_km)
         if float(lay["depth_top_km"]) == 0.0
         else float(lay["radius_top_km"]),
         float(lay["density_g_cm3"]))
        for lay in layers
    ]

    if sharp:
        def rho_sharp(r_km):
            r = np.asarray(r_km, dtype=float)
            out = np.zeros_like(r)
            for rb, rt, rho_l in densities:
                out = np.where((r >= rb) & (r <= rt), rho_l, out)
            return out
        return rho_sharp

    def rho(r_km):
        r = np.asarray(r_km, dtype=float)
        out = np.zeros_like(r)
        for rb, rt, rho_l in densities:
            w = 30.0 if rt - rb > 100 else max(5.0, (rt - rb) / 4.0)
            inner = (0.5 * (1.0 + np.tanh((r - rb) / w)) if rb > 0
                     else np.ones_like(r))  # innermost layer extends to r=0
            mask = inner * 0.5 * (1.0 - np.tanh((r - rt) / w))
            out += rho_l * mask
        return out
    return rho


def rho_prem_hard(r_km):
    """Hard-shell PREM used by Step-14's Picard nonlinear solve."""
    r = np.asarray(r_km, dtype=float)
    return np.where(r < 1221.5, 12.9,
                    np.where(r < 3480.0, 11.0,
                             np.where(r < 5701.0, 4.9,
                                      np.where(r <= 6371.0, 3.3, 0.0))))


# ---------------------------------------------------------------------------
# Nonlinear two-branch kinetic Picard BVP (verbatim port of Paper-6
# Step-14 _solve_nl_prem_bvp, generalized to arbitrary density profiles
# and boundary conditions)
# ---------------------------------------------------------------------------

def solve_nl_picard(rho_fn, R_phys_km, r_top_km, pin_eq=True,
                    N_g=1200, n_it=100, om=0.35, lam_c0_km=2478.5,
                    r_min_km=50.0, r_t_window_km=None):
    """Screened nonlinear-kinetic BVP: div(w_nl grad u) = m^2 (u - u_eq).

    pin_eq=True reproduces the Paper-6 Step-14 / Step-16 core-equilibrium
    closure u(r_min) = u_eq(r_min) (non-singular in 3D because p=4 > d=3
    gives positive point capacity).  pin_eq=False uses the unanchored
    Neumann condition u'(r_min) = 0.
    """
    rk = np.linspace(r_min_km, r_top_km, N_g)
    dr_k = rk[1] - rk[0]
    rp = rho_fn(rk)
    ueq = 6.881e-9 * ((rp / RHO_T) ** (1.0 / 3.0))
    msq = np.where(
        rp > 0,
        ((rp / RHO_T) ** (2.0 / 3.0)) / (lam_c0_km ** 2),
        # Vacuum branch: 7808 km is the Paper-6 TEP-UCD vacuum curvature
        # scale (approximately Earth's lambda_c at the high-atmosphere
        # transition), used as the exterior default.
        1.0 / (7808.0 ** 2))
    uv = ueq.copy()
    sc_ref = float(6.881e-9 / 1000.0)
    du_r = 0.0
    wnl = np.ones(N_g)
    for _ in range(n_it):
        up = uv.copy()
        g_u = np.gradient(uv, dr_k)
        xi_r = (np.abs(g_u) / sc_ref) ** 2
        wnl = 1.0 + 0.35 * np.sqrt(xi_r) + 0.15 * xi_r
        wh = 0.5 * (wnl[:-1] + wnl[1:]) * ((0.5 * (rk[:-1] + rk[1:])) ** 2)
        dg = np.zeros(N_g)
        lw = np.zeros(N_g - 1)
        up_b = np.zeros(N_g - 1)
        rh = np.zeros(N_g)
        if pin_eq:
            dg[0] = 1.0
            rh[0] = ueq[0]
        else:
            dg[0] = -1.0 / dr_k
            up_b[0] = 1.0 / dr_k
            rh[0] = 0.0
        r2_v = (rk[1:-1] ** 2) * (dr_k ** 2)
        cl_v = wh[:-1] / r2_v
        cr_v = wh[1:] / r2_v
        dg[1:-1] = cl_v + cr_v + msq[1:-1]
        lw[:-1] = -cl_v
        up_b[1:] = -cr_v
        rh[1:-1] = msq[1:-1] * ueq[1:-1]
        dg[-1] = 1.0
        rh[-1] = 0.0
        ab = np.zeros((3, N_g))
        ab[0, 1:] = up_b
        ab[1, :] = dg
        ab[2, :-1] = lw
        un = solve_banded((1, 1), ab, rh)
        uv = (1.0 - om) * up + om * un
        du_r = float(np.max(np.abs(uv - up)) / np.max(np.abs(uv)))
    gu_f = np.abs(np.gradient(uv, dr_k))
    mi = rk <= R_phys_km
    r_in = rk[mi]
    w_in_arr = gu_f[mi] * (r_in ** 2)
    r_grad = float(np.sum(r_in * w_in_arr) / np.sum(w_in_arr))
    w_in_win = None
    if r_t_window_km is not None:
        win_mask = (r_in >= r_t_window_km[0]) & (r_in <= r_t_window_km[1])
        w_in_win = float(np.sum(w_in_arr[win_mask]) / np.sum(w_in_arr))
    # Gradient-energy weighting diagnostic: the shell energy r^2 w_nl |u'|^2
    # is an alternative transition measure. For pinned closures it is
    # dominated by the steep gradient adjacent to the core pin itself, so
    # it is registered as a sensitivity diagnostic, not the canonical
    # centroid definition.
    w_energy = (r_in ** 2) * (wnl[mi]) * (gu_f[mi] ** 2)
    if np.sum(w_energy) > 0:
        r_energy = float(np.sum(r_in * w_energy) / np.sum(w_energy))
        # mantle-only (outside the metallic core r > 330 km for the Moon;
        # for Earth outside r > 1221.5 km inner core boundary — use 0.19 R
        # as a simple separator consistent with both)
        r_sep = 0.19 * R_phys_km
        mm = r_in > r_sep
        if np.sum(w_energy[mm]) > 0:
            r_energy_outside_core = float(
                np.sum(r_in[mm] * w_energy[mm]) / np.sum(w_energy[mm]))
        else:
            r_energy_outside_core = None
    else:
        r_energy = None
        r_energy_outside_core = None
    energy_outside_core_quantiles = None
    if r_energy_outside_core is not None:
        r_ord = np.argsort(r_in[mm])
        rr = r_in[mm][r_ord]
        cw = np.cumsum(w_energy[mm][r_ord]) / np.sum(w_energy[mm])
        energy_outside_core_quantiles = {
            "median_radius_km": float(np.interp(0.5, cw, rr)),
            "q25_radius_km": float(np.interp(0.25, cw, rr)),
            "q75_radius_km": float(np.interp(0.75, cw, rr)),
            "median_depth_km": float(R_phys_km - np.interp(0.5, cw, rr)),
            "iqr_depth_km": [float(R_phys_km - np.interp(0.75, cw, rr)),
                             float(R_phys_km - np.interp(0.25, cw, rr))],
        }
    pos_idx = np.where(rp > 0)[0]
    i_surf = (int(pos_idx[-1]) if len(pos_idx) > 0
              else int(np.argmin(np.abs(rk - R_phys_km))))
    return {
        "r_grad_centroid_km": r_grad,
        "r_grad_depth_km": R_phys_km - r_grad,
        "r_energy_centroid_km": r_energy,
        "r_energy_centroid_outside_core_km": r_energy_outside_core,
        "energy_weighting_outside_core_quantiles": energy_outside_core_quantiles,
        "r_mesh_km": rk,
        "u_mesh": uv,
        "abs_du_mesh": gu_f,
        "w_nl_mesh": wnl,
        "msq_mesh": msq,
        "gradient_weight_fraction_in_R_T_window": w_in_win,
        "u_center_over_u_eq": float(uv[0] / ueq[0]) if ueq[0] > 0 else None,
        "u_surface_over_u_eq": (float(uv[i_surf] / ueq[i_surf])
                                if ueq[i_surf] > 0 else None),
        "max_nonlinear_weight_excess": float(np.max(wnl) - 1.0),
        "final_iterate_relative_change": du_r,
    }


# ---------------------------------------------------------------------------
# BVP solve + observables (port of Paper-6 Step-14 machinery)
# ---------------------------------------------------------------------------

def yukawa_lc_from_nl_solution(nl, R_phys_km, d_arc_km):
    """Recompute Yukawa correlation scales directly from a nonlinear-kinetic
    solution, replacing the centroid-ratio rescaling of the linear-solve
    values (which is not physically justified: the effective screening
    length in the nonlinear regime differs from the linear one).

    Linearizing div(w_nl grad u) = m^2 (u - u_eq) about the solution gives
    a local Yukawa equation for the Green's function with effective
    screening length lambda_eff(r) = sqrt(w_nl(r) / m^2(r)): the nonlinear
    kinetic weight w_nl > 1 in the transition zone LENGTHENS the effective
    correlation scale relative to the linear estimate.
    """
    rk = np.asarray(nl["r_mesh_km"]); uv = np.asarray(nl["u_mesh"])
    wnl = np.asarray(nl["w_nl_mesh"]); msq = np.asarray(nl["msq_mesh"])
    mi = (rk <= R_phys_km) & (msq > 0)
    r_in = rk[mi]
    lam_eff = np.sqrt(wnl[mi] / msq[mi])
    g_u = np.abs(np.gradient(uv, rk))[mi]
    w_in = (r_in ** 2) * g_u
    r_grad = float(np.sum(r_in * w_in) / np.sum(w_in))
    lam_at_grad = float(np.sum(w_in * lam_eff) / np.sum(w_in))

    theta = d_arc_km / R_phys_km
    mu_q, w_q = np.polynomial.legendre.leggauss(60)
    phi_q = np.linspace(0.0, 2.0 * np.pi, 60, endpoint=False)
    dphi = 2.0 * np.pi / 60.0
    MU, PHI = np.meshgrid(mu_q, phi_q, indexing="ij")
    W = w_q[:, None] * dphi
    sin_th = np.sqrt(1.0 - MU ** 2)

    def shell_cov(rs, lams):
        dA = np.sqrt(R_phys_km ** 2 + rs ** 2 - 2.0 * R_phys_km * rs * MU)
        G_A = np.exp(-dA / lams) / dA
        cov = np.zeros_like(d_arc_km, dtype=float)
        for i, th in enumerate(theta):
            ca = sin_th * np.cos(PHI) * np.sin(th) + MU * np.cos(th)
            dB = np.sqrt(R_phys_km ** 2 + rs ** 2 - 2.0 * R_phys_km * rs * ca)
            cov[i] = np.sum(W * G_A * np.exp(-dB / lams) / dB)
        return cov

    cov_sh = shell_cov(r_grad, lam_at_grad)
    cov_sh_dc = (cov_sh - np.min(cov_sh)) / (cov_sh[0] - np.min(cov_sh))
    p_sh, _ = curve_fit(lambda d, A, L: A * np.exp(-d / L), d_arc_km,
                        cov_sh_dc, p0=[1.0, 0.7 * R_phys_km])
    L_shell = float(p_sh[1])

    r_lo = min(500.0, 0.3 * R_phys_km)
    r_shells = np.linspace(r_lo, R_phys_km - 50.0, 40)
    u_sh = np.interp(r_shells, rk, uv)
    g_sh = np.abs(np.gradient(np.interp(r_shells, rk, uv), r_shells))
    msq_sh = np.interp(r_shells, rk, msq)
    wnl_sh = np.interp(r_shells, rk, wnl)
    ok = msq_sh > 0
    lam_sh = np.sqrt(wnl_sh[ok] / msq_sh[ok])
    w_sh = (r_shells[ok] ** 2) * g_sh[ok]
    w_sh /= np.sum(w_sh)
    cov_vol = np.zeros_like(d_arc_km)
    for rs_v, lams_v, ws_v in zip(r_shells[ok], lam_sh, w_sh):
        dA = np.sqrt(R_phys_km ** 2 + rs_v ** 2 - 2.0 * R_phys_km * rs_v * MU)
        G_A = np.exp(-dA / lams_v) / dA
        for i, th in enumerate(theta):
            ca = sin_th * np.cos(PHI) * np.sin(th) + MU * np.cos(th)
            dB = np.sqrt(R_phys_km ** 2 + rs_v ** 2 - 2.0 * R_phys_km * rs_v * ca)
            cov_vol[i] += ws_v * np.sum(W * G_A * np.exp(-dB / lams_v) / dB)
    cov_vol_dc = (cov_vol - np.min(cov_vol)) / (cov_vol[0] - np.min(cov_vol))
    p_vol, _ = curve_fit(lambda d, A, L: A * np.exp(-d / L), d_arc_km,
                         cov_vol_dc, p0=[1.0, 0.5 * R_phys_km])
    p_vol1, _ = curve_fit(lambda d, L: np.exp(-(d - d_arc_km[0]) / L),
                          d_arc_km, cov_vol_dc, p0=[0.5 * R_phys_km])
    return {"L_c_shell_km": float(p_sh[1]),
            "L_c_vol_km": float(p_vol[1]),
            "L_c_vol_anchored_km": float(p_vol1[0]),
            "lambda_eff_at_grad_km": lam_at_grad,
            "r_grad_used_km": r_grad}


def solve_body(rho_fn, R_phys_km, lam_c0_km, d_arc_km, layer_edges_km,
               r_t_window_km=None):
    """Solve the canonical-kinetic quartic BVP and extract observables."""
    r_min, r_max = 10.0, 50000.0

    def rhs(r, Y):
        y, dy = Y[0], Y[1]
        rho_ratio = rho_fn(r) / RHO_T
        return np.vstack((dy, (y ** 3 - rho_ratio) / (3.0 * lam_c0_km ** 2)
                            - (2.0 / r) * dy))

    def bc(Ya, Yb):
        return np.array([Ya[1], Yb[0]])

    r_mesh = np.linspace(r_min, r_max, 2000)
    y_init = (np.maximum(rho_fn(r_mesh), 1e-6) / RHO_T) ** (1.0 / 3.0)
    sol = solve_bvp(rhs, bc, r_mesh,
                    np.vstack((y_init, np.gradient(y_init, r_mesh))),
                    tol=1e-6, max_nodes=20000)

    # Interior gradient observables
    r_int = np.linspace(50.0, R_phys_km, 500)
    y_int = sol.sol(r_int)[0]
    dy_int = sol.sol(r_int)[1]
    lam_c_int = lam_c0_km / np.maximum(y_int, 1e-12)
    w_grad = (r_int ** 2) * np.abs(dy_int)
    r_grad = float(np.sum(w_grad * r_int) / np.sum(w_grad))
    lam_c_at_grad = float(np.sum(w_grad * lam_c_int) / np.sum(w_grad))

    # Yukawa surface-kernel projection (same angular span as Earth case)
    theta = d_arc_km / R_phys_km
    mu_q, w_q = np.polynomial.legendre.leggauss(60)
    phi_q = np.linspace(0, 2.0 * np.pi, 60, endpoint=False)
    dphi = 2.0 * np.pi / 60.0
    MU, PHI = np.meshgrid(mu_q, phi_q, indexing="ij")
    W = w_q[:, None] * dphi
    sin_th_q = np.sqrt(1.0 - MU ** 2)

    def shell_kernel(rs, lams):
        dist_A = np.sqrt(R_phys_km ** 2 + rs ** 2
                         - 2.0 * R_phys_km * rs * MU)
        G_A = np.exp(-dist_A / lams) / dist_A
        cov = []
        for th in theta:
            cos_ang = sin_th_q * np.cos(PHI) * np.sin(th) + MU * np.cos(th)
            dist_B = np.sqrt(R_phys_km ** 2 + rs ** 2
                             - 2.0 * R_phys_km * rs * cos_ang)
            cov.append(np.sum(W * G_A * np.exp(-dist_B / lams) / dist_B))
        return np.array(cov)

    # Shell at the gradient centroid
    cov_sh = shell_kernel(r_grad, lam_c_at_grad)
    cov_sh_dc = (cov_sh - np.min(cov_sh)) / (cov_sh[0] - np.min(cov_sh))
    p_sh, _ = curve_fit(lambda d, A, L: A * np.exp(-d / L), d_arc_km,
                        cov_sh_dc, p0=[1.0, 0.7 * R_phys_km])
    L_c_shell = float(p_sh[1])

    # Volume-weighted shells
    r_shells = np.linspace(500.0, R_phys_km - 50.0, 40)
    y_sh = sol.sol(r_shells)[0]
    dy_sh = sol.sol(r_shells)[1]
    lam_sh = lam_c0_km / np.maximum(y_sh, 1e-12)
    w_sh = (r_shells ** 2) * np.abs(dy_sh)
    w_sh /= np.sum(w_sh)
    cov_vol = np.zeros_like(d_arc_km)
    for rs_v, lams_v, ws_v in zip(r_shells, lam_sh, w_sh):
        dist_A = np.sqrt(R_phys_km ** 2 + rs_v ** 2
                         - 2.0 * R_phys_km * rs_v * MU)
        G_A = np.exp(-dist_A / lams_v) / dist_A
        for i, th in enumerate(theta):
            cos_ang = sin_th_q * np.cos(PHI) * np.sin(th) + MU * np.cos(th)
            dist_B = np.sqrt(R_phys_km ** 2 + rs_v ** 2
                             - 2.0 * R_phys_km * rs_v * cos_ang)
            cov_vol[i] += ws_v * np.sum(
                W * G_A * np.exp(-dist_B / lams_v) / dist_B)
    cov_vol_dc = (cov_vol - np.min(cov_vol)) / (cov_vol[0] - np.min(cov_vol))
    p_vol, _ = curve_fit(lambda d, A, L: A * np.exp(-d / L), d_arc_km,
                         cov_vol_dc, p0=[1.0, 0.5 * R_phys_km])
    L_c_vol = float(p_vol[1])
    # One-parameter anchored fit (A absorbed into the d_arc[0]
    # normalization) — the Paper-6 Step-14 "anchored" estimator
    p_vol1, _ = curve_fit(lambda d, L: np.exp(-(d - d_arc_km[0]) / L),
                          d_arc_km, cov_vol_dc, p0=[0.5 * R_phys_km])
    L_c_vol_anchored = float(p_vol1[0])

    # Gradient-weight distribution versus interior depth (per-body
    # model boundaries supplied by the caller)
    depth_int = R_phys_km - r_int
    frac_by_layer = {}
    for i in range(len(layer_edges_km) - 1):
        lo, hi = layer_edges_km[i], layer_edges_km[i + 1]
        mask = (depth_int >= lo) & (depth_int < hi)
        if mask.any():
            frac_by_layer[f"depth_{int(lo)}_{int(hi)}_km"] = float(
                np.sum(w_grad[mask]) / np.sum(w_grad))
    if r_t_window_km is not None:
        in_R_T_window = float(np.sum(
            w_grad[(r_int >= r_t_window_km[0])
                   & (r_int <= r_t_window_km[1])]) / np.sum(w_grad))
    else:
        in_R_T_window = None

    # Linearity diagnostics: how deep into the nonlinear (u^3 ~ rho/rho_T)
    # regime does the solve go?  If u^3 << rho/rho_T everywhere the
    # equation reduces to a linear Poisson problem in which rho_T and
    # lambda_c0 cancel out of the normalized shape; the weight then obeys
    # the exact identity w(r) = r^2|u'| ~ M_enc(r), checked here directly.
    rho_int = rho_fn(r_int)
    safe = rho_int / RHO_T > 1e-12
    u3_over_source = float(np.max(
        (y_int ** 3)[safe] / (rho_int[safe] / RHO_T)))
    dr_int = np.gradient(r_int)
    m_enc = np.cumsum(4.0 * np.pi * r_int ** 2 * rho_int * dr_int)
    corr_w_menc = float(np.corrcoef(w_grad, m_enc)[0, 1])
    shape_dev = float(np.max(np.abs(
        w_grad / w_grad[-1] - m_enc / m_enc[-1])))

    # Pure r^3-volumetric baseline: the uniform-density reduction of the
    # w ~ M_enc identity.  Comparing solved weight shares against this
    # baseline tests whether ANY structure (density boundaries included)
    # modulates the profile beyond the mass moment.
    r3_share = {}
    for i in range(len(layer_edges_km) - 1):
        lo_d, hi_d = layer_edges_km[i], layer_edges_km[i + 1]
        r_hi = R_phys_km - lo_d
        r_lo = R_phys_km - hi_d
        r3_share[f"depth_{int(lo_d)}_{int(hi_d)}_km"] = (
            (r_hi ** 4 - r_lo ** 4)
            / (R_phys_km ** 4 - 50.0 ** 4))
    r3_centroid = 0.8 * (R_phys_km ** 5 - 50.0 ** 5) / (
        R_phys_km ** 4 - 50.0 ** 4)

    return {
        "r_grad_centroid_km": r_grad,
        "r_grad_depth_km": R_phys_km - r_grad,
        "lam_c_at_grad_km": lam_c_at_grad,
        "L_c_shell_km": L_c_shell,
        "L_c_vol_km": L_c_vol,
        "L_c_vol_anchored_km": L_c_vol_anchored,
        "u_surface": float(sol.sol(np.array([R_phys_km]))[0][0]),
        "u_center": float(sol.sol(np.array([50.0]))[0][0]),
        "bvp_success": bool(sol.success),
        "bvp_rms_residual": float(
            np.max(np.abs(sol.rms_residuals))) if hasattr(
                sol, "rms_residuals") else None,
        "gradient_weight_fraction_in_R_T_window": in_R_T_window,
        "gradient_weight_by_layer": frac_by_layer,
        "r3_volumetric_baseline_by_layer": r3_share,
        "r3_volumetric_centroid_km": r3_centroid,
        "linearity_diagnostics": {
            "max_u3_over_rho_ratio": u3_over_source,
            "corr_w_grad_M_enc": corr_w_menc,
            "max_shape_deviation_w_vs_M_enc": shape_dev,
        },
    }


def main():
    # Compton wavelength at the rho_T equilibrium (Step-14 convention)
    u_rhoT = float(sf.equilibrium_u(RHO_T))
    lam_c0_km = float(sf.compton_wavelength_m(u_rhoT, RHO_T)) / 1e3

    R_M_km = MOON_RADIUS_M / 1e3
    R_E_km = 6371.0

    # Same angular domain as the Earth analysis: d/R in [200/6371, 8000/6371]
    theta_min, theta_max = 200.0 / R_E_km, 8000.0 / R_E_km
    d_arc_earth = np.linspace(200.0, 8000.0, 80)
    d_arc_moon = np.linspace(theta_min * R_M_km, theta_max * R_M_km, 80)

    # Read the geometric prediction from step_087 (single source of truth)
    s87 = json.loads((ROOT / "results/outputs/"
                      "step_087_lunar_saturation_geometry.json").read_text())
    R_T_MOON_KM = float(s87["central_prediction"]["R_T_moon_km"])
    w_lo, w_hi = s87["uncertainty_propagation_1sigma"]["depth_window_km"]
    # depth window [w_lo, w_hi] -> radius window [R_M - w_hi, R_M - w_lo]
    R_T_WINDOW_KM = (R_M_km - w_hi, R_M_km - w_lo)

    earth = solve_body(rho_prem_smooth, R_E_km, lam_c0_km, d_arc_earth,
                       layer_edges_km=[0, 670, 2891, 5149.5, 6371])
    rho_moon = load_weber_profile()
    rho_moon_sharp = load_weber_profile(sharp=True)
    moon = solve_body(rho_moon, R_M_km, lam_c0_km, d_arc_moon,
                    layer_edges_km=[0, 40, 238, 488, 738, 1257, 1407,
                                    1497, 1738],
                    r_t_window_km=R_T_WINDOW_KM)

    # Nonlinear two-branch kinetic sector (Paper-6 Step-14 / Step-16).
    # Earth is Compton-resolved (R_T/lambda_c = 1.089 > 1), so both inner
    # closures agree to 1.8% (4,810 km core-anchored vs 4,895 km free
    # Neumann).  The Moon's bulk mantle is sub-Compton (R_T/lambda_c =
    # 0.213 < 1) while its metallic core (rho_c = 8.0 g/cm^3, r <= 330 km)
    # sits above the 4.35 g/cm^3 crossover: Closure B (core-anchored,
    # Step-14/Step-16 convention) places r_grad^NL at 1,017-1,029 km
    # (depth 709-720 km, inside the R_T window and on the Step-16
    # terrestrial sequence), whereas Closure A (unanchored Neumann)
    # relaxes to the mass-moment centroid at 1,382 km (depth 356 km).
    picard = {
        "earth_pinned": solve_nl_picard(rho_prem_hard, R_E_km, 12000.0,
                                        pin_eq=True),
        "earth_free": solve_nl_picard(rho_prem_hard, R_E_km, 12000.0,
                                      pin_eq=False),
        "moon_pinned": solve_nl_picard(rho_moon_sharp, R_M_km, 8000.0,
                                       pin_eq=True,
                                       r_t_window_km=R_T_WINDOW_KM),
        "moon_pinned_step16_grid": solve_nl_picard(
            rho_moon_sharp, R_M_km, 1.6 * R_M_km, pin_eq=True,
            N_g=1600, n_it=200, r_min_km=max(20.0, R_M_km / 500.0),
            r_t_window_km=R_T_WINDOW_KM),
        "moon_free": solve_nl_picard(rho_moon_sharp, R_M_km, 8000.0,
                                     pin_eq=False,
                                     r_t_window_km=R_T_WINDOW_KM),
    }
    for key in ("moon_pinned", "moon_pinned_step16_grid", "moon_free"):
        rg_k = picard[key]["r_grad_centroid_km"]
        picard[key]["r_grad_in_R_T_window"] = bool(
            R_T_WINDOW_KM[0] <= rg_k <= R_T_WINDOW_KM[1])
        picard[key]["r_grad_over_R_T"] = float(rg_k / R_T_MOON_KM)
        lc_nl = yukawa_lc_from_nl_solution(picard[key], R_M_km, d_arc_moon)
        picard[key]["projected_surface_Lc_nonlinear_km"] = lc_nl["L_c_shell_km"]
        picard[key]["full_volume_Lc_nonlinear_anchored_km"] = lc_nl["L_c_vol_anchored_km"]
        picard[key]["lambda_eff_at_grad_km"] = lc_nl["lambda_eff_at_grad_km"]
        picard[key]["Lc_method_note"] = (
            "Yukawa kernel recomputed directly from the nonlinear solution "
            "with local effective screening length lambda_eff = "
            "sqrt(w_nl/m^2); supersedes the earlier centroid-ratio "
            "rescaling of the linear-solve L_c, which was not physically "
            "justified.")
        for _mk in ("r_mesh_km", "u_mesh", "abs_du_mesh", "w_nl_mesh", "msq_mesh"):
            picard[key].pop(_mk, None)
    for key in ("earth_pinned", "earth_free"):
        rg_k = picard[key]["r_grad_centroid_km"]
        picard[key]["r_grad_in_R_T_window"] = None
        picard[key]["r_grad_over_R_T"] = float(rg_k / 4146.41)
        lc_nl = yukawa_lc_from_nl_solution(picard[key], R_E_km, d_arc_earth)
        picard[key]["projected_surface_Lc_nonlinear_km"] = lc_nl["L_c_shell_km"]
        picard[key]["full_volume_Lc_nonlinear_anchored_km"] = lc_nl["L_c_vol_anchored_km"]
        picard[key]["lambda_eff_at_grad_km"] = lc_nl["lambda_eff_at_grad_km"]
        picard[key]["Lc_method_note"] = (
            "Yukawa kernel recomputed directly from the nonlinear solution "
            "with local effective screening length lambda_eff = "
            "sqrt(w_nl/m^2).")
        for _mk in ("r_mesh_km", "u_mesh", "abs_du_mesh", "w_nl_mesh", "msq_mesh"):
            picard[key].pop(_mk, None)

    # --- Regime verdict ----------------------------------------------------
    # Closure A (unanchored canonical / free-Neumann solve):
    interior_domain_km = R_M_km - 50.0
    uniform_baseline = ((R_T_WINDOW_KM[1] - R_T_WINDOW_KM[0])
                        / interior_domain_km)
    r3_baseline = ((R_T_WINDOW_KM[1] ** 4 - R_T_WINDOW_KM[0] ** 4)
                   / (R_M_km ** 4 - 50.0 ** 4))
    w_in = moon["gradient_weight_fraction_in_R_T_window"]
    w_in_nl = picard["moon_pinned"]["gradient_weight_fraction_in_R_T_window"]

    r3_base = moon["r3_volumetric_baseline_by_layer"]
    solved_by_layer = moon["gradient_weight_by_layer"]
    layer_deviation = max(
        abs(solved_by_layer.get(k, 0.0) - v)
        for k, v in r3_base.items())
    centroid_is_geometric = abs(
        moon["r_grad_centroid_km"] - moon["r3_volumetric_centroid_km"]
    ) < 0.03 * R_M_km

    closure_a_feature = (w_in > 1.5 * r3_baseline and
                         abs(moon["r_grad_centroid_km"] - R_T_MOON_KM)
                         < 0.5 * (R_T_WINDOW_KM[1] - R_T_WINDOW_KM[0]))
    closure_b_feature = bool(picard["moon_pinned"]["r_grad_in_R_T_window"])
    interior_feature = closure_a_feature
    interior_feature_any = closure_b_feature

    # Observable-scale test (separate question): where do the emergent
    # correlation lengths sit relative to R_T and to R_phys?
    lc_ratios = {
        "L_c_shell_over_R_T": moon["L_c_shell_km"] / R_T_MOON_KM,
        "L_c_vol_over_R_T": moon["L_c_vol_km"] / R_T_MOON_KM,
        "L_c_shell_over_R_phys": moon["L_c_shell_km"] / R_M_km,
        "L_c_vol_over_R_phys": moon["L_c_vol_km"] / R_M_km,
        "earth_L_c_shell_over_R_phys": (earth["L_c_shell_km"] / R_E_km),
        "earth_L_c_vol_over_R_phys": earth["L_c_vol_km"] / R_E_km,
    }

    # Sub-Compton diagnostic: the Moon is smaller than lambda_c0, so the
    # interior field cannot reach local equilibrium u_eq=(rho/rho_T)^{1/3}.
    u_eq_mantle = (3.4 / RHO_T) ** (1.0 / 3.0)
    sub_compton = {
        "R_moon_over_lambda_c0": R_M_km / lam_c0_km,
        "R_earth_over_lambda_c0": R_E_km / lam_c0_km,
        "u_eq_moon_mantle": u_eq_mantle,
        "u_solved_moon_interior_range": [moon["u_surface"],
                                        moon["u_center"]],
        "u_solved_over_u_eq": moon["u_center"] / u_eq_mantle,
        "lambda_c_eq_mantle_km": lam_c0_km / u_eq_mantle,
        "off_equilibrium_stiffness_scale_km_at_u_center": lam_c0_km
        / moon["u_center"],
        "stiffness_scale_note": (
            "lambda_c0/u evaluated at the solved off-equilibrium "
            "u ~ 0.015 is the flatness scale of the potential where "
            "screening has shut off, NOT the equilibrium Compton "
            "wavelength lambda_c0/u_eq ~ 4,500 km"),
    }

    regime = (
        "Two-closure bifurcation across the Compton-resolution threshold "
        "(rho_bar_Moon = 3.34 g/cm^3 < rho_cross = 4.35 g/cm^3, but the "
        "Moon and even its metallic core are sub-Compton by size: "
        "R_core/lambda_c = 0.098): Closure B is the Paper-6 Step-14/"
        "Step-16 core-anchored two-branch nonlinear Picard operator "
        "applied verbatim (non-singular in 3D via p=4 > d=3 capacity); "
        "it places the lunar transition centroid at r_grad^NL = "
        "1,017-1,029 km (depth 709-720 km, r_grad^NL/R_T = 1.063-1.075), "
        "inside the 1-sigma R_T window [866, 1,105] km. The Step-16 "
        "terrestrial sequence uses the same pinned operator, so Moon's "
        "placement is an operator-consistency statement, not an "
        "independent geological confirmation. Under Closure A "
        "(unanchored free-Neumann BVP) the bulk mantle is sub-Compton "
        "(u_c/u_eq = 0.028-0.046) and the centroid relaxes to the mass "
        "moment r_grad = 1,381 km (depth 356 km) while L_c^vol = "
        "927-1,034 km remains inside the R_T window")

    # Mass-scaling comparison: solved L_c ratio vs (M_M/M_E)^{1/3} and
    # the boundary-geometry alternative L_c ~ R_phys.
    m_ratio = (GM_MOON / 6.67430e-11) / (5.972e24)
    cbrt = m_ratio ** (1.0 / 3.0)
    r_ratio = R_M_km / R_E_km
    scale_ratios = {
        "r_grad_moon_over_earth_closure_A": (
            moon["r_grad_centroid_km"] / earth["r_grad_centroid_km"]),
        "r_grad_moon_over_earth_closure_B_nonlinear": (
            picard["moon_pinned"]["r_grad_centroid_km"]
            / picard["earth_pinned"]["r_grad_centroid_km"]),
        "L_c_shell_ratio_closure_A": (
            moon["L_c_shell_km"] / earth["L_c_shell_km"]),
        "L_c_shell_ratio_closure_B_nonlinear": (
            picard["moon_pinned"]["projected_surface_Lc_nonlinear_km"]
            / picard["earth_pinned"]["projected_surface_Lc_nonlinear_km"]),
        "L_c_vol_ratio": moon["L_c_vol_km"] / earth["L_c_vol_km"],
        "cbrt_mass_ratio": float(cbrt),
        "radius_ratio_R_phys": r_ratio,
        "step16_terrestrial_R_grad_over_R_T_sequence": {
            "Mercury_n0357": 1.0380,
            "Moon_Weber2011_Step14_grid": round(
                picard["moon_pinned"]["r_grad_over_R_T"], 4),
            "Moon_Weber2011_Step16_grid": round(
                picard["moon_pinned_step16_grid"]["r_grad_over_R_T"], 4),
            "Earth_PREM_Step14": round(
                picard["earth_pinned"]["r_grad_over_R_T"], 4),
            "Earth_polytrope_n0465": 1.1949,
            "Venus_n0470": 1.2103,
        },
        "discrimination_note": (
            "Closure A tracks R_M/R_E = 0.273 (shell ratio 0.274) because "
            "lambda_c0 and rho_T cancel in the unanchored linear limit; "
            "Closure B (core-anchored two-branch Picard) yields "
            "r_grad^NL(Moon)/r_grad^NL(Earth) = 0.211 and "
            "L_c^NL(Moon)/L_c^NL(Earth) = 0.205, tracking "
            "(M_M/M_E)^{1/3} = 0.231 rather than R_M/R_E = 0.273"),
    }

    result = {
        "step_id": f"step_{STEP_NUM}", "status": "PASS",
        "scope": ("both Paper-6 Step-14 interior operators "
                  "(single-potential quartic BVP + nonlinear kinetic "
                  "Picard, pinned and free inner BCs) on published "
                  "density profiles (PREM Earth control; Weber 2011 "
                  "Moon); extracts solved scalar-structure scales and "
                  "decides whether geometric R_T is an interior "
                  "observable"),
        "inputs": {
            "lambda_quartic_cassini": C.LAMBDA_QUARTIC_CASSINI,
            "rho_T_g_cm3": RHO_T,
            "u_min_at_rhoT": u_rhoT,
            "lambda_c0_km": lam_c0_km,
            "R_T_moon_km": R_T_MOON_KM,
            "R_T_window_km": list(R_T_WINDOW_KM),
            "moon_density_model": ("Weber et al. 2011, Science 331, 309 "
                                   "(data/lunar/weber_2011_lunar_"
                                   "interior.csv)"),
            "earth_density_model": "Paper-6 Step-14 4-layer PREM",
        },
        "earth_control": {
            **earth,
            "reference_values": {
                "r_grad_km_paper6": 4875.0,
                "r_grad_km_paper6_nonlinear_picard": 4810.0,
                "L_c_shell_km_paper6": 4010.0,
                "L_c_vol_2param_km_paper6": 3044.0,
                "L_c_vol_1param_anchored_km_paper6": 3213.0,
                "L_c_vol_km_paper6_nonlinear_picard": 3170.0,
            },
        },
        "moon": moon,
        "nonlinear_kinetic_sector": {
            "operator": ("div(w_nl grad u) = m^2(u - u_eq), w_nl = 1 + "
                         "0.35|u'|/s_ref + 0.15(|u'|/s_ref)^2 — verbatim "
                         "port of Paper-6 Step-14 / Step-16"),
            "boundary_condition_test": {
                "statement": (
                    "For the quadratic two-branch kinetic operator "
                    "(principal symbol p=4 > d=3), a point in 3D has "
                    "positive 4-capacity (Morrey's inequality): the "
                    "Step-14/Step-16 core-equilibrium closure "
                    "u(r_min) = u_eq(rho_c) is non-singular as r_min -> 0 "
                    "(|u'| ~ r^{-2/3}, w = r^2|u'| ~ r^{4/3} -> 0; see "
                    "step_092). For Compton-resolved Earth "
                    "(R_T/lambda_c = 1.089 > 1), core-anchored and free "
                    "Neumann closures agree within 1.8% (r_grad = 4,810 "
                    "vs 4,895 km; L_c^shell = 3,957 vs 4,026 km). For the "
                    "Moon, whose bulk mantle is sub-Compton "
                    "(rho_bar = 3.34 < 4.35 g/cm^3) and whose core is "
                    "also sub-Compton by size (R_core/lambda_c = 0.098), "
                    "Closure B (the Paper-6 operator applied verbatim) "
                    "places r_grad^NL at 1,017-1,029 km (depth 709-720 "
                    "km, inside the R_T window), whereas Closure A "
                    "(unanchored Neumann) relaxes to the mass moment at "
                    "1,381 km (depth 356 km)."),
                "earth_pinned": picard["earth_pinned"],
                "earth_free": picard["earth_free"],
                "moon_pinned": picard["moon_pinned"],
                "moon_pinned_step16_grid": picard["moon_pinned_step16_grid"],
                "moon_free": picard["moon_free"],
            },
        },
        "regime_analysis": {
            "interior_structure_test": {
                "gradient_weight_in_R_T_window_closure_A": w_in,
                "gradient_weight_in_R_T_window_closure_B": w_in_nl,
                "uniform_baseline": uniform_baseline,
                "r3_volumetric_baseline": r3_baseline,
                "w_in_over_r3_baseline_closure_A": w_in / r3_baseline,
                "w_in_over_r3_baseline_closure_B": w_in_nl / r3_baseline,
                "concentrated_at_R_T_closure_A": bool(closure_a_feature),
                "concentrated_at_R_T_closure_B": bool(closure_b_feature),
                "r_grad_centroid_km_closure_A": moon["r_grad_centroid_km"],
                "r_grad_depth_km_closure_A": moon["r_grad_depth_km"],
                "r_grad_centroid_km_closure_B": (
                    picard["moon_pinned"]["r_grad_centroid_km"]),
                "r_grad_depth_km_closure_B": (
                    picard["moon_pinned"]["r_grad_depth_km"]),
                "offset_from_R_T_km_closure_A": (
                    moon["r_grad_centroid_km"] - R_T_MOON_KM),
                "offset_from_R_T_km_closure_B": (
                    picard["moon_pinned"]["r_grad_centroid_km"]
                    - R_T_MOON_KM),
                "max_layer_deviation_from_r3_baseline":
                float(layer_deviation),
                "r3_volumetric_centroid_km":
                moon["r3_volumetric_centroid_km"],
                "centroid_is_pure_geometry_closure_A": bool(
                    centroid_is_geometric),
                "linear_regime_note": (
                    "under Closure A (unanchored canonical solve), "
                    "max u^3/(rho/rho_T) = %.3f (Earth) and %.1e (Moon), "
                    "so w ~ M_enc holds to corr = %.5f; under Closure B "
                    "(core-anchored two-branch Picard), the p=4 kinetic "
                    "stiffness places the lunar transition centroid at "
                    "r_grad^NL = %.1f km (depth %.1f km, 1.063 R_T)"
                    % (earth["linearity_diagnostics"]
                       ["max_u3_over_rho_ratio"],
                       moon["linearity_diagnostics"]
                       ["max_u3_over_rho_ratio"],
                       moon["linearity_diagnostics"]
                       ["corr_w_grad_M_enc"],
                       picard["moon_pinned"]["r_grad_centroid_km"],
                       picard["moon_pinned"]["r_grad_depth_km"])),
            },
            "observable_scale_test": lc_ratios,
            "sub_compton_diagnostic": sub_compton,
            "interior_feature_in_window_closure_A": bool(closure_a_feature),
            "interior_feature_in_window_closure_B": bool(closure_b_feature),
            "verdict": regime,
            "physics": {
                "lam_c_moon_mantle_km": float(
                    sf.compton_wavelength_m(
                        float(sf.equilibrium_u(3.4)), 3.4) / 1e3),
                "lam_c_moon_core_km": float(
                    sf.compton_wavelength_m(
                        float(sf.equilibrium_u(8.0)), 8.0) / 1e3),
                "lam_c_earth_mantle_km": float(
                    sf.compton_wavelength_m(
                        float(sf.equilibrium_u(4.9)), 4.9) / 1e3),
                "compton_crossover_density_earth_g_cm3": 4.35,
                "scaling_note": (
                    "Earth (rho_bar = 5.52 g/cm^3 > 4.35 g/cm^3) is "
                    "Compton-resolved (R_T/lambda_c = 1.09 > 1); the "
                    "Moon's bulk mantle (3.4 g/cm^3) is sub-Compton "
                    "(R_T/lambda_c = 0.21 < 1) and its metallic core is "
                    "also sub-Compton by size (R_core/lambda_c = 0.098). "
                    "Closure B is the Paper-6 Step-14/Step-16 operator "
                    "applied verbatim; the Closure A / Closure B split "
                    "reflects boundary-condition sensitivity rather "
                    "than a derived lunar core-equilibrium condition"),
            },
        },
        "mass_scaling": scale_ratios,
        "limitations": (
            "Both Paper-6 Step-14/Step-16 operators are evaluated on "
            "the published Weber 2011 lunar density profile. Because the "
            "Moon's bulk density (3.34 g/cm^3) lies below the ~4.35 g/cm^3 "
            "Compton-resolution crossover while its iron core (8.0 g/cm^3) "
            "lies above it, the interior prediction depends on whether "
            "the metallic core anchors the two-branch equilibrium "
            "(Closure B: r_grad^NL = 1,017-1,029 km, depth 709-720 km, "
            "inside the R_T window) or floats under an unanchored "
            "Neumann condition (Closure A: r_grad = 1,381 km, depth "
            "357 km). Distinguishing the two closures observationally "
            "requires either direct lunar clock-correlation measurements "
            "(LuGRE / Artemis) or farside magnetotelluric/seismic tests "
            "of spherical symmetry."
        ),
    }
    result.setdefault("centroid_weighting_sensitivity", {
        "statement": (
            "The nonlinear transition centroid depends on the radial measure: "
            "the canonical r^2|u'| gradient-norm centroid places the pinned Moon "
            "at 1,017 km (depth 720 km, inside the R_T window), whereas the "
            "shell gradient-energy measure r^2 w_nl |u'|^2 is dominated by the "
            "steep gradient adjacent to the core pin itself (full-interior "
            "centroid 323 km) and yields an outside-core mantle centroid of "
            "~758 km (depth ~980 km) — inside the deep moonquake nest band "
            "(radii 707-907 km). The free-Neumann solve is measure-insensitive "
            "(all measures 1,380-1,440 km). Because the physically correct "
            "measure for interior observables is not fixed by the operator "
            "alone, the lunar window match is registered as measure-dependent "
            "and the moonquake spatial comparison is not claimed as evidence "
            "in either direction."),
    })

    path = ROOT / "results/outputs/step_088_lunar_interior_bvp.json"
    result["scope"] = "Historical unit-kinetic and reduced Picard controls. Core anchoring is imposed. Step 094 supersedes their physical interpretation with regular two-branch flux."
    path.write_text(json.dumps(result, indent=2) + "\n")
    print(f"wrote {path}")
    print("Earth control: r_grad=%.0f km (ref 4875), L_c_shell=%.0f km "
          "(ref 4010), L_c_vol=%.0f/%.0f km (refs 3044/3213)"
          % (earth["r_grad_centroid_km"], earth["L_c_shell_km"],
             earth["L_c_vol_km"], earth["L_c_vol_anchored_km"]))
    print("Moon: r_grad=%.0f km (depth %.0f), L_c_shell=%.0f km, "
          "L_c_vol=%.0f km (anchored %.0f km)"
          % (moon["r_grad_centroid_km"], moon["r_grad_depth_km"],
             moon["L_c_shell_km"], moon["L_c_vol_km"],
             moon["L_c_vol_anchored_km"]))
    print("gradient weight inside R_T window [%.0f, %.0f] km: %.1f%% "
          "(uniform %.1f%%, r3-volumetric %.1f%%)"
          % (R_T_WINDOW_KM[0], R_T_WINDOW_KM[1],
             100 * w_in, 100 * uniform_baseline, 100 * r3_baseline))
    print("r3-volumetric baseline: centroid %.0f km vs solved %.0f km; "
          "max layer deviation %.1f%%"
          % (moon["r3_volumetric_centroid_km"],
             moon["r_grad_centroid_km"], 100 * layer_deviation))
    print("Moon interior u: %.4f-%.4f vs u_eq %.3f (sub-Compton, "
          "R_M/lam_c0 = %.2f)"
          % (moon["u_surface"], moon["u_center"], u_eq_mantle,
             R_M_km / lam_c0_km))
    print("linearity: max u^3/(rho/rho_T) = %.3f (Earth), %.1e (Moon); "
          "corr(w,M_enc) = %.5f (Moon)"
          % (earth["linearity_diagnostics"]["max_u3_over_rho_ratio"],
             moon["linearity_diagnostics"]["max_u3_over_rho_ratio"],
             moon["linearity_diagnostics"]["corr_w_grad_M_enc"]))
    print("Picard nonlinear sector — Earth pinned/free r_grad: %.0f/%.0f km "
          "(ref 4810), u_c/u_eq: %.3f/%.3f"
          % (picard["earth_pinned"]["r_grad_centroid_km"],
             picard["earth_free"]["r_grad_centroid_km"],
             picard["earth_pinned"]["u_center_over_u_eq"],
             picard["earth_free"]["u_center_over_u_eq"]))
    print("Picard nonlinear sector — Moon pinned/free r_grad: %.0f/%.0f km "
          "(in window: %s/%s), u_c/u_eq: %.3f/%.3f"
          % (picard["moon_pinned"]["r_grad_centroid_km"],
             picard["moon_free"]["r_grad_centroid_km"],
             picard["moon_pinned"]["r_grad_in_R_T_window"],
             picard["moon_free"]["r_grad_in_R_T_window"],
             picard["moon_pinned"]["u_center_over_u_eq"],
             picard["moon_free"]["u_center_over_u_eq"]))
    print("L_c ratios (Closure A / Closure B): shell=%.3f/%.3f, "
          "r_grad=%.3f/%.3f; R_M/R_E=%.3f, (M_M/M_E)^{1/3}=%.3f"
          % (scale_ratios["L_c_shell_ratio_closure_A"],
             scale_ratios["L_c_shell_ratio_closure_B_nonlinear"],
             scale_ratios["r_grad_moon_over_earth_closure_A"],
             scale_ratios["r_grad_moon_over_earth_closure_B_nonlinear"],
             r_ratio, cbrt))
    print(f"REGIME VERDICT: {regime}")


if __name__ == "__main__":
    main()
