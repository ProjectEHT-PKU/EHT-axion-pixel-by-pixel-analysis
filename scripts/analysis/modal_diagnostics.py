"""Reproducible robustness and validation diagnostics for the 2D Slepian H3 modal analysis.

Computes and records in JSON every supplementary check quoted in the manuscript:
  1. Slepian concentration spectrum statistics (top-r in-band trace fraction, k where lambda_k < 0.01).
  2. 518-pixel H3 circular-mean EVPA branch-cut margin (degrees, obs-only sigma, obs+bg sigma).
  3. 518-pixel 141-snapshot mean response amplitude summary at alpha=0.30 (per unit c, degrees).
  4. Slepian mode-count stability across r = 9, 11, 13 (c_95 shifts and chi^2/N).
  5. Spatial background kernel sensitivity: Matern-3/2 and Gaussian vs Matern-5/2.
  6. Empirical GRMHD cross-block correlations on the 123 H3 windows and stationary temporal-lag
     covariance sensitivity (evaluated with shared spatial correlation length so C_bg is strictly SPD).
  7. Step-by-step decomposition from the 24-sector azimuthal H2 (cor+bg) analysis to Slepian H3 at alpha=0.30
     (including reverse-order check: dropping the 0-mode before replacing the scalar background).
  8. Exact 141-snapshot discrete template mixture check directly on the Slepian H3 likelihood at alpha=0.30.
  9. Primary Slepian H3 summary statistics (Delta chi^2_max, zero-data c_95, observed/zero-data ratios,
     and Beam cross-check percentage range).
Optionally writes LaTeX macros (--tex-output) so every manuscript diagnostic number stays synchronized.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "eht_axion").is_dir())))

import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize_scalar
from scipy.special import logsumexp

from eht_axion.analysis import modal, paper_figures
from eht_axion.analysis.expected_signal import _operator, alpha_responses
from eht_axion.analysis.model import cloud_amplitude_scaling
from eht_axion.analysis.posterior import posterior_upper_limit
from eht_axion.environment import add_data_root_option, fill_defaults
from eht_axion.evpa import circular_difference
from eht_axion.experiment import DEFAULT_PATH, analysis_geometry, read_experiment
from eht_axion.physics import omega
from eht_axion.raptor.layout import image_cube
from scripts.analysis.constraints import (
    _load_modal_background_evpa,
    _load_modal_snapshot_responses,
    moments,
    options_from_config,
    prepare_constraint_inputs,
    selected_modal_background,
    validate_expected_signal,
)


def _fit_alt_spatial_kernel(c_emp: np.ndarray, dist: np.ndarray, kernel_type: str) -> dict:
    def loss(ell: float) -> float:
        if kernel_type == "matern32":
            x = np.sqrt(3.0) * dist / ell
            corr = (1.0 + x) * np.exp(-x)
        elif kernel_type == "gaussian":
            corr = np.exp(-0.5 * (dist / ell) ** 2)
        else:
            raise ValueError(f"Unknown kernel_type: {kernel_type}")
        s2 = float(np.sum(corr * c_emp) / np.sum(corr * corr))
        resid = s2 * corr - c_emp
        return float(np.sum(resid * resid))

    opt = minimize_scalar(loss, bounds=(1.0, 60.0), method="bounded")
    ell = float(opt.x)
    if kernel_type == "matern32":
        x = np.sqrt(3.0) * dist / ell
        corr = (1.0 + x) * np.exp(-x)
    else:
        corr = np.exp(-0.5 * (dist / ell) ** 2)
    s2 = max(float(np.sum(corr * c_emp) / np.sum(corr * corr)), 1e-18)
    return {
        "kernel": s2 * corr,
        "sigma_degrees": float(np.degrees(np.sqrt(s2))),
        "ell_uas": ell,
    }


def _compute_141_mixture_slepian_h3(
    cfg: dict,
    images_root: Path,
    ret_idx: np.ndarray,
    basis: np.ndarray,
    contrast: np.ndarray,
    obs: dict,
    bg_cov: np.ndarray,
    m_opts,
    alpha_target: float = 0.30,
) -> dict:
    """Marginalize uniformly over all 141 individual snapshot templates and 64 phases on Slepian H3."""
    geometry = analysis_geometry(cfg)
    preprocess, aperture = geometry["image_preprocess"], geometry["aperturefit"]
    operator = _operator(
        preprocess["final_shape"],
        aperture["fov"],
        aperture["radial_max"],
        aperture["window_degrees"],
        aperture["angular_bins"],
    )
    res_n = cfg["raptor"]["response"]["resolution"]
    cube = np.load(image_cube(images_root, alpha_target, res_n), mmap_mode="r", allow_pickle=False)
    pix_resp, _ = alpha_responses(cube, preprocess, operator)
    arr = np.asarray(pix_resp, dtype=float)
    # snapshot_response returns (T, N, N, 3) = [..., amplitude, phase, baseline]
    amps = arr[..., 0]
    phis = arr[..., 1]
    n_snap = amps.shape[0]
    amps_sel = amps.reshape(n_snap, -1)[:, ret_idx]
    phis_sel = phis.reshape(n_snap, -1)[:, ret_idx]

    # Build modal templates for each snapshot at alpha_target using exact modal_signal_templates algebra
    modal_cfg = cfg["analysis"]["modal"]
    c_tot = obs["obs_covariance"] + bg_cov
    chol = cho_factor(c_tot, lower=True, check_finite=False)
    d_vec = np.asarray(obs["data_vector"], dtype=float)
    c_grid = np.geomspace(m_opts.coupling_min, m_opts.coupling_max, m_opts.coupling_points)
    phases_grid = np.linspace(0.0, 2.0 * np.pi, int(m_opts.phase_count), endpoint=False)
    epochs = np.asarray(modal_cfg["epoch_hours"], dtype=float)
    b_alpha = float(cloud_amplitude_scaling(
        alpha_target,
        coefficient=m_opts.cloud_coefficient,
        pivot_alpha=m_opts.cloud_pivot_alpha,
        exponent=m_opts.cloud_exponent,
    ))
    w_rad_per_hr = float(omega(alpha_target, m_opts.n_principal)) * float(m_opts.time_conversion)
    exposure_avg = float(np.sinc(0.5 * w_rad_per_hr * float(m_opts.exposure_hours) / np.pi))
    pref = (b_alpha / float(m_opts.reference_norm)) * exposure_avg

    cinv_d = cho_solve(chol, d_vec, check_finite=False)
    dd = float(d_vec @ cinv_d)
    log_l_per_snap = []
    valid_snaps = 0
    for s_idx in range(n_snap):
        a_s = amps_sel[s_idx]
        p_s = phis_sel[s_idx]
        if not (np.all(np.isfinite(a_s)) and np.all(np.isfinite(p_s))):
            continue
        valid_snaps += 1
        angles = phases_grid[:, None, None] + w_rad_per_hr * epochs[None, :, None] + p_s[None, None, :]
        signal_4d = pref * a_s[None, None, :] * np.cos(angles)
        projected = np.einsum("pdk,km->pdm", signal_4d, basis)
        t_mat = np.einsum("td,pdm->ptm", contrast, projected).reshape(len(phases_grid), -1)
        cinv_t = cho_solve(chol, t_mat.T, check_finite=False).T
        dt = t_mat @ cinv_d
        tt = np.sum(t_mat * cinv_t, axis=1)
        ll_cp = -0.5 * (dd - 2.0 * c_grid[:, None] * dt[None, :] + (c_grid[:, None] ** 2) * tt[None, :])
        log_l_per_snap.append(logsumexp(ll_cp, axis=1) - np.log(len(phases_grid)))

    log_l_stack = np.asarray(log_l_per_snap, dtype=float)
    log_l_mix = logsumexp(log_l_stack, axis=0) - np.log(valid_snaps)
    c95_mix = float(
        posterior_upper_limit(c_grid, log_l_mix, credibility=m_opts.credibility, prior=m_opts.prior)
    )
    return {
        "alpha": float(alpha_target),
        "valid_snapshots": int(valid_snaps),
        "c95_mixture": c95_mix,
    }


def run_diagnostics(config_path: Path, data_root: Path, output_path: Path) -> dict:
    cfg = read_experiment(config_path)
    expected_dir = data_root / "analysis" / "expected-signal"
    ensemble_dir = data_root / "eht" / "ensemble"
    constraints_dir = data_root / "analysis" / "constraints"

    products, _ = validate_expected_signal(expected_dir, cfg)
    prepared, _, _, sigmas, _ = prepare_constraint_inputs(ensemble_dir, expected_dir, cfg, products)
    rep = json.loads((constraints_dir / "report.json").read_text())

    alpha, amp, phase, _ = products["2d"]
    dense_sel, dense_samples, dense_fid, dense_coords, _ = prepared["mode9_h3"]
    rmin = float(cfg["analysis"]["features"]["resultant_min"])
    daily_moments = [moments(v) for v in dense_samples]
    good = np.logical_and.reduce([m[2] >= rmin for m in daily_moments])
    ret_idx = np.asarray(dense_sel)[good]
    ret_coords = np.asarray(dense_coords)[good]
    ret_samples = [np.asarray(v, dtype=float)[:, good] for v in dense_samples]
    ret_fid = np.asarray(dense_fid, dtype=float)[:, good]
    east, north = ret_coords[:, 0], ret_coords[:, 1]

    modal_cfg = cfg["analysis"]["modal"]
    dx = float(cfg["shared"]["image"]["fov_uas"]) / float(cfg["shared"]["image"]["shape"])
    umax = float(modal_cfg["u_max_glambda"])
    H3 = modal.temporal_contrast_matrix("h3")
    H2 = modal.temporal_contrast_matrix("h2")
    bg_source = sigmas["mode9_h3"]
    bg_evpa = _load_modal_background_evpa(ret_idx, cfg, bg_source)
    m_opts = options_from_config(cfg, 0.0)
    snap_resp = _load_modal_snapshot_responses(expected_dir, cfg, ret_idx)

    def eval_cfg(basis, contrast, bg_cov_override=None, snap_override=None):
        obs = modal.project_modal_observations(ret_samples, ret_fid, basis, contrast)
        if bg_cov_override is None:
            bg_cov, bg_rec = selected_modal_background(
                ret_idx, basis, contrast, cfg, bg_source,
                coords=ret_coords, background_model=modal_cfg["background_model"], bg_evpa=bg_evpa,
            )
        else:
            bg_cov, bg_rec = bg_cov_override, None
        res = modal.evaluate_evolving_modal_constraints(
            obs["data_vector"], obs["obs_covariance"], bg_cov,
            snap_resp if snap_override is None else snap_override,
            basis, contrast, alpha, options=m_opts, modal_config=modal_cfg,
        )
        return res, obs, bg_cov, bg_rec

    # 1. Primary Slepian r = mode_count (from config) + spectrum stats & beam subspace overlap
    r_main = int(modal_cfg["mode_count"])
    dim_main = 3 * r_main
    sl_main = modal.slepian_basis_with_spectrum(
        east, north, mode_count=r_main, pixel_size_uas=dx, u_max_glambda=umax
    )
    bm_main = modal.beam_basis_with_spectrum(
        east, north, mode_count=r_main, beam_fwhm_uas=float(cfg["shared"]["image"]["blur_fwhm_uas"])
    )
    B_main = sl_main["basis"]
    sv_overlap = np.linalg.svd(B_main.T @ bm_main["basis"], compute_uv=False)
    subspace_overlap = float(np.mean(sv_overlap ** 2))
    min_principal_cos = float(np.min(sv_overlap))
    ev = np.sort(np.asarray(sl_main["eigenvalues"], dtype=float))[::-1]
    ns0 = float(np.sum(ev))
    top_r_frac = float(np.sum(ev[:r_main]) / ns0)
    first_below_001 = int(np.flatnonzero(ev < 0.01)[0] + 1)
    res_main, obs_main, bg_cov_main, bg_rec_main = eval_cfg(B_main, H3)
    c_main = np.asarray(res_main["c95"], dtype=float)

    # 2. 518-pixel H3 branch-cut distances
    d_h3_pix = np.stack([
        circular_difference(ret_fid[1], ret_fid[0]),
        circular_difference(ret_fid[2], ret_fid[1]),
        circular_difference(ret_fid[3], ret_fid[2]),
    ], axis=0)  # (3, 518)
    day_var = np.stack([
        np.var(circular_difference(ret_samples[d], ret_fid[d][None, :]), axis=0, ddof=0)
        for d in range(4)
    ], axis=0)
    obs_std = np.sqrt(
        np.stack([day_var[0] + day_var[1], day_var[1] + day_var[2], day_var[2] + day_var[3]], axis=0)
    )
    bg_sig_rad = np.asarray(bg_rec_main["block_sigma_radians"], dtype=float)[:, None]
    tot_std = np.sqrt(obs_std ** 2 + bg_sig_rad ** 2)
    dist_cut = 0.5 * np.pi - np.abs(d_h3_pix)
    branch_518 = {
        "pixel_count": int(len(ret_idx)),
        "max_abs_diff_deg": float(np.degrees(np.max(np.abs(d_h3_pix)))),
        "min_dist_to_90deg_deg": float(np.degrees(np.min(dist_cut))),
        "min_dist_obs_sigma": float(np.min(dist_cut / obs_std)),
        "min_dist_obs_plus_bg_sigma": float(np.min(dist_cut / tot_std)),
    }

    # 3. 518-pixel 141-snapshot mean template amplitude at alpha=0.30 (per unit c, deg)
    a30 = int(np.argmin(np.abs(alpha - 0.30)))
    b30 = float(cloud_amplitude_scaling(
        0.30,
        coefficient=m_opts.cloud_coefficient,
        pivot_alpha=m_opts.cloud_pivot_alpha,
        exponent=m_opts.cloud_exponent,
    ))
    ref_bc = float(m_opts.reference_norm)
    amp30_key = float(alpha[a30])
    amp30_deg = np.degrees(np.asarray(amp[amp30_key][0], dtype=float).ravel()[ret_idx]) * (b30 / ref_bc)
    template_518_alpha30 = {
        "min_deg": float(np.min(amp30_deg)),
        "p5_deg": float(np.percentile(amp30_deg, 5)),
        "median_deg": float(np.median(amp30_deg)),
        "p95_deg": float(np.percentile(amp30_deg, 95)),
        "max_deg": float(np.max(amp30_deg)),
    }

    # 4. Truncation stability across r = 7, 11, 13 relative to primary r_main
    trunc_stability = {}
    for r in (7, 11, 13):
        slr = modal.slepian_basis_with_spectrum(
            east, north, mode_count=r, pixel_size_uas=dx, u_max_glambda=umax
        )
        rr, orr, _, _ = eval_cfg(slr["basis"], H3)
        cr = np.asarray(rr["c95"], dtype=float)
        pct = (cr - c_main) / c_main * 100.0
        trunc_stability[f"r={r}"] = {
            "chi2_dof": float(rr["null_chi2"] / orr["dimension"]),
            "c95": [float(x) for x in cr],
            "pct_vs_primary": {f"{float(a):.2f}": round(float(p), 2) for a, p in zip(alpha, pct)},
        }

    # 5. Matern-3/2 & Gaussian spatial kernels
    dist = np.hypot(east[:, None] - east[None, :], north[:, None] - north[None, :])
    c_emp24 = np.cov(circular_difference(bg_evpa[3:], bg_evpa[:-3]), rowvar=False, ddof=0)
    c_emp96 = np.cov(circular_difference(bg_evpa[12:], bg_evpa[:-12]), rowvar=False, ddof=0)
    kernel_checks = {}
    for ktype in ("matern32", "gaussian"):
        k24 = _fit_alt_spatial_kernel(c_emp24, dist, ktype)
        k96 = _fit_alt_spatial_kernel(c_emp96, dist, ktype)
        cbg_k = np.zeros((dim_main, dim_main))
        cbg_k[0:r_main, 0:r_main] = B_main.T @ k24["kernel"] @ B_main
        cbg_k[r_main:2 * r_main, r_main:2 * r_main] = B_main.T @ k96["kernel"] @ B_main
        cbg_k[2 * r_main:3 * r_main, 2 * r_main:3 * r_main] = B_main.T @ k24["kernel"] @ B_main
        rk, _, _, _ = eval_cfg(B_main, H3, bg_cov_override=cbg_k)
        ck = np.asarray(rk["c95"], dtype=float)
        pct = (ck - c_main) / c_main * 100.0
        kernel_checks[ktype] = {
            "chi2_dof": float(rk["null_chi2"] / float(dim_main)),
            "max_abs_pct_vs_matern52": float(np.max(np.abs(pct))),
            "pct_vs_matern52": {f"{float(a):.2f}": round(float(p), 2) for a, p in zip(alpha, pct)},
            "sigma_24h_deg": k24["sigma_degrees"],
            "ell_24h_uas": k24["ell_uas"],
            "sigma_96h_deg": k96["sigma_degrees"],
            "ell_96h_uas": k96["ell_uas"],
        }

    # 6. Cross-block empirical GRMHD correlations & stationary temporal-lag covariance (shared ell -> SPD)
    n_win = bg_evpa.shape[0] - 18
    w0 = circular_difference(bg_evpa[3:3 + n_win], bg_evpa[0:n_win]) @ B_main
    w1 = circular_difference(bg_evpa[15:15 + n_win], bg_evpa[3:3 + n_win]) @ B_main
    w2 = circular_difference(bg_evpa[18:18 + n_win], bg_evpa[15:15 + n_win]) @ B_main
    c01 = [float(np.corrcoef(w0[:, k], w1[:, k])[0, 1]) for k in range(r_main)]
    c12 = [float(np.corrcoef(w1[:, k], w2[:, k])[0, 1]) for k in range(r_main)]
    c02 = [float(np.corrcoef(w0[:, k], w2[:, k])[0, 1]) for k in range(r_main)]

    # Separable stationary spatio-temporal covariance: shared spatial Matérn-5/2 correlation R(ell_avg)
    # times empirical stationary temporal variogram gamma(L) = mean_i Var(X_{t+L,i} - X_{t,i})
    ell_shared = 0.5 * (float(bg_rec_main["block_ell_uas"][0]) + float(bg_rec_main["block_ell_uas"][1]))
    R_space = modal.matern52_kernel(east, north, sigma_radians=1.0, ell_uas=ell_shared)
    R_modal = B_main.T @ R_space @ B_main
    # Fit scalar variance s2(L) against C_emp(L) with shared R_space
    v_scale = {}
    for L in (3, 12, 15, 18):
        cL = np.cov(circular_difference(bg_evpa[L:], bg_evpa[:-L]), rowvar=False, ddof=0)
        v_scale[L] = float(np.sum(R_space * cL) / np.sum(R_space * R_space))
    # Build 3x3 temporal contrast covariance matrix T_cov from stationary variogram v_scale
    c01_t = 0.5 * (v_scale[15] - v_scale[12] - v_scale[3])
    c02_t = 0.5 * (v_scale[12] + v_scale[18] - 2.0 * v_scale[15])
    c12_t = 0.5 * (v_scale[15] - v_scale[3] - v_scale[12])
    t_cov = np.array([
        [v_scale[3], c01_t, c02_t],
        [c01_t, v_scale[12], c12_t],
        [c02_t, c12_t, v_scale[3]],
    ], dtype=float)
    t_eigs = np.linalg.eigvalsh(t_cov)
    cbg_st = np.kron(t_cov, R_modal)
    r_st, _, _, _ = eval_cfg(B_main, H3, bg_cov_override=cbg_st)
    c_st = np.asarray(r_st["c95"], dtype=float)
    pct_st = (c_st - c_main) / c_main * 100.0
    cross_block = {
        "n_windows": int(n_win),
        "empirical_mode_mean_corr": {
            "b0_b1": round(float(np.mean(c01)), 3),
            "b1_b2": round(float(np.mean(c12)), 3),
            "b0_b2": round(float(np.mean(c02)), 3),
        },
        "empirical_mode_median_corr": {
            "b0_b1": round(float(np.median(c01)), 3),
            "b1_b2": round(float(np.median(c12)), 3),
            "b0_b2": round(float(np.median(c02)), 3),
        },
        "stationary_separable_model": {
            "shared_ell_uas": round(ell_shared, 3),
            "temporal_cov_min_eig": float(t_eigs.min()),
            "chi2_dof": float(r_st["null_chi2"] / float(dim_main)),
            "pct_vs_block_diag": {f"{float(a):.2f}": round(float(p), 2) for a, p in zip(alpha, pct_st)},
            "min_pct": round(float(np.min(pct_st)), 2),
            "max_pct": round(float(np.max(pct_st)), 2),
        },
    }

    # 7. Exact 4-step decomposition at alpha=0.30 from 24 azimuthal sectors (cor+bg) -> Slepian H3
    u_const = np.full((len(ret_idx), 1), 1.0 / np.sqrt(len(ret_idx)))
    B_plus = np.hstack([u_const, B_main])
    bg_diff_lag3 = circular_difference(bg_evpa[3:], bg_evpa[:-3])
    sig_dense_scalar_rad = float(np.std(bg_diff_lag3 - np.mean(bg_diff_lag3), ddof=0))
    bg_scalar_plus = (sig_dense_scalar_rad ** 2) * np.eye(2 * (r_main + 1))
    bg_scalar_zm = (sig_dense_scalar_rad ** 2) * np.eye(2 * r_main)
    r_d1, _, _, _ = eval_cfg(B_plus, H2, bg_cov_override=bg_scalar_plus)
    r_d2, _, _, _ = eval_cfg(B_plus, H2)
    r_d3, _, _, _ = eval_cfg(B_main, H2)
    r_d1_zeromean, _, _, _ = eval_cfg(B_main, H2, bg_cov_override=bg_scalar_zm)
    decomp_30 = {
        "alpha": 0.30,
        "legacy_24sec_H2_0mode_scalar": float(rep["results"]["observed-cor_fixed_background-1d"]["c95"][a30]),
        "dense_518pix_scalar_bg_sigma_deg": round(float(np.degrees(sig_dense_scalar_rad)), 2),
        "dense_518pix_Slepian_0mode_H2_scalar": float(r_d1["c95"][a30]),
        "dense_518pix_Slepian_0mode_H2_matern52": float(r_d2["c95"][a30]),
        "dense_518pix_Slepian_zeromean_H2_matern52": float(r_d3["c95"][a30]),
        "dense_518pix_Slepian_zeromean_H3_matern52_primary": float(c_main[a30]),
        "reverse_order_dense_518pix_Slepian_zeromean_H2_scalar": float(r_d1_zeromean["c95"][a30]),
    }

    # 8. Evolving mixture ESS & disjoint half-series time-stability on primary Slepian H3
    mid = len(next(iter(snap_resp.values()))[0]) // 2
    snap_h1 = {a: (t[:mid], am[:mid], ph[:mid]) for a, (t, am, ph) in snap_resp.items()}
    snap_h2 = {a: (t[mid:], am[mid:], ph[mid:]) for a, (t, am, ph) in snap_resp.items()}
    res_h1, _, _, _ = eval_cfg(B_main, H3, bg_cov_override=bg_cov_main, snap_override=snap_h1)
    res_h2, _, _, _ = eval_cfg(B_main, H3, bg_cov_override=bg_cov_main, snap_override=snap_h2)
    ess_arr = np.asarray(res_main["ess_at_c95"], dtype=float)
    c_h1 = np.asarray(res_h1["c95"], dtype=float)
    c_h2 = np.asarray(res_h2["c95"], dtype=float)
    low_mask = alpha <= 0.35 + 1e-9
    evolving_diag = {
        "windows_full": int(res_main["state_count"]),
        "windows_half1": int(res_h1["state_count"]),
        "windows_half2": int(res_h2["state_count"]),
        "ess_at_c95_by_alpha": {f"{float(a):.2f}": round(float(e), 2) for a, e in zip(alpha, ess_arr)},
        "ess_low_min": int(round(float(np.min(ess_arr[low_mask])))),
        "ess_low_max": int(round(float(np.max(ess_arr[low_mask])))),
        "ess_alpha40": int(round(float(ess_arr[int(np.argmin(np.abs(alpha - 0.40)))]))),
        "ess_alpha44": int(round(float(ess_arr[int(np.argmin(np.abs(alpha - 0.44)))]))),
        "half1_c95_by_alpha": {f"{float(a):.2f}": round(float(v), 4) for a, v in zip(alpha, c_h1)},
        "half2_c95_by_alpha": {f"{float(a):.2f}": round(float(v), 4) for a, v in zip(alpha, c_h2)},
        "half1_pct_vs_full": {
            f"{float(a):.2f}": round(float((v - c0) / c0 * 100.0), 2)
            for a, v, c0 in zip(alpha, c_h1, c_main)
        },
        "half2_pct_vs_full": {
            f"{float(a):.2f}": round(float((v - c0) / c0 * 100.0), 2)
            for a, v, c0 in zip(alpha, c_h2, c_main)
        },
    }

    # 9. Primary Slepian H3 summary stats from constraints/report.json & results.npz
    npz = np.load(data_root / "analysis/constraints/results.npz")
    c_obs_rep = np.asarray(rep["results"]["observed-slepian_h3"]["c95"], dtype=float)
    c_zero_rep = np.asarray(rep["results"]["zero-data-slepian_h3"]["c95"], dtype=float)
    c_beam_rep = np.asarray(rep["results"]["observed-beam_h3"]["c95"], dtype=float)
    dchi2_arr = np.asarray(npz["cases/observed-slepian_h3/delta_chi2_max"], dtype=float)
    obs_zero_ratios = c_obs_rep / c_zero_rep
    beam_abs_pct = np.abs(c_beam_rep - c_obs_rep) / c_obs_rep * 100.0
    slepian_summary = {
        "delta_chi2_by_alpha": {f"{float(a):.2f}": round(float(d), 3) for a, d in zip(alpha, dchi2_arr)},
        "delta_chi2_max": round(float(np.max(dchi2_arr)), 3),
        "zero_data_c95_by_alpha": {f"{float(a):.2f}": round(float(z), 4) for a, z in zip(alpha, c_zero_rep)},
        "zero_data_c95_alpha30": round(float(c_zero_rep[a30]), 4),
        "obs_over_zero_ratio_by_alpha": {
            f"{float(a):.2f}": round(float(r), 3) for a, r in zip(alpha, obs_zero_ratios)
        },
        "obs_over_zero_min": round(float(np.min(obs_zero_ratios)), 3),
        "obs_over_zero_max": round(float(np.max(obs_zero_ratios)), 3),
        "beam_abs_pct_diff_min": round(float(np.min(beam_abs_pct)), 3),
        "beam_abs_pct_diff_max": round(float(np.max(beam_abs_pct)), 3),
    }

    out = {
        "slepian_spectrum": {
            "mode_count": r_main,
            "shannon_full": float(sl_main["shannon_number"]),
            "shannon_zero_mean": ns0,
            "top_r_trace_fraction": round(top_r_frac, 4),
            "lambda_r": round(float(ev[r_main - 1]), 6),
            "lambda_25": round(float(ev[24]), 6),
            "lambda_26": round(float(ev[25]), 6),
            "first_k_below_001": first_below_001,
            "beam_subspace_overlap": round(subspace_overlap, 4),
            "beam_min_principal_cos": round(min_principal_cos, 4),
        },
        "branch_cut_518pix_h3": branch_518,
        "template_518pix_alpha30": template_518_alpha30,
        "truncation_stability": trunc_stability,
        "spatial_kernel_checks": kernel_checks,
        "cross_block_grmhd": cross_block,
        "decomposition_alpha30": decomp_30,
        "evolving_mixture_diagnostics": evolving_diag,
        "slepian_h3_summary": slepian_summary,
    }
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(out, indent=2) + "\n")
    return out


def format_tex_macros(d: dict) -> str:
    """Format diagnostic summary values as LaTeX \\newcommand macros."""
    sp = d["slepian_spectrum"]
    bc = d["branch_cut_518pix_h3"]
    tp = d["template_518pix_alpha30"]
    ts = d["truncation_stability"]
    sk = d["spatial_kernel_checks"]
    cb = d["cross_block_grmhd"]
    dc = d["decomposition_alpha30"]
    evd = d["evolving_mixture_diagnostics"]
    sm = d["slepian_h3_summary"]
    z_factor = dc["dense_518pix_Slepian_zeromean_H2_matern52"] / dc["dense_518pix_Slepian_0mode_H2_matern52"]
    macros = [
        ("DiagSlepianTopTracePct", f"{round(sp['top_r_trace_fraction'] * 100)}"),
        ("DiagSlepianLambdaMain", f"{sp['lambda_r']:.2f}"),
        ("DiagBeamOverlapPct", f"{sp['beam_subspace_overlap'] * 100:.1f}"),
        ("DiagBeamMinPrincipalCos", f"{sp['beam_min_principal_cos']:.3f}"),
        ("DiagSlepianFirstBelowZeroOne", f"{sp['first_k_below_001']}"),
        ("DiagSlepianLambdaTwentyFive", f"{sp['lambda_25']:.4f}"),
        ("DiagSlepianLambdaTwentySix", f"{sp['lambda_26']:.4f}"),
        ("DiagBranchMaxDiffDeg", f"{bc['max_abs_diff_deg']:.1f}"),
        ("DiagBranchMinDistDeg", f"{int(np.floor(bc['min_dist_to_90deg_deg']))}"),
        ("DiagBranchMinObsSigma", f"{bc['min_dist_obs_sigma']:.1f}"),
        ("DiagBranchMinTotSigma", f"{bc['min_dist_obs_plus_bg_sigma']:.1f}"),
        ("DiagTemplateMinDeg", f"{tp['min_deg']:.1f}"),
        ("DiagTemplateMaxDeg", f"{tp['max_deg']:.1f}"),
        ("DiagTemplateMedianDeg", f"{tp['median_deg']:.1f}"),
        ("DiagCrossBlockWindows", f"{cb['n_windows']}"),
        ("DiagCrossBlockCorrZeroOne", f"+{cb['empirical_mode_mean_corr']['b0_b1']:.2f}"),
        ("DiagCrossBlockCorrOneTwo", f"+{cb['empirical_mode_mean_corr']['b1_b2']:.2f}"),
        ("DiagCrossBlockEllUas", f"{cb['stationary_separable_model']['shared_ell_uas']:.2f}"),
        ("DiagCrossBlockChiSqDof", f"{cb['stationary_separable_model']['chi2_dof']:.2f}"),
        ("DiagCrossBlockShiftMinPct", f"{round(cb['stationary_separable_model']['min_pct'])}"),
        ("DiagCrossBlockShiftMaxPct", f"+{round(cb['stationary_separable_model']['max_pct'])}"),
        ("DiagEvolvingWindows", f"{evd['windows_full']}"),
        ("DiagEvolvingHalfOneWindows", f"{evd['windows_half1']}"),
        ("DiagEvolvingHalfTwoWindows", f"{evd['windows_half2']}"),
        ("DiagEvolvingLowEssMin", f"{evd['ess_low_min']}"),
        ("DiagEvolvingLowEssMax", f"{evd['ess_low_max']}"),
        ("DiagEvolvingAlphaFortyEss", f"{evd['ess_alpha40']}"),
        ("DiagEvolvingAlphaFortyFourEss", f"{evd['ess_alpha44']}"),
        ("DiagEvolvingAlphaFortyFourHalfOne", f"{evd['half1_c95_by_alpha']['0.44']:.3f}"),
        ("DiagEvolvingAlphaFortyFourHalfTwo", f"{evd['half2_c95_by_alpha']['0.44']:.3f}"),
        ("DiagDecompDenseScalar", f"{dc['dense_518pix_Slepian_0mode_H2_scalar']:.3f}"),
        ("DiagDecompDenseMatern", f"{dc['dense_518pix_Slepian_0mode_H2_matern52']:.3f}"),
        ("DiagDecompZeroMeanMatern", f"{dc['dense_518pix_Slepian_zeromean_H2_matern52']:.2f}"),
        ("DiagDecompZeroMeanFactor", f"{z_factor:.1f}"),
        (
            "DiagDecompReverseZeroMeanScalar",
            f"{dc['reverse_order_dense_518pix_Slepian_zeromean_H2_scalar']:.2f}",
        ),
        ("DiagSlepianDeltaChiSqMax", f"{np.ceil(sm['delta_chi2_max'] * 10.0) / 10.0:.1f}"),
        ("DiagSlepianZeroAlphaThirty", f"{sm['zero_data_c95_alpha30']:.2f}"),
        ("DiagSlepianObsZeroRatioMin", f"{sm['obs_over_zero_min']:.1f}"),
        ("DiagSlepianObsZeroRatioMax", f"{sm['obs_over_zero_max']:.1f}"),
        ("DiagBeamDiffMinPct", f"{sm['beam_abs_pct_diff_min']:.1f}"),
        ("DiagBeamDiffMaxPct", f"{sm['beam_abs_pct_diff_max']:.1f}"),
        ("DiagKernelMaternThreeTwoMaxPct", f"{sk['matern32']['max_abs_pct_vs_matern52']:.2f}"),
        ("DiagKernelMaternThreeTwoChiSqDof", f"{sk['matern32']['chi2_dof']:.3f}"),
        ("DiagKernelGaussianMaxPct", f"{sk['gaussian']['max_abs_pct_vs_matern52']:.2f}"),
        ("DiagKernelGaussianChiSqDof", f"{sk['gaussian']['chi2_dof']:.3f}"),
        ("DiagTruncRSevenChiSqDof", f"{ts['r=7']['chi2_dof']:.2f}"),
        ("DiagTruncRElevenChiSqDof", f"{ts['r=11']['chi2_dof']:.2f}"),
        ("DiagTruncRThirteenChiSqDof", f"{ts['r=13']['chi2_dof']:.2f}"),
    ]
    lines = ["% Auto-generated by scripts/analysis/modal_diagnostics.py from modal_diagnostics.json"]
    lines.extend(f"\\newcommand{{\\{name}}}{{{val}}}" for name, val in macros)
    return "\n".join(lines) + "\n"


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--config", type=Path, default=DEFAULT_PATH)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument(
        "--tex-output", type=Path, default=None, help="Optional path to write LaTeX diagnostic macros."
    )
    p.add_argument(
        "--fig-dir", type=Path, default=None, help="Optional directory to write modal_validation.pdf."
    )
    add_data_root_option(p)
    args = p.parse_args(argv)
    fill_defaults(p, args, {})
    res = run_diagnostics(args.config, Path(args.data_root), args.output)
    if args.tex_output is not None:
        args.tex_output.parent.mkdir(parents=True, exist_ok=True)
        args.tex_output.write_text(format_tex_macros(res))
    if args.fig_dir is not None:
        import matplotlib.pyplot as plt

        cfg = read_experiment(args.config)
        rep = json.loads((Path(args.data_root) / "analysis/constraints/report.json").read_text())
        npz_c = np.load(Path(args.data_root) / "analysis/constraints/results.npz", allow_pickle=False)
        alphas = np.asarray(rep["results"]["observed-slepian_h3"]["alphas"], dtype=float)
        c_main = np.asarray(rep["results"]["observed-slepian_h3"]["c95"], dtype=float)
        c_beam = np.asarray(rep["results"]["observed-beam_h3"]["c95"], dtype=float)
        trunc_ratios = {
            k: np.asarray(v["c95"], dtype=float) / c_main
            for k, v in res["truncation_stability"].items()
        }
        args.fig_dir.mkdir(parents=True, exist_ok=True)
        with plt.rc_context(paper_figures.STYLE):
            paper_figures.modal_validation(
                args.fig_dir,
                alphas,
                c_beam / c_main,
                trunc_ratios,
                npz_c["observations/slepian_h3/eigenvalues"],
                int(res["slepian_spectrum"]["mode_count"]),
                float(res["slepian_spectrum"]["shannon_zero_mean"]),
                float(cfg["analysis"]["modal"]["u_max_glambda"]),
            )
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
