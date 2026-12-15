"""Unit tests for dense 9-mode calibration-free H3, empirical diagonal background, and g*a_max limits."""
import numpy as np

from eht_axion.analysis.likelihood import LimitOptions
from eht_axion.analysis.modal import (
    beam_basis_with_spectrum,
    calibration_free_basis,
    diagonal_modal_background,
    evaluate_modal_constraints,
    fit_matern52_kernel,
    matern52_kernel,
    matern52_modal_background,
    project_modal_observations,
    slepian_basis_with_spectrum,
    temporal_contrast_matrix,
    zero_mean_subspace,
)
from eht_axion.experiment import read_experiment


def _ring_pixels():
    angles = np.linspace(0.0, 2.0 * np.pi, 36, endpoint=False)
    radii = np.array([14.0, 20.0, 26.0, 32.0])
    r, phi = np.meshgrid(radii, angles, indexing="ij")
    east = (r * np.sin(phi)).ravel()
    north = (r * np.cos(phi)).ravel()
    return east, north


def _modal_config():
    return dict(read_experiment()["analysis"]["modal"])


def _limit_options(**overrides):
    base = dict(
        prior="log-uniform", credibility=0.95, coupling_points=120,
        coupling_min=1.0 / 137.0, coupling_max=1000.0, grmhd_sigma_degrees=2.0,
        phase_count=16, time_conversion=0.112411, exposure_hours=6.0,
        day_gap_hours=24.0, pair_separation_hours=120.0, n_principal=2,
        reference_norm=0.1, cloud_coefficient=0.03, cloud_pivot_alpha=0.05,
        cloud_exponent=1.75,
    )
    base.update(overrides)
    return LimitOptions(**base)


def test_calibration_free_basis_orthonormal_and_strictly_offset_invariant():
    east, north = _ring_pixels()
    basis = calibration_free_basis(east, north, basis="mode9_cal_free")
    assert basis.shape == (east.size, 9)
    np.testing.assert_allclose(basis.T @ basis, np.eye(9), atol=1e-13)
    np.testing.assert_allclose(basis.T @ np.ones(east.size), np.zeros(9), atol=1e-13)

    # Arbitrary per-day global EVPA calibration offsets must leave projected data and C_obs 100% invariant.
    rng = np.random.default_rng(7)
    n_pix, k_draws = east.size, 60
    fid = 0.2 * rng.standard_normal((4, n_pix))
    samples = [fid[d][None, :] + 0.05 * rng.standard_normal((k_draws, n_pix)) for d in range(4)]
    h3 = temporal_contrast_matrix("h3")
    base_obs = project_modal_observations(samples, fid, basis, h3)

    offsets = np.deg2rad([3.5, -11.2, 22.0, -6.8])
    shifted_fid = fid + offsets[:, None]
    shifted_samples = [samples[d] + offsets[d] for d in range(4)]
    shifted_obs = project_modal_observations(shifted_samples, shifted_fid, basis, h3)

    np.testing.assert_allclose(shifted_obs["data_vector"], base_obs["data_vector"], atol=1e-12)
    np.testing.assert_allclose(shifted_obs["obs_covariance"], base_obs["obs_covariance"], atol=1e-12)
    assert base_obs["dimension"] == 27 and base_obs["obs_eigenvalue_min"] > 0


def test_independent_day_h3_covariance_is_exact_block_tridiagonal():
    east, north = _ring_pixels()
    basis = calibration_free_basis(east, north, basis="mode9_cal_free")
    h3 = temporal_contrast_matrix("h3")
    rng = np.random.default_rng(11)
    n_pix, k_draws = east.size, 200
    fid = np.zeros((4, n_pix))
    indep = [0.04 * rng.standard_normal((k_draws, n_pix)) for _ in range(4)]

    obs = project_modal_observations(indep, fid, basis, h3)
    cov = obs["obs_covariance"]
    day_covs = obs["day_covariances"]
    # Exact analytical block-tridiagonal structure: (0,2) block is identically zero (no MC pairing noise).
    np.testing.assert_allclose(cov[:9, 18:], np.zeros((9, 9)), atol=1e-15)
    np.testing.assert_allclose(cov[18:, :9], np.zeros((9, 9)), atol=1e-15)
    np.testing.assert_allclose(cov[:9, :9], day_covs[0] + day_covs[1], atol=1e-14)
    np.testing.assert_allclose(cov[:9, 9:18], -day_covs[1], atol=1e-14)
    np.testing.assert_allclose(cov[9:18, 9:18], day_covs[1] + day_covs[2], atol=1e-14)
    np.testing.assert_allclose(cov[9:18, 18:], -day_covs[2], atol=1e-14)
    np.testing.assert_allclose(cov[18:, 18:], day_covs[2] + day_covs[3], atol=1e-14)


def test_diagonal_modal_background_captures_larger_4day_variance():
    east, north = _ring_pixels()
    basis = calibration_free_basis(east, north, basis="mode9_cal_free")
    h3 = temporal_contrast_matrix("h3")
    rng = np.random.default_rng(99)
    n_frames, n_pix = 90, east.size
    latent = np.zeros((n_frames, 9))
    for t in range(1, n_frames):
        latent[t] = 0.85 * latent[t - 1] + 0.08 * rng.standard_normal(9)
    bg_evpa = latent @ basis.T + 0.01 * rng.standard_normal((n_frames, n_pix))

    bg = diagonal_modal_background(bg_evpa, basis, h3, offsets_frames=[0, 3, 15, 18])
    cov = bg["covariance"]
    assert cov.shape == (27, 27)
    assert bg["bg_eigenvalue_min"] > 0
    np.testing.assert_allclose(cov, np.diag(np.diag(cov)), atol=1e-15)
    # 4-day middle block (index 1) has strictly larger variance than the 1-day blocks under AR(1).
    assert bg["block_mean_std_radians"][1] > bg["block_mean_std_radians"][0]
    assert bg["block_mean_std_radians"][1] > bg["block_mean_std_radians"][2]


def test_modal_constraints_log_uniform_and_model_independent_limit():
    east, north = _ring_pixels()
    basis = calibration_free_basis(east, north, basis="mode9_cal_free")
    h3 = temporal_contrast_matrix("h3")
    n_pix = east.size
    selected = np.arange(n_pix)
    amplitude = {0.30: np.stack([np.abs(basis[:, 0]).reshape(12, 12) + 0.2, np.zeros((12, 12))])}
    phase = {0.30: np.zeros((2, 12, 12))}

    obs_cov = 0.2 * np.eye(27)
    bg_cov = 0.3 * np.eye(27)
    d_zero = np.zeros(27)
    modal_cfg = _modal_config()
    opts_1 = _limit_options(cloud_coefficient=0.03)
    opts_2 = _limit_options(cloud_coefficient=0.06, prior="uniform", coupling_min=1e-4, coupling_points=400)
    opts_3 = _limit_options(cloud_coefficient=0.03, prior="uniform", coupling_min=1e-4, coupling_points=400)

    res_logu = evaluate_modal_constraints(
        d_zero, obs_cov, bg_cov, amplitude, phase, selected, basis, h3, [0.30],
        options=opts_1, modal_config=modal_cfg,
    )
    assert res_logu["null_chi2"] == 0.0 and res_logu["data_nonzero_truth"] is False
    assert res_logu["prior"] == "log-uniform"
    np.testing.assert_allclose(
        res_logu["ga_max_rad"],
        res_logu["b_alpha"] * res_logu["c95"] / (2.0 * np.pi),
        rtol=1e-14,
    )
    # Under scale-invariant uniform prior, doubling b(alpha) halves c95 and leaves ga_max_rad invariant.
    res_u1 = evaluate_modal_constraints(
        d_zero, obs_cov, bg_cov, amplitude, phase, selected, basis, h3, [0.30],
        options=opts_3, modal_config=modal_cfg,
    )
    res_u2 = evaluate_modal_constraints(
        d_zero, obs_cov, bg_cov, amplitude, phase, selected, basis, h3, [0.30],
        options=opts_2, modal_config=modal_cfg,
    )
    np.testing.assert_allclose(res_u2["c95"], 0.5 * res_u1["c95"], rtol=2e-2)
    np.testing.assert_allclose(res_u2["ga_max_rad"], res_u1["ga_max_rad"], rtol=2e-2)


def test_slepian_and_beam_bases_orthonormal_zero_mean_and_shannon_exact():
    east, north = _ring_pixels()
    n_pix = east.size
    q_sub = zero_mean_subspace(n_pix)
    assert q_sub.shape == (n_pix, n_pix - 1)
    np.testing.assert_allclose(q_sub.T @ q_sub, np.eye(n_pix - 1), atol=1e-13)
    np.testing.assert_allclose(q_sub.T @ np.ones(n_pix), np.zeros(n_pix - 1), atol=1e-13)

    dx_uas = 1.875
    u_max = 8.3
    slep = slepian_basis_with_spectrum(
        east, north, mode_count=11, pixel_size_uas=dx_uas, u_max_glambda=u_max,
    )
    b_slep = slep["basis"]
    assert b_slep.shape == (n_pix, 11)
    np.testing.assert_allclose(b_slep.T @ b_slep, np.eye(11), atol=1e-13)
    np.testing.assert_allclose(b_slep.T @ np.ones(n_pix), np.zeros(11), atol=1e-13)
    dx_rad = np.deg2rad(dx_uas / (3600.0 * 1e6))
    expected_shannon = n_pix * (dx_rad ** 2) * np.pi * ((u_max * 1e9) ** 2)
    np.testing.assert_allclose(slep["shannon_number"], expected_shannon, rtol=1e-13)
    assert np.all(np.diff(slep["eigenvalues"]) <= 1e-12)
    assert slep["eigenvalues"][0] > slep["cutoff_eigenvalue"] > 0.0

    # Wrapper returns identical basis
    b_wrap = calibration_free_basis(
        east, north, basis="slepian_cal_free", mode_count=11,
        pixel_size_uas=dx_uas, u_max_glambda=u_max,
    )
    np.testing.assert_allclose(b_wrap, b_slep, atol=1e-15)

    beam = beam_basis_with_spectrum(east, north, mode_count=11, beam_fwhm_uas=19.0)
    b_beam = beam["basis"]
    assert b_beam.shape == (n_pix, 11)
    np.testing.assert_allclose(b_beam.T @ b_beam, np.eye(11), atol=1e-13)
    np.testing.assert_allclose(b_beam.T @ np.ones(n_pix), np.zeros(11), atol=1e-13)
    assert np.all(np.diff(beam["eigenvalues"]) <= 1e-12)
    b_beam_wrap = calibration_free_basis(
        east, north, basis="beam_cal_free", mode_count=11, beam_fwhm_uas=19.0,
    )
    np.testing.assert_allclose(b_beam_wrap, b_beam, atol=1e-15)


def test_matern52_kernel_recovery_and_strict_orthogonal_rotation_invariance():
    east, north = _ring_pixels()
    n_pix = east.size
    true_sigma = np.deg2rad(4.0)
    true_ell = 9.0
    k_true = matern52_kernel(east, north, sigma_radians=true_sigma, ell_uas=true_ell)
    rng = np.random.default_rng(2026)
    chol = np.linalg.cholesky(k_true + 1e-12 * np.eye(n_pix))
    draws = (chol @ rng.standard_normal((n_pix, 4000))).T
    fit = fit_matern52_kernel(draws, east, north)
    assert abs(fit["sigma_degrees"] - 4.0) < 0.25
    assert abs(fit["ell_uas"] - true_ell) < 0.8
    assert fit["frobenius_r2"] > 0.95

    # Build a synthetic AR(1) background cube with spatial Matern-5/2 correlation.
    n_frames = 80
    bg_evpa = np.zeros((n_frames, n_pix))
    for t in range(1, n_frames):
        bg_evpa[t] = 0.85 * bg_evpa[t - 1] + 0.4 * (chol @ rng.standard_normal(n_pix))

    b_slep = calibration_free_basis(
        east, north, basis="slepian_cal_free", mode_count=11,
        pixel_size_uas=1.875, u_max_glambda=8.3,
    )
    h3 = temporal_contrast_matrix("h3")
    bg_res = matern52_modal_background(
        bg_evpa, east, north, b_slep, h3, offsets_frames=[0, 3, 15, 18],
    )
    assert bg_res["covariance"].shape == (33, 33)
    assert bg_res["bg_eigenvalue_min"] > 0
    assert bg_res["block_sigma_degrees"][1] > bg_res["block_sigma_degrees"][0]
    assert bg_res["block_lags"] == [3, 12, 3]

    # Strict O(11) orthogonal rotation invariance of full likelihood & c95 under Slepian + Matern-5/2.
    q_rot, _ = np.linalg.qr(rng.standard_normal((11, 11)))
    b_rot = b_slep @ q_rot
    fid = 0.1 * rng.standard_normal((4, n_pix))
    samples = [fid[d][None, :] + 0.04 * rng.standard_normal((80, n_pix)) for d in range(4)]
    obs_1 = project_modal_observations(samples, fid, b_slep, h3)
    obs_2 = project_modal_observations(samples, fid, b_rot, h3)
    bg_2 = matern52_modal_background(
        bg_evpa, east, north, b_rot, h3, offsets_frames=[0, 3, 15, 18],
    )
    selected = np.arange(n_pix)
    amplitude = {0.30: np.stack([np.abs(b_slep[:, 0]).reshape(12, 12) + 0.2, np.zeros((12, 12))])}
    phase = {0.30: np.zeros((2, 12, 12))}
    modal_cfg = _modal_config()
    opts = _limit_options()
    res_1 = evaluate_modal_constraints(
        obs_1["data_vector"], obs_1["obs_covariance"], bg_res["covariance"],
        amplitude, phase, selected, b_slep, h3, [0.30], options=opts, modal_config=modal_cfg,
    )
    res_2 = evaluate_modal_constraints(
        obs_2["data_vector"], obs_2["obs_covariance"], bg_2["covariance"],
        amplitude, phase, selected, b_rot, h3, [0.30], options=opts, modal_config=modal_cfg,
    )
    np.testing.assert_allclose(res_2["null_chi2"], res_1["null_chi2"], rtol=1e-11)
    np.testing.assert_allclose(res_2["c95"], res_1["c95"], rtol=1e-11)
    np.testing.assert_allclose(res_2["ga_max_rad"], res_1["ga_max_rad"], rtol=1e-11)
