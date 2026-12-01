"""Unit tests for dense 9-mode calibration-free H3, empirical diagonal background, and g*a_max limits."""
import numpy as np

from eht_axion.analysis.likelihood import LimitOptions
from eht_axion.analysis.modal import (
    calibration_free_basis,
    diagonal_modal_background,
    evaluate_modal_constraints,
    project_modal_observations,
    temporal_contrast_matrix,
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
