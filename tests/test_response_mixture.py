"""Unit and regression tests for GRMHD response-state mixture likelihood."""
from __future__ import annotations

import numpy as np
import pytest
from scipy.linalg import cho_factor, cho_solve
from scipy.special import logsumexp

from eht_axion.analysis.modal import temporal_contrast_matrix
from eht_axion.analysis.posterior import posterior_upper_limit
from eht_axion.analysis.response_mixture import (
    build_modal_complex_templates,
    evaluate_response_mixture,
)
from eht_axion.analysis.response_sampling import response_days, valid_window_starts


def _synthetic_problem(seed: int = 7):
    rng = np.random.default_rng(seed)
    dim = 12
    a = rng.standard_normal((dim, dim))
    cov = a @ a.T / dim + 0.2 * np.eye(dim)
    data = 0.1 * rng.standard_normal(dim)
    couplings = np.geomspace(1.0 / 137.0, 100.0, 60)
    return rng, data, cov, couplings


def test_single_template_matches_mean_template_likelihood():
    rng, data, cov, couplings = _synthetic_problem(11)
    t_complex = 0.05 * (rng.standard_normal((1, data.size)) + 1j * rng.standard_normal((1, data.size)))
    res = evaluate_response_mixture(
        data, cov, t_complex, couplings, phase_count=64, credibility=0.95, prior="log-uniform"
    )
    # Direct evaluation using the modal.py quadratic form
    phases = np.linspace(0.0, 2.0 * np.pi, 64, endpoint=False)
    templates = np.real(t_complex[0][None, :] * np.exp(1j * phases)[:, None])
    cf = cho_factor(cov, lower=True)
    c0 = float(data @ cho_solve(cf, data))
    cinv_t = cho_solve(cf, templates.T)
    tp = np.sum(templates.T * cinv_t, axis=0)
    dt = data @ cinv_t
    q_grid = np.maximum(
        c0 - 2.0 * couplings[:, None] * dt[None, :] + (couplings[:, None] ** 2) * tp[None, :], 0.0
    )
    ll_ref = logsumexp(-0.5 * q_grid, axis=1) - np.log(64)
    c95_ref = float(posterior_upper_limit(couplings, ll_ref, credibility=0.95, prior="log-uniform"))
    np.testing.assert_allclose(res["log_likelihood"], ll_ref, atol=1e-12, rtol=1e-12)
    assert res["c95"] == pytest.approx(c95_ref, rel=1e-12)
    assert res["ess_at_c95"] == pytest.approx(1.0, rel=1e-12)


def test_projection_commutes_with_exposure_integration():
    rng = np.random.default_rng(42)
    n_snap, n_pix, n_modes = 30, 25, 4
    times = np.arange(n_snap, dtype=float) * 8.893
    epochs = np.array([0.0, 24.0, 120.0, 144.0])
    exposure, w = 6.0, 0.04
    z_pix = 0.05 * (rng.standard_normal((n_snap, n_pix)) + 1j * rng.standard_normal((n_snap, n_pix)))
    basis, _ = np.linalg.qr(rng.standard_normal((n_pix, n_modes)))
    starts = valid_window_starts(times, epochs, exposure)
    contrast = temporal_contrast_matrix("h3")

    # Project first, then integrate
    fr1, ev1 = response_days(times, z_pix @ basis, starts, epochs, w, exposure)
    t_fr1 = build_modal_complex_templates(fr1, contrast)
    t_ev1 = build_modal_complex_templates(ev1, contrast)

    # Integrate in pixel space first, then project
    fr_pix, ev_pix = response_days(times, z_pix, starts, epochs, w, exposure)
    fr2 = np.einsum("wdk,km->wdm", fr_pix, basis)
    ev2 = np.einsum("wdk,km->wdm", ev_pix, basis)
    t_fr2 = build_modal_complex_templates(fr2, contrast)
    t_ev2 = build_modal_complex_templates(ev2, contrast)

    np.testing.assert_allclose(t_fr1, t_fr2, atol=1e-13, rtol=1e-13)
    np.testing.assert_allclose(t_ev1, t_ev2, atol=1e-13, rtol=1e-13)


def test_zero_coupling_likelihood_identical_across_methods():
    rng, data, cov, _ = _synthetic_problem(19)
    couplings = np.array([0.0, 0.5, 2.0])
    t1 = 0.04 * (rng.standard_normal((1, data.size)) + 1j * rng.standard_normal((1, data.size)))
    t2 = 0.04 * (rng.standard_normal((15, data.size)) + 1j * rng.standard_normal((15, data.size)))
    r1 = evaluate_response_mixture(
        data, cov, t1, couplings, phase_count=32, credibility=0.95, prior="uniform"
    )
    r2 = evaluate_response_mixture(
        data, cov, t2, couplings, phase_count=32, credibility=0.95, prior="uniform"
    )
    assert r1["log_likelihood"][0] == pytest.approx(r2["log_likelihood"][0], rel=1e-13, abs=1e-13)
    assert r2["ess_grid"][0] == pytest.approx(15.0, rel=1e-12)


def test_global_complex_phase_rotation_invariance():
    rng, data, cov, couplings = _synthetic_problem(23)
    t_base = 0.04 * (rng.standard_normal((10, data.size)) + 1j * rng.standard_normal((10, data.size)))
    # Exact invariance for grid-aligned phase shift at phase_count=64
    t_step = t_base * np.exp(1j * (7 * 2.0 * np.pi / 64.0))
    r_base = evaluate_response_mixture(
        data, cov, t_base, couplings, phase_count=64, credibility=0.95, prior="log-uniform"
    )
    r_step = evaluate_response_mixture(
        data, cov, t_step, couplings, phase_count=64, credibility=0.95, prior="log-uniform"
    )
    np.testing.assert_allclose(r_base["log_likelihood"], r_step["log_likelihood"], atol=1e-12, rtol=1e-12)
    assert r_base["c95"] == pytest.approx(r_step["c95"], rel=1e-12)
    # Arbitrary phase shift: c95 invariant within quadrature precision
    t_rot = t_base * np.exp(1j * 1.234567)
    r_rot = evaluate_response_mixture(
        data, cov, t_rot, couplings, phase_count=64, credibility=0.95, prior="log-uniform"
    )
    assert r_base["c95"] == pytest.approx(r_rot["c95"], rel=1e-6)
