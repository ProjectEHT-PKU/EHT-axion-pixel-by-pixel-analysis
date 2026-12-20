"""GRMHD response-state mixture likelihood for calibration-free modal inference.

Treats the unknown GRMHD accretion-flow response realization w as a discrete
nuisance parameter marginalized jointly with the unknown axion cloud phase psi_0
under a fixed total covariance C = C_obs + C_bg:

    L_mix(c) = sum_w pi_w * (1 / N_phi) sum_j exp(-chi2_w(c, psi_j) / 2).

Also computes conditional state weights, effective sample size N_eff(c), and
half-series time-stability splits without modifying the primary mean-template
pipeline.
"""
from __future__ import annotations

import numpy as np
from numpy.typing import NDArray
from scipy.linalg import solve_triangular
from scipy.special import logsumexp

from .posterior import normalized_posterior_cdf, posterior_upper_limit


def _normalize_weights(weights, count: int) -> NDArray[np.floating]:
    if weights is None:
        return np.full(count, 1.0 / count, dtype=float)
    w = np.asarray(weights, dtype=float)
    if w.ndim != 1 or len(w) != count or not np.isfinite(w).all() or np.any(w <= 0):
        raise ValueError("weights must be positive finite 1-D array matching state count")
    w = w / np.max(w)
    return w / np.sum(w)


def _cholesky_spd(covariance, size: int) -> NDArray[np.floating]:
    cov = np.asarray(covariance, dtype=float)
    if cov.shape != (size, size) or not np.isfinite(cov).all():
        raise ValueError(f"total_covariance must be finite with shape {(size, size)}")
    scale = float(np.max(np.abs(cov)))
    if scale and float(np.max(np.abs(cov - cov.T))) > 1e-10 * scale:
        raise ValueError("total_covariance must be symmetric")
    try:
        return np.linalg.cholesky(0.5 * (cov + cov.T))
    except np.linalg.LinAlgError as exc:
        raise ValueError("total_covariance must be strictly positive definite") from exc


def build_modal_complex_templates(
    daily_response: NDArray[np.complexfloating],
    contrast: NDArray[np.floating],
) -> NDArray[np.complexfloating]:
    """Apply temporal contrast matrix (K_t, 4) to daily modal response (N_states, 4, M).

    Returns complex modal contrast templates of shape (N_states, K_t * M).
    """
    resp = np.asarray(daily_response, dtype=np.complex128)
    h = np.asarray(contrast, dtype=float)
    if resp.ndim != 3 or resp.shape[1] != h.shape[1]:
        raise ValueError("daily_response must have shape (N_states, N_epochs, N_modes)")
    if h.ndim != 2 or not np.isfinite(h).all() or not np.isfinite(resp).all():
        raise ValueError("daily_response and contrast must be finite")
    contrasted = np.einsum("td,wdm->wtm", h, resp)
    return contrasted.reshape(resp.shape[0], h.shape[0] * resp.shape[2])


def _state_weights_and_ess(
    whitened_d: NDArray[np.floating],
    whitened_signals: NDArray[np.floating],
    log_weights: NDArray[np.floating],
    coupling: float,
) -> tuple[NDArray[np.floating], float, float]:
    """Return (conditional_weights, ess, log_likelihood) at a single coupling value."""
    log_p_norm = float(np.log(whitened_signals.shape[1]))
    diff = whitened_d[None, None, :] - float(coupling) * whitened_signals
    chi2 = np.einsum("wpd,wpd->wp", diff, diff)
    state_loglike = logsumexp(-0.5 * chi2, axis=1) - log_p_norm
    weighted_loglike = state_loglike + log_weights
    total_loglike = float(logsumexp(weighted_loglike))
    cond_weights = np.exp(weighted_loglike - total_loglike)
    ess = float(1.0 / np.sum(cond_weights**2))
    return cond_weights, ess, total_loglike


def evaluate_response_mixture(
    data_vector: NDArray[np.floating],
    total_covariance: NDArray[np.floating],
    complex_templates: NDArray[np.complexfloating],
    couplings: NDArray[np.floating],
    *,
    phase_count: int,
    credibility: float,
    prior: str,
    weights=None,
) -> dict:
    """Evaluate marginalized state + phase mixture likelihood and upper limit.

    complex_templates has shape (N_states, D), where a phase realization is
    Re(complex_templates * exp(i * psi)). All states share total_covariance (D, D).
    """
    d = np.asarray(data_vector, dtype=float)
    t_complex = np.asarray(complex_templates, dtype=np.complex128)
    c_grid = np.asarray(couplings, dtype=float)
    if d.ndim != 1 or not len(d) or not np.isfinite(d).all():
        raise ValueError("data_vector must be a nonempty finite 1-D array")
    dim = d.size
    if t_complex.ndim != 2 or t_complex.shape[1] != dim or not np.isfinite(t_complex).all():
        raise ValueError(f"complex_templates must be finite with shape (N_states, {dim})")
    if c_grid.ndim != 1 or len(c_grid) < 2 or not np.isfinite(c_grid).all():
        raise ValueError("couplings must be a finite 1-D array with >= 2 grid points")
    if int(phase_count) < 2:
        raise ValueError("phase_count must be >= 2")

    n_states = t_complex.shape[0]
    w = _normalize_weights(weights, n_states)
    log_w = np.log(w)
    chol = _cholesky_spd(total_covariance, dim)

    phases = np.linspace(0.0, 2.0 * np.pi, int(phase_count), endpoint=False)
    # Real signal templates: (N_states, phase_count, D)
    signals = np.real(t_complex[:, None, :] * np.exp(1j * phases)[None, :, None])
    whitened_d = solve_triangular(chol, d, lower=True, check_finite=False)
    whitened_signals = solve_triangular(
        chol, signals.reshape(-1, dim).T, lower=True, check_finite=False
    ).T.reshape(signals.shape)
    null_chi2 = float(whitened_d @ whitened_d)

    log_like = np.empty(len(c_grid), dtype=float)
    ess_grid = np.empty(len(c_grid), dtype=float)
    for idx, coupling in enumerate(c_grid):
        _, ess_val, ll_val = _state_weights_and_ess(
            whitened_d, whitened_signals, log_w, float(coupling)
        )
        log_like[idx] = ll_val
        ess_grid[idx] = ess_val

    density, cdf = normalized_posterior_cdf(c_grid, log_like, prior=prior)
    c95 = float(posterior_upper_limit(c_grid, log_like, credibility=credibility, prior=prior))

    cond_w_c95, ess_c95, _ = _state_weights_and_ess(whitened_d, whitened_signals, log_w, c95)
    sorted_w = np.sort(cond_w_c95)[::-1]
    top5 = float(np.sum(sorted_w[: min(5, n_states)]))

    return {
        "c95": c95,
        "log10_c95": float(np.log10(c95)),
        "couplings": c_grid.copy(),
        "log_likelihood": log_like,
        "posterior_density": density,
        "posterior_cdf": cdf,
        "null_chi2": null_chi2,
        "null_chi2_dof": null_chi2 / dim,
        "state_count": int(n_states),
        "ess_grid": ess_grid,
        "ess_at_c95": ess_c95,
        "ess_fraction_at_c95": ess_c95 / n_states,
        "top1_weight_at_c95": float(sorted_w[0]),
        "top5_weight_at_c95": top5,
        "state_weights_at_c95": cond_w_c95,
        "ess_is_weight_concentration_not_independent_samples": True,
    }
