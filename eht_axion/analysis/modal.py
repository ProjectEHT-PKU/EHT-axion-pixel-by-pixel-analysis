"""Dense 2D 9-mode calibration-free H3 analysis with empirical diagonal GRMHD background.

Implements the simplified calibration-free modal track alongside the legacy 1D/2D H2 track:
  1. 9 orthonormal zero-mean radial-azimuthal modes B_9 (B_9^T 1 = 0, B_9^T B_9 = I_9)
     evaluated on all valid concentrated bright-ring pixels (no pixel-stride thinning),
     giving exact invariance to arbitrary per-day global EVPA calibration offsets and
     static external Faraday rotation screens.
  2. H3 three-difference temporal operator (Apr 6-5, Apr 10-6, Apr 11-10; 27 dimensions)
     with exact analytical independent-day block covariance C_obs = H diag(C_d) H^T from
     per-day circular-mean EVPA differences and MC draw scatter.
  3. Per-mode, per-time-block empirical diagonal GRMHD background variance C_bg = diag(Var(W))
     estimated directly from multi-epoch windows in the no-axion GRMHD background cube.
  4. Same Bayesian log-uniform posterior upper limit c_95 as the legacy PRL pipeline, paired
     with the superradiance-model-independent observable limit g_{a gamma gamma}*a_max = b*c/(2*pi)
     in the paper Lagrangian convention L = -1/2 g_{a gamma gamma} a F F_tilde.
"""

from __future__ import annotations

from typing import Mapping

import numpy as np
from numpy.typing import NDArray
from scipy.linalg import cho_factor, cho_solve
from scipy.special import logsumexp
from scipy.stats import chi2

from ..evpa import circular_difference
from ..physics import omega
from .likelihood import LimitOptions
from .model import cloud_amplitude_scaling, interpolate_fit_parameters
from .posterior import model_independent_coupling_limit, posterior_upper_limit


def _contrast_pairs(contrast: NDArray[np.floating]) -> list[tuple[int, int]]:
    arr = np.asarray(contrast, dtype=float)
    if arr.ndim != 2 or arr.shape[1] != 4 or arr.shape[0] < 1:
        raise ValueError("contrast matrix must have shape (K_t, 4) with K_t >= 1")
    pairs = []
    for row in arr:
        neg = np.flatnonzero(row == -1.0)
        pos = np.flatnonzero(row == 1.0)
        zeros = np.flatnonzero(row == 0.0)
        if len(neg) != 1 or len(pos) != 1 or len(zeros) != 2:
            raise ValueError("each contrast row must have one -1, one +1, and two 0 entries")
        pairs.append((int(neg[0]), int(pos[0])))
    return pairs


def _validate_spd(matrix: NDArray[np.floating], name: str, size: int) -> tuple[NDArray[np.floating], bool]:
    arr = np.asarray(matrix, dtype=float)
    if arr.shape != (size, size) or not np.all(np.isfinite(arr)):
        raise ValueError(f"{name} must be finite with shape ({size}, {size})")
    if not np.allclose(arr, arr.T, rtol=1e-12, atol=1e-14):
        raise ValueError(f"{name} must be symmetric")
    try:
        return cho_factor(arr, lower=True, check_finite=False)
    except np.linalg.LinAlgError as exc:
        raise ValueError(f"{name} must be strictly positive definite") from exc


def temporal_contrast_matrix(temporal_scheme: str) -> NDArray[np.floating]:
    """Return the (K_t, 4) day-difference contrast matrix for 'h3' or 'h2'."""
    if temporal_scheme == "h3":
        return np.array(
            [[-1.0, 1.0, 0.0, 0.0], [0.0, -1.0, 1.0, 0.0], [0.0, 0.0, -1.0, 1.0]],
            dtype=float,
        )
    if temporal_scheme == "h2":
        return np.array(
            [[-1.0, 1.0, 0.0, 0.0], [0.0, 0.0, -1.0, 1.0]],
            dtype=float,
        )
    raise ValueError("temporal_scheme must be 'h3' or 'h2'")


def calibration_free_basis(
    east_uas: NDArray[np.floating],
    north_uas: NDArray[np.floating],
    *,
    basis: str,
) -> NDArray[np.floating]:
    """Construct orthonormal zero-mean spatial basis B (N_pix, M) with B^T B = I and B^T 1 = 0."""
    if basis != "mode9_cal_free":
        raise ValueError(f"Unsupported modal basis: {basis}")
    east = np.asarray(east_uas, dtype=float)
    north = np.asarray(north_uas, dtype=float)
    if (east.ndim != 1 or north.ndim != 1 or east.size != north.size
            or not np.all(np.isfinite(east)) or not np.all(np.isfinite(north))):
        raise ValueError("east_uas and north_uas must be matching finite 1-D arrays")
    if east.size <= 9:
        raise ValueError("mode9_cal_free requires strictly more than 9 valid ring pixels")
    r = np.hypot(east, north)
    phi = np.arctan2(east, north)
    raw = np.column_stack([
        np.cos(phi), np.sin(phi), np.cos(2.0 * phi), np.sin(2.0 * phi),
        r, r * np.cos(phi), r * np.sin(phi), r * np.cos(2.0 * phi), r * np.sin(2.0 * phi),
    ])
    centered = raw - raw.mean(axis=0, keepdims=True)
    scales = centered.std(axis=0, keepdims=True)
    if np.any(scales <= 0):
        raise ValueError("degenerate pixel geometry: zero variance in a raw basis column")
    standardized = centered / scales
    q, r_mat = np.linalg.qr(standardized, mode="reduced")
    diag = np.diag(r_mat)
    if np.any(np.abs(diag) <= 1e-12):
        raise ValueError("degenerate pixel geometry: rank-deficient 9-mode basis")
    signs = np.where(diag >= 0.0, 1.0, -1.0)
    return q * signs[None, :]


def project_modal_observations(
    samples: list[NDArray[np.floating]] | NDArray[np.floating],
    reference_evpa: NDArray[np.floating],
    basis: NDArray[np.floating],
    contrast: NDArray[np.floating],
) -> dict:
    """Project independent 4-day EVPA ensembles and circular-mean references onto modal contrasts.

    Computes per-day modal covariance C_d (ddof=0) after unwrapping draws around each day's
    reference EVPA map, then assembles the exact analytical independent-day contrast covariance
    ``C_obs = (H kron I_M) blkdiag(C_0, C_1, C_2, C_3) (H kron I_M)^T`` so no spurious cross-day
    Monte Carlo pairing noise enters off-diagonal blocks.
    """
    basis_arr = np.asarray(basis, dtype=float)
    if basis_arr.ndim != 2 or basis_arr.shape[0] < 2 or basis_arr.shape[1] < 1:
        raise ValueError("basis must be a 2-D array (N_pix, M)")
    n_pix, n_modes = basis_arr.shape
    contrast_arr = np.asarray(contrast, dtype=float)
    pairs = _contrast_pairs(contrast_arr)
    n_contrasts = len(pairs)
    total_dim = n_contrasts * n_modes

    if len(samples) != 4:
        raise ValueError("Exactly four day ensembles in order 95,96,100,101 required")
    day_arrays = [np.asarray(v, dtype=float) for v in samples]
    counts = [a.shape[0] for a in day_arrays]
    if (len(set(counts)) != 1 or counts[0] < 2
            or any(a.ndim != 2 or a.shape[1] != n_pix or not np.all(np.isfinite(a)) for a in day_arrays)):
        raise ValueError("samples must be 4 finite (K, N_pix) arrays with identical K >= 2")
    ref = np.asarray(reference_evpa, dtype=float)
    if ref.shape != (4, n_pix) or not np.all(np.isfinite(ref)):
        raise ValueError(f"reference_evpa must be finite with shape (4, {n_pix})")

    day_covs = []
    day_bias = []
    for d in range(4):
        resid = circular_difference(day_arrays[d], ref[d][None, :])
        proj = resid @ basis_arr
        bias = proj.mean(axis=0)
        centered = proj - bias[None, :]
        day_covs.append(centered.T @ centered / len(centered))
        day_bias.append(bias)

    obs_blocks = [circular_difference(ref[b], ref[a]) @ basis_arr for a, b in pairs]
    bias_blocks = [day_bias[b] - day_bias[a] for a, b in pairs]
    data_vector = np.concatenate(obs_blocks)
    boot_bias = np.concatenate(bias_blocks)
    boot_mean = data_vector + boot_bias

    obs_cov = np.zeros((total_dim, total_dim), dtype=float)
    for i in range(n_contrasts):
        for j in range(n_contrasts):
            block = np.zeros((n_modes, n_modes), dtype=float)
            for d in range(4):
                weight = contrast_arr[i, d] * contrast_arr[j, d]
                if weight != 0.0:
                    block += weight * day_covs[d]
            obs_cov[i * n_modes:(i + 1) * n_modes, j * n_modes:(j + 1) * n_modes] = block
    obs_cov = 0.5 * (obs_cov + obs_cov.T)
    _validate_spd(obs_cov, "modal obs_covariance", total_dim)
    eigs = np.linalg.eigvalsh(obs_cov)
    return {
        "data_vector": data_vector,
        "obs_covariance": obs_cov,
        "day_covariances": np.stack(day_covs),
        "bootstrap_mean": boot_mean,
        "bootstrap_bias": boot_bias,
        "mode_count": int(n_modes),
        "contrast_count": int(n_contrasts),
        "dimension": int(total_dim),
        "pixel_count": int(n_pix),
        "sample_count": int(counts[0]),
        "obs_eigenvalue_min": float(eigs[0]),
        "obs_condition_number": float(np.linalg.cond(obs_cov)),
    }


def diagonal_modal_background(
    background_evpa: NDArray[np.floating],
    basis: NDArray[np.floating],
    contrast: NDArray[np.floating],
    *,
    offsets_frames: list[int] | tuple[int, ...],
) -> dict:
    """Estimate per-mode, per-time-block empirical diagonal GRMHD background covariance."""
    bg = np.asarray(background_evpa, dtype=float)
    basis_arr = np.asarray(basis, dtype=float)
    if bg.ndim != 2 or not np.all(np.isfinite(bg)):
        raise ValueError("background_evpa must be a finite 2-D array (n_frames, N_pix)")
    if basis_arr.ndim != 2 or bg.shape[1] != basis_arr.shape[0]:
        raise ValueError("background_evpa pixel count differs from basis")
    n_frames = bg.shape[0]
    n_modes = basis_arr.shape[1]
    pairs = _contrast_pairs(contrast)
    n_contrasts = len(pairs)
    total_dim = n_contrasts * n_modes
    offsets = [int(v) for v in offsets_frames]
    if len(offsets) != 4 or offsets[0] != 0 or any(a >= b for a, b in zip(offsets, offsets[1:])):
        raise ValueError("offsets_frames must be 4 strictly increasing ints starting at 0")
    max_offset = max(offsets)
    n_win = n_frames - max_offset
    if n_win < 2:
        raise ValueError("not enough GRMHD background frames for the requested multi-epoch offsets")

    windows = np.empty((n_win, total_dim), dtype=float)
    for t0 in range(n_win):
        ep = [bg[t0 + off] for off in offsets]
        windows[t0] = np.concatenate([
            circular_difference(ep[b], ep[a]) @ basis_arr for a, b in pairs
        ])
    diag_var = np.var(windows, axis=0)
    if not np.all(np.isfinite(diag_var)) or np.any(diag_var <= 0.0):
        raise ValueError("nonpositive empirical diagonal background variance")
    c_bg = np.diag(diag_var)
    _validate_spd(c_bg, "modal bg_covariance", total_dim)
    block_mean_std = [
        float(np.sqrt(np.mean(diag_var[k * n_modes:(k + 1) * n_modes])))
        for k in range(n_contrasts)
    ]
    return {
        "covariance": c_bg,
        "diagonal_variance": diag_var,
        "block_mean_std_radians": block_mean_std,
        "offsets_frames": offsets,
        "window_count": int(n_win),
        "bg_eigenvalue_min": float(np.min(diag_var)),
        "bg_condition_number": float(np.max(diag_var) / np.min(diag_var)),
    }


def modal_signal_templates(
    alpha: float,
    amplitude_parameters: Mapping[float, NDArray[np.floating]],
    phase_parameters: Mapping[float, NDArray[np.floating]],
    selected_indices: NDArray[np.integer],
    basis: NDArray[np.floating],
    contrast: NDArray[np.floating],
    *,
    epoch_hours: list[float] | tuple[float, ...],
    phase_count: int,
    time_conversion: float,
    exposure_hours: float,
    n_principal: int,
    reference_norm: float,
    cloud_coefficient: float,
    cloud_pivot_alpha: float,
    cloud_exponent: float,
) -> tuple[NDArray[np.floating], float]:
    """Return (modal_templates (phase_count, K_t * M), b_alpha) at unit coupling c=1."""
    basis_arr = np.asarray(basis, dtype=float)
    contrast_arr = np.asarray(contrast, dtype=float)
    indices = np.asarray(selected_indices, dtype=int)
    epochs = np.asarray(epoch_hours, dtype=float)
    if epochs.shape != (4,) or not np.all(np.isfinite(epochs)):
        raise ValueError("epoch_hours must contain 4 finite observing epoch midpoints")
    amp_full = interpolate_fit_parameters(alpha, amplitude_parameters, circular=False)
    phase_full = interpolate_fit_parameters(alpha, phase_parameters, circular=True)
    amp = amp_full[0].ravel()[indices]
    ph = phase_full[0].ravel()[indices]
    if amp.size != basis_arr.shape[0]:
        raise ValueError("selected_indices length differs from basis pixel count")
    b_alpha = float(cloud_amplitude_scaling(
        alpha, coefficient=cloud_coefficient, pivot_alpha=cloud_pivot_alpha, exponent=cloud_exponent,
    ))
    w_rad_per_hr = float(omega(alpha, n_principal)) * float(time_conversion)
    exposure_avg = float(np.sinc(0.5 * w_rad_per_hr * float(exposure_hours) / np.pi))
    pref = (b_alpha / float(reference_norm)) * exposure_avg
    phase_grid = np.linspace(0.0, 2.0 * np.pi, int(phase_count), endpoint=False)
    angles = phase_grid[:, None, None] + w_rad_per_hr * epochs[None, :, None] + ph[None, None, :]
    signal_4d = pref * amp[None, None, :] * np.cos(angles)  # (phase_count, 4, N_pix)
    projected = np.einsum("pdk,km->pdm", signal_4d, basis_arr)
    templates = np.einsum("td,pdm->ptm", contrast_arr, projected)
    return templates.reshape(int(phase_count), contrast_arr.shape[0] * basis_arr.shape[1]), b_alpha


def evaluate_modal_constraints(
    data_vector: NDArray[np.floating],
    obs_covariance: NDArray[np.floating],
    bg_covariance: NDArray[np.floating],
    amplitude: Mapping[float, NDArray[np.floating]],
    phase: Mapping[float, NDArray[np.floating]],
    selected_indices: NDArray[np.integer],
    basis: NDArray[np.floating],
    contrast: NDArray[np.floating],
    alphas,
    *,
    options: LimitOptions,
    modal_config: Mapping,
) -> dict:
    """Evaluate 9-mode H3 Bayesian upper limits on c and model-independent g_{a gamma gamma}*a_max."""
    alpha_grid = np.asarray(alphas, dtype=float)
    d = np.asarray(data_vector, dtype=float)
    size = d.size
    _validate_spd(obs_covariance, "obs_covariance", size)
    _validate_spd(bg_covariance, "bg_covariance", size)
    c_tot = np.asarray(obs_covariance, dtype=float) + np.asarray(bg_covariance, dtype=float)
    cf_tot = _validate_spd(c_tot, "total modal covariance", size)
    c0_tot = float(d @ cho_solve(cf_tot, d, check_finite=False))
    null_chi2_dof = c0_tot / size
    null_pvalue = float(chi2.sf(c0_tot, df=size))

    c_grid = np.geomspace(options.coupling_min, options.coupling_max, options.coupling_points)
    phase_count = int(options.phase_count)
    log_p_norm = float(np.log(phase_count))

    c95_list, ga_max_list, b_list, dchi2_list = [], [], [], []
    log_likes = np.empty((len(alpha_grid), len(c_grid)), dtype=float)

    for idx, alpha in enumerate(alpha_grid):
        templates, b_alpha = modal_signal_templates(
            float(alpha), amplitude, phase, selected_indices, basis, contrast,
            epoch_hours=modal_config["epoch_hours"],
            phase_count=phase_count,
            time_conversion=options.time_conversion,
            exposure_hours=options.exposure_hours,
            n_principal=options.n_principal,
            reference_norm=options.reference_norm,
            cloud_coefficient=options.cloud_coefficient,
            cloud_pivot_alpha=options.cloud_pivot_alpha,
            cloud_exponent=options.cloud_exponent,
        )
        cinv_t = cho_solve(cf_tot, templates.T, check_finite=False)
        tp = np.sum(templates.T * cinv_t, axis=0)
        dt = d @ cinv_t

        q_grid = np.maximum(
            c0_tot - 2.0 * c_grid[:, None] * dt[None, :] + (c_grid[:, None] ** 2) * tp[None, :],
            0.0,
        )
        ll = logsumexp(-0.5 * q_grid, axis=1) - log_p_norm
        log_likes[idx] = ll
        dchi2_max = float(max(0.0, c0_tot - float(np.min(q_grid))))
        c95 = float(posterior_upper_limit(
            c_grid, ll, credibility=options.credibility, prior=options.prior,
        ))
        ga_max = model_independent_coupling_limit(c95, b_alpha)["ga_max_rad"]

        c95_list.append(c95)
        ga_max_list.append(ga_max)
        b_list.append(b_alpha)
        dchi2_list.append(dchi2_max)

    c95_arr = np.asarray(c95_list, dtype=float)
    return {
        "alphas": alpha_grid.copy(),
        "couplings": c_grid,
        "log_likelihood": log_likes,
        "data_nonzero_truth": bool(np.any(d != 0.0)),
        "dimension": int(size),
        "null_chi2": float(c0_tot),
        "null_chi2_dof": float(null_chi2_dof),
        "null_pvalue": float(null_pvalue),
        "credibility": float(options.credibility),
        "prior": str(options.prior),
        "lagrangian_convention": "L = -1/2 g_{a gamma gamma} a F F_tilde (g*a_max = b*c/(2*pi) rad)",
        "c95": c95_arr,
        "log10_c95": np.log10(c95_arr),
        "ga_max_rad": np.asarray(ga_max_list, dtype=float),
        "b_alpha": np.asarray(b_list, dtype=float),
        "delta_chi2_max": np.asarray(dchi2_list, dtype=float),
    }
