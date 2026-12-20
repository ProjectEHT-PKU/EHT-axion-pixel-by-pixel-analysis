"""Dense 2D calibration-free H3 modal analysis with bandlimited bases and GRMHD backgrounds.

Implements the calibration-free modal track alongside the legacy 1D/2D H2 track:
  1. Orthonormal zero-mean spatial bases B (B^T 1 = 0, B^T B = I_M) on all valid concentrated
     bright-ring pixels (no pixel-stride thinning), giving exact invariance to arbitrary
     per-day global EVPA calibration offsets and static external Faraday rotation screens:
       - ``slepian_cal_free`` (primary): 2D Landau-Pollak-Slepian bandlimited eigenbasis
         maximizing Fourier energy inside the EHT Earth baseline disk ||u|| <= u_max.
       - ``beam_cal_free`` (control): Gaussian restoring-beam kernel eigenbasis matched to
         shared.image.blur_fwhm_uas.
       - ``mode9_cal_free`` (reference): 9 orthonormal low-order radial-azimuthal modes.
  2. H3 three-difference temporal operator (Apr 6-5, Apr 10-6, Apr 11-10) with exact
     analytical independent-day block covariance C_obs = H diag(C_d) H^T from per-day
     circular-mean EVPA differences and MC draw scatter.
  3. Astrophysical GRMHD background covariance C_bg estimated directly from the no-axion
     GRMHD background cube:
       - ``matern52`` (primary): stationary isotropic 4-parameter Matern-5/2 coordinate-
         distance kernel fitted per unique lag via Frobenius projection and projected as
         B^T K_lag B (strictly O(r)-rotation invariant and cross-dimensionally consistent).
       - ``diagonal`` (reference): per-mode, per-time-block empirical diagonal variance.
  4. Same Bayesian log-uniform posterior upper limit c_95 as the legacy PRL pipeline, paired
     with the superradiance-model-independent observable limit g_{a gamma gamma}*a_max = b*c/(2*pi)
     in the paper Lagrangian convention L = -1/2 g_{a gamma gamma} a F F_tilde.
"""

from __future__ import annotations

from typing import Mapping

import numpy as np
from numpy.typing import NDArray
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize_scalar
from scipy.special import j1, logsumexp
from scipy.stats import chi2

from ..evpa import circular_difference
from ..physics import omega
from .likelihood import LimitOptions
from .model import cloud_amplitude_scaling, interpolate_fit_parameters
from .posterior import model_independent_coupling_limit, posterior_upper_limit
from .response_mixture import build_modal_complex_templates, evaluate_response_mixture
from .response_sampling import response_days, valid_window_starts

_UAS_TO_RAD = float(np.deg2rad(1.0 / (3600.0 * 1e6)))
_FWHM_TO_SIGMA = float(1.0 / (2.0 * np.sqrt(2.0 * np.log(2.0))))
_SQRT5 = float(np.sqrt(5.0))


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


def _validate_coordinates(
    east_uas: NDArray[np.floating],
    north_uas: NDArray[np.floating],
) -> tuple[NDArray[np.floating], NDArray[np.floating]]:
    east = np.asarray(east_uas, dtype=float)
    north = np.asarray(north_uas, dtype=float)
    if (east.ndim != 1 or north.ndim != 1 or east.size != north.size or east.size < 2
            or not np.all(np.isfinite(east)) or not np.all(np.isfinite(north))):
        raise ValueError("east_uas and north_uas must be matching finite 1-D arrays with >= 2 pixels")
    return east, north


def _pairwise_distance_uas(
    east_uas: NDArray[np.floating],
    north_uas: NDArray[np.floating],
) -> NDArray[np.floating]:
    east, north = _validate_coordinates(east_uas, north_uas)
    return np.hypot(east[:, None] - east[None, :], north[:, None] - north[None, :])


def _fix_column_signs(matrix: NDArray[np.floating]) -> NDArray[np.floating]:
    """Deterministic eigenvector sign convention: largest-magnitude element per column is positive."""
    out = np.asarray(matrix, dtype=float).copy()
    if out.ndim != 2 or out.shape[0] == 0:
        return out
    idx = np.argmax(np.abs(out), axis=0)
    vals = out[idx, np.arange(out.shape[1])]
    signs = np.where(vals < 0.0, -1.0, 1.0)
    return out * signs[None, :]


def zero_mean_subspace(n_pix: int) -> NDArray[np.floating]:
    """Return an orthonormal (n_pix, n_pix - 1) basis Q for the zero-mean subspace 1^T Q = 0."""
    n = int(n_pix)
    if n < 2:
        raise ValueError("zero_mean_subspace requires n_pix >= 2")
    u0 = np.full(n, 1.0 / np.sqrt(n), dtype=float)
    e0 = np.zeros(n, dtype=float)
    e0[0] = 1.0
    v = u0 - e0
    # Householder reflector mapping u0 <-> e0; columns 1..n-1 span u0^perp exactly.
    q_full = np.eye(n, dtype=float) - 2.0 * np.outer(v, v) / float(np.dot(v, v))
    return q_full[:, 1:]


def slepian_concentration_operator(
    east_uas: NDArray[np.floating],
    north_uas: NDArray[np.floating],
    *,
    pixel_size_uas: float,
    u_max_glambda: float,
) -> NDArray[np.floating]:
    """Exact discrete 2D Landau-Pollak-Slepian Bessel J_1 operator for ||u|| <= u_max."""
    dx_uas = float(pixel_size_uas)
    u_max_gl = float(u_max_glambda)
    if not np.isfinite(dx_uas) or dx_uas <= 0.0:
        raise ValueError("pixel_size_uas must be finite and positive")
    if not np.isfinite(u_max_gl) or u_max_gl <= 0.0:
        raise ValueError("u_max_glambda must be finite and positive")
    dist_rad = _pairwise_distance_uas(east_uas, north_uas) * _UAS_TO_RAD
    dx_rad = dx_uas * _UAS_TO_RAD
    u_max = u_max_gl * 1e9
    with np.errstate(divide="ignore", invalid="ignore"):
        op = (dx_rad ** 2) * (u_max * j1(2.0 * np.pi * u_max * dist_rad) / dist_rad)
    diag_val = (dx_rad ** 2) * np.pi * (u_max ** 2)
    op = np.where(dist_rad == 0.0, diag_val, op)
    return 0.5 * (op + op.T)


def beam_kernel_operator(
    east_uas: NDArray[np.floating],
    north_uas: NDArray[np.floating],
    *,
    beam_fwhm_uas: float,
) -> NDArray[np.floating]:
    """Gaussian restoring-beam kernel matrix G_ij = exp(-d_ij^2 / (2 sigma_beam^2))."""
    fwhm = float(beam_fwhm_uas)
    if not np.isfinite(fwhm) or fwhm <= 0.0:
        raise ValueError("beam_fwhm_uas must be finite and positive")
    sigma_uas = fwhm * _FWHM_TO_SIGMA
    dist_uas = _pairwise_distance_uas(east_uas, north_uas)
    op = np.exp(-0.5 * (dist_uas / sigma_uas) ** 2)
    return 0.5 * (op + op.T)


def slepian_basis_with_spectrum(
    east_uas: NDArray[np.floating],
    north_uas: NDArray[np.floating],
    *,
    mode_count: int,
    pixel_size_uas: float,
    u_max_glambda: float,
) -> dict:
    """Compute the top-r zero-mean 2D Slepian eigenbasis and full in-band energy spectrum."""
    east, north = _validate_coordinates(east_uas, north_uas)
    n_pix = east.size
    r = int(mode_count)
    if r < 1 or r >= n_pix:
        raise ValueError(f"mode_count must satisfy 1 <= mode_count < n_pix ({n_pix}), got {r}")
    op = slepian_concentration_operator(
        east, north, pixel_size_uas=pixel_size_uas, u_max_glambda=u_max_glambda,
    )
    q_sub = zero_mean_subspace(n_pix)
    op_sub = q_sub.T @ op @ q_sub
    op_sub = 0.5 * (op_sub + op_sub.T)
    eigvals, eigvecs = np.linalg.eigh(op_sub)
    eigvals = eigvals[::-1]
    eigvecs = eigvecs[:, ::-1]
    basis = _fix_column_signs(q_sub @ eigvecs[:, :r])
    return {
        "basis": basis,
        "eigenvalues": eigvals,
        "shannon_number": float(np.trace(op)),
        "demeaned_shannon_number": float(np.trace(op_sub)),
        "mode_count": r,
        "pixel_size_uas": float(pixel_size_uas),
        "u_max_glambda": float(u_max_glambda),
        "cutoff_eigenvalue": float(eigvals[r - 1]),
    }


def beam_basis_with_spectrum(
    east_uas: NDArray[np.floating],
    north_uas: NDArray[np.floating],
    *,
    mode_count: int,
    beam_fwhm_uas: float,
) -> dict:
    """Compute the top-r zero-mean Gaussian beam kernel eigenbasis and spectrum."""
    east, north = _validate_coordinates(east_uas, north_uas)
    n_pix = east.size
    r = int(mode_count)
    if r < 1 or r >= n_pix:
        raise ValueError(f"mode_count must satisfy 1 <= mode_count < n_pix ({n_pix}), got {r}")
    op = beam_kernel_operator(east, north, beam_fwhm_uas=beam_fwhm_uas)
    q_sub = zero_mean_subspace(n_pix)
    op_sub = q_sub.T @ op @ q_sub
    op_sub = 0.5 * (op_sub + op_sub.T)
    eigvals, eigvecs = np.linalg.eigh(op_sub)
    eigvals = eigvals[::-1]
    eigvecs = eigvecs[:, ::-1]
    basis = _fix_column_signs(q_sub @ eigvecs[:, :r])
    return {
        "basis": basis,
        "eigenvalues": eigvals,
        "mode_count": r,
        "beam_fwhm_uas": float(beam_fwhm_uas),
        "beam_sigma_uas": float(beam_fwhm_uas) * _FWHM_TO_SIGMA,
        "cutoff_eigenvalue": float(eigvals[r - 1]),
    }


def calibration_free_basis(
    east_uas: NDArray[np.floating],
    north_uas: NDArray[np.floating],
    *,
    basis: str,
    mode_count: int | None = None,
    pixel_size_uas: float | None = None,
    u_max_glambda: float | None = None,
    beam_fwhm_uas: float | None = None,
) -> NDArray[np.floating]:
    """Construct orthonormal zero-mean spatial basis B (N_pix, M) with B^T B = I and B^T 1 = 0."""
    east, north = _validate_coordinates(east_uas, north_uas)
    if basis == "slepian_cal_free":
        if mode_count is None or pixel_size_uas is None or u_max_glambda is None:
            raise ValueError("slepian_cal_free requires mode_count, pixel_size_uas, and u_max_glambda")
        return slepian_basis_with_spectrum(
            east, north, mode_count=mode_count,
            pixel_size_uas=pixel_size_uas, u_max_glambda=u_max_glambda,
        )["basis"]
    if basis == "beam_cal_free":
        if mode_count is None or beam_fwhm_uas is None:
            raise ValueError("beam_cal_free requires mode_count and beam_fwhm_uas")
        return beam_basis_with_spectrum(
            east, north, mode_count=mode_count, beam_fwhm_uas=beam_fwhm_uas,
        )["basis"]
    if basis != "mode9_cal_free":
        raise ValueError(f"Unsupported modal basis: {basis}")
    if mode_count is not None and int(mode_count) != 9:
        raise ValueError("mode9_cal_free always uses mode_count=9")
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


def matern52_correlation(
    distance_uas: NDArray[np.floating] | float,
    ell_uas: float,
) -> NDArray[np.floating]:
    """Stationary isotropic Matern-5/2 correlation kernel K_1(d / ell)."""
    ell = float(ell_uas)
    if not np.isfinite(ell) or ell <= 0.0:
        raise ValueError("ell_uas must be finite and positive")
    dist = np.asarray(distance_uas, dtype=float)
    x = (_SQRT5 / ell) * dist
    return (1.0 + x + (x * x) / 3.0) * np.exp(-x)


def matern52_kernel(
    east_uas: NDArray[np.floating],
    north_uas: NDArray[np.floating],
    *,
    sigma_radians: float,
    ell_uas: float,
) -> NDArray[np.floating]:
    """Coordinate-space Matern-5/2 pixel covariance K_ij = sigma^2 * K_1(d_ij / ell)."""
    sigma = float(sigma_radians)
    if not np.isfinite(sigma) or sigma <= 0.0:
        raise ValueError("sigma_radians must be finite and positive")
    dist_uas = _pairwise_distance_uas(east_uas, north_uas)
    kernel = (sigma ** 2) * matern52_correlation(dist_uas, ell_uas)
    return 0.5 * (kernel + kernel.T)


def fit_matern52_kernel(
    differences: NDArray[np.floating],
    east_uas: NDArray[np.floating],
    north_uas: NDArray[np.floating],
    *,
    ell_bounds_uas: tuple[float, float] | None = None,
) -> dict:
    """Fit a 2-parameter stationary isotropic Matern-5/2 covariance kernel via Frobenius projection.

    Minimizes ||sigma^2 K_1(d / ell) - C_emp||_F^2 over all pixel pairs, where C_emp is the
    centered population empirical covariance of ``differences`` (shape ``(n_samples, N_pix)``).
    For any candidate ``ell``, the optimal ``sigma^2(ell) = <K_1, C_emp>_F / ||K_1||_F^2`` is
    exact in closed form, reducing the fit to a deterministic 1-D bounded optimization in log(ell).
    """
    diffs = np.asarray(differences, dtype=float)
    east, north = _validate_coordinates(east_uas, north_uas)
    if diffs.ndim != 2 or diffs.shape[0] < 2 or diffs.shape[1] != east.size or not np.all(np.isfinite(diffs)):
        raise ValueError("differences must be a finite 2-D array (n_samples >= 2, N_pix)")

    centered = diffs - diffs.mean(axis=0, keepdims=True)
    c_emp = (centered.T @ centered) / float(centered.shape[0])
    dist_uas = _pairwise_distance_uas(east, north)
    pos_dist = dist_uas[dist_uas > 0.0]
    if pos_dist.size == 0:
        raise ValueError("fit_matern52_kernel requires distinct pixel coordinates")
    if ell_bounds_uas is None:
        lo = 0.25 * float(np.min(pos_dist))
        hi = 5.0 * float(np.max(pos_dist))
    else:
        lo, hi = float(ell_bounds_uas[0]), float(ell_bounds_uas[1])
    if not (np.isfinite(lo) and np.isfinite(hi) and 0.0 < lo < hi):
        raise ValueError("ell_bounds_uas must be finite positive (low, high) with low < high")
    c_norm_sq = float(np.sum(c_emp * c_emp))
    if c_norm_sq <= 0.0:
        raise ValueError("empirical difference covariance is identically zero")

    def _objective(log_ell: float) -> float:
        ell = float(np.exp(log_ell))
        k1 = matern52_correlation(dist_uas, ell)
        num = float(np.sum(k1 * c_emp))
        den = float(np.sum(k1 * k1))
        if num <= 0.0 or den <= 0.0:
            return 0.0
        return -(num * num) / den

    opt = minimize_scalar(_objective, bounds=(np.log(lo), np.log(hi)), method="bounded")
    ell_fit = float(np.exp(opt.x))
    k1_fit = matern52_correlation(dist_uas, ell_fit)
    num_fit = float(np.sum(k1_fit * c_emp))
    den_fit = float(np.sum(k1_fit * k1_fit))
    if num_fit <= 0.0 or den_fit <= 0.0:
        raise ValueError("failed to fit positive Matern-5/2 variance")
    sigma_sq = num_fit / den_fit
    sigma_rad = float(np.sqrt(sigma_sq))
    kernel = sigma_sq * k1_fit
    kernel = 0.5 * (kernel + kernel.T)
    frobenius_r2 = float((num_fit * num_fit) / (den_fit * c_norm_sq))
    return {
        "kernel": kernel,
        "sigma_radians": sigma_rad,
        "sigma_degrees": float(np.rad2deg(sigma_rad)),
        "ell_uas": ell_fit,
        "frobenius_r2": frobenius_r2,
        "sample_count": int(diffs.shape[0]),
    }


def matern52_modal_background(
    background_evpa: NDArray[np.floating],
    east_uas: NDArray[np.floating],
    north_uas: NDArray[np.floating],
    basis: NDArray[np.floating],
    contrast: NDArray[np.floating],
    *,
    offsets_frames: list[int] | tuple[int, ...],
) -> dict:
    """Estimate stationary isotropic Matern-5/2 GRMHD background covariance projected onto ``basis``.

    Groups temporal contrast blocks by their physical frame lag ``offsets[b] - offsets[a]``,
    fits one 2-parameter coordinate-space Matern-5/2 kernel ``K_lag`` per unique lag across all
    ``n_frames - lag`` pairs, and projects ``B^T K_lag B`` into each time block of the block-
    diagonal background covariance. This preserves strict O(r) orthogonal rotation invariance
    within any fixed subspace and marginal consistency across truncation ranks.
    """
    bg = np.asarray(background_evpa, dtype=float)
    east, north = _validate_coordinates(east_uas, north_uas)
    basis_arr = np.asarray(basis, dtype=float)
    if bg.ndim != 2 or not np.all(np.isfinite(bg)):
        raise ValueError("background_evpa must be a finite 2-D array (n_frames, N_pix)")
    if bg.shape[1] != east.size:
        raise ValueError("background_evpa pixel count differs from coordinates")
    if basis_arr.ndim != 2 or basis_arr.shape[0] != east.size or basis_arr.shape[1] < 1:
        raise ValueError("basis must be a 2-D array (N_pix, M) matching pixel coordinates")

    n_frames = bg.shape[0]
    n_modes = basis_arr.shape[1]
    pairs = _contrast_pairs(contrast)
    n_contrasts = len(pairs)
    total_dim = n_contrasts * n_modes
    offsets = [int(v) for v in offsets_frames]
    if len(offsets) != 4 or offsets[0] != 0 or any(a >= b for a, b in zip(offsets, offsets[1:])):
        raise ValueError("offsets_frames must be 4 strictly increasing ints starting at 0")

    block_lags = [offsets[b] - offsets[a] for a, b in pairs]
    unique_lags = sorted(set(block_lags))
    if max(unique_lags) >= n_frames - 1:
        raise ValueError("not enough GRMHD background frames for the requested multi-epoch lags")

    lag_fits: dict[int, dict] = {}
    projected_blocks: dict[int, NDArray[np.floating]] = {}
    for lag in unique_lags:
        diffs = circular_difference(bg[lag:], bg[:-lag])
        fit = fit_matern52_kernel(diffs, east, north)
        lag_fits[lag] = {
            "lag_frames": int(lag),
            "sigma_radians": fit["sigma_radians"],
            "sigma_degrees": fit["sigma_degrees"],
            "ell_uas": fit["ell_uas"],
            "frobenius_r2": fit["frobenius_r2"],
            "sample_count": fit["sample_count"],
        }
        proj = basis_arr.T @ fit["kernel"] @ basis_arr
        projected_blocks[lag] = 0.5 * (proj + proj.T)

    c_bg = np.zeros((total_dim, total_dim), dtype=float)
    block_mean_std = []
    block_sigma_rad = []
    block_ell_uas = []
    for idx, lag in enumerate(block_lags):
        blk = projected_blocks[lag]
        c_bg[idx * n_modes:(idx + 1) * n_modes, idx * n_modes:(idx + 1) * n_modes] = blk
        block_mean_std.append(float(np.sqrt(np.mean(np.diag(blk)))))
        block_sigma_rad.append(lag_fits[lag]["sigma_radians"])
        block_ell_uas.append(lag_fits[lag]["ell_uas"])

    c_bg = 0.5 * (c_bg + c_bg.T)
    _validate_spd(c_bg, "matern52 modal bg_covariance", total_dim)
    eigs = np.linalg.eigvalsh(c_bg)
    return {
        "covariance": c_bg,
        "method": "stationary isotropic Matern-5/2 coordinate-distance kernel (Frobenius fit per unique lag)",
        "block_lags": block_lags,
        "block_sigma_radians": block_sigma_rad,
        "block_sigma_degrees": [float(np.rad2deg(s)) for s in block_sigma_rad],
        "block_ell_uas": block_ell_uas,
        "block_mean_std_radians": block_mean_std,
        "lag_parameters": {str(lag): lag_fits[lag] for lag in unique_lags},
        "offsets_frames": offsets,
        "bg_eigenvalue_min": float(eigs[0]),
        "bg_condition_number": float(eigs[-1] / eigs[0]),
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
    """Evaluate calibration-free modal H3 Bayesian upper limits on c and g_{a gamma gamma}*a_max."""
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


def evaluate_evolving_modal_constraints(
    data_vector: NDArray[np.floating],
    obs_covariance: NDArray[np.floating],
    bg_covariance: NDArray[np.floating],
    snapshot_responses: Mapping[
        float, tuple[NDArray[np.floating], NDArray[np.floating], NDArray[np.floating]]
    ],
    basis: NDArray[np.floating],
    contrast: NDArray[np.floating],
    alphas,
    *,
    options: LimitOptions,
    modal_config: Mapping,
) -> dict:
    """Evaluate evolving GRMHD response-mixture H3 Bayesian upper limits on c and g_{a gamma gamma}*a_max."""
    alpha_grid = np.asarray(alphas, dtype=float)
    d = np.asarray(data_vector, dtype=float)
    basis_arr = np.asarray(basis, dtype=float)
    contrast_arr = np.asarray(contrast, dtype=float)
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
    epoch_hours = np.asarray(modal_config["epoch_hours"], dtype=float)
    exposure_hours = float(options.exposure_hours)

    c95_list, ga_max_list, b_list, dchi2_list = [], [], [], []
    ess_list, ess_frac_list, n_states_list = [], [], []
    log_likes = np.empty((len(alpha_grid), len(c_grid)), dtype=float)

    for idx, alpha in enumerate(alpha_grid):
        alpha_f = float(alpha)
        times_hr, amps_sel, phis_sel = snapshot_responses[alpha_f]
        b_alpha = float(cloud_amplitude_scaling(
            alpha_f,
            coefficient=options.cloud_coefficient,
            pivot_alpha=options.cloud_pivot_alpha,
            exponent=options.cloud_exponent,
        ))
        pref = b_alpha / float(options.reference_norm)
        w_rad_per_hr = float(omega(alpha_f, options.n_principal)) * float(options.time_conversion)
        z_pix = pref * np.asarray(amps_sel, dtype=float) * np.exp(1j * np.asarray(phis_sel, dtype=float))
        z_modal = z_pix @ basis_arr
        starts = valid_window_starts(times_hr, epoch_hours, exposure_hours)
        _, evolving_daily = response_days(
            times_hr, z_modal, starts, epoch_hours, w_rad_per_hr, exposure_hours
        )
        t_evolving = build_modal_complex_templates(evolving_daily, contrast_arr)
        mix = evaluate_response_mixture(
            d, c_tot, t_evolving, c_grid,
            phase_count=phase_count, credibility=options.credibility, prior=options.prior,
        )
        ll = mix["log_likelihood"]
        log_likes[idx] = ll
        c95 = float(mix["c95"])
        ga_max = model_independent_coupling_limit(c95, b_alpha)["ga_max_rad"]
        dchi2_max = float(max(0.0, 2.0 * (float(np.max(ll)) - (-0.5 * c0_tot))))

        c95_list.append(c95)
        ga_max_list.append(ga_max)
        b_list.append(b_alpha)
        dchi2_list.append(dchi2_max)
        ess_list.append(float(mix["ess_at_c95"]))
        ess_frac_list.append(float(mix["ess_fraction_at_c95"]))
        n_states_list.append(int(mix["state_count"]))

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
        "template_model": "evolving_grmhd_mixture",
        "state_count": int(n_states_list[0]),
        "ess_at_c95": np.asarray(ess_list, dtype=float),
        "ess_fraction_at_c95": np.asarray(ess_frac_list, dtype=float),
        "lagrangian_convention": "L = -1/2 g_{a gamma gamma} a F F_tilde (g*a_max = b*c/(2*pi) rad)",
        "c95": c95_arr,
        "log10_c95": np.log10(c95_arr),
        "ga_max_rad": np.asarray(ga_max_list, dtype=float),
        "b_alpha": np.asarray(b_list, dtype=float),
        "delta_chi2_max": np.asarray(dchi2_list, dtype=float),
    }
