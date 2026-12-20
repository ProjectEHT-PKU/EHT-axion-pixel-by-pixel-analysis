"""Physical-hour piecewise-linear response sampling for GRMHD state ensembles.

Ported from the validated four-day time-sampling algorithms (commit 5b1807b)
to support frozen and evolving complex axion response envelopes in the modal
Slepian + Matern-5/2 + H3 analysis. Exposure integration is exact for the
piecewise-linear complex interpolant; it does not resolve sub-cadence GRMHD.
"""
from __future__ import annotations

import numpy as np
from numpy.typing import NDArray


def _times_values(times, values) -> tuple[NDArray[np.floating], NDArray]:
    t = np.asarray(times, dtype=float)
    v = np.asarray(values)
    if (
        t.ndim != 1
        or len(t) < 2
        or not np.isfinite(t).all()
        or np.any(np.diff(t) <= 0)
        or v.ndim < 1
        or len(v) != len(t)
    ):
        raise ValueError("need strictly increasing finite times and matching leading value axis")
    return t, v


def _bounds(t: NDArray[np.floating], centers, width: float) -> NDArray[np.floating]:
    c = np.asarray(centers, dtype=float)
    if (
        not np.isfinite(width)
        or width < 0
        or not np.isfinite(c).all()
        or np.any(c - width / 2 < t[0])
        or np.any(c + width / 2 > t[-1])
    ):
        raise ValueError("finite nonnegative exposure must lie wholly inside time range")
    if width > 0 and np.any(c + width / 2 <= c - width / 2):
        raise ValueError("exposure width below floating-point time resolution")
    return c


def _at(t: NDArray[np.floating], v: NDArray, x: float):
    j = min(int(np.searchsorted(t, x, side="right")) - 1, len(t) - 2)
    f = (x - t[j]) / (t[j + 1] - t[j])
    return (1.0 - f) * v[j] + f * v[j + 1]


def _average(times, values, centers, width: float, omega_rad_per_hr: float) -> NDArray:
    t, v = _times_values(times, values)
    c = _bounds(t, centers, float(width))
    w = float(omega_rad_per_hr)
    if not np.isfinite(w):
        raise ValueError("omega_rad_per_hr must be finite radians/hour")
    dtype = np.result_type(v.dtype, np.float64, complex if w else float)
    out = np.empty((c.size,) + v.shape[1:], dtype=dtype)
    for k, center in enumerate(c.ravel()):
        if width == 0:
            val = _at(t, v, float(center))
            out[k] = val * np.exp(1j * w * center) if w else val
            continue
        lo, hi = float(center - width / 2.0), float(center + width / 2.0)
        knots = np.r_[lo, t[(t > lo) & (t < hi)], hi]
        total = np.zeros(v.shape[1:], dtype=dtype)
        for a, b in zip(knots[:-1], knots[1:]):
            va, vb = _at(t, v, float(a)), _at(t, v, float(b))
            h, mid = (b - a) / 2.0, (a + b) / 2.0
            x = w * h
            sinc = np.sinc(x / np.pi)
            derivative = (
                -x / 3.0 + x**3 / 30.0 - x**5 / 840.0
                if abs(x) < 1e-3
                else (x * np.cos(x) - np.sin(x)) / x**2
            )
            segment = (b - a) * (va + vb) / 2.0 * sinc
            if w:
                segment = np.exp(1j * w * mid) * (segment - 1j * h * (vb - va) * derivative)
            total += segment
        out[k] = total / width
    return out.reshape(c.shape + v.shape[1:])


def valid_window_starts(times_hours, epoch_hours, exposure_hours: float) -> NDArray[np.floating]:
    """Return all native-cadence window starts whose four exposures fit inside times_hours."""
    t = np.asarray(times_hours, dtype=float)
    epochs = np.asarray(epoch_hours, dtype=float)
    width = float(exposure_hours)
    if t.ndim != 1 or len(t) < 2 or not np.isfinite(t).all() or np.any(np.diff(t) <= 0):
        raise ValueError("times_hours must be strictly increasing finite 1-D array")
    if epochs.ndim != 1 or len(epochs) < 2 or not np.isfinite(epochs).all():
        raise ValueError("epoch_hours must be a finite 1-D array")
    if not np.isfinite(width) or width < 0:
        raise ValueError("exposure_hours must be finite and nonnegative")
    starts = t + width / 2.0 - epochs[0]
    keep = (starts + epochs.min() - width / 2.0 >= t[0]) & (
        starts + epochs.max() + width / 2.0 <= t[-1]
    )
    valid = starts[keep]
    if not len(valid):
        raise ValueError("No valid multi-epoch windows fit inside times_hours")
    return valid


def average_modulated_response(
    centers, coeff_times, complex_coeff, omega_rad_per_hr: float, exposure_hours: float
) -> NDArray[np.complexfloating]:
    """Average Z(t) * exp(i * omega_rad_per_hr * t) exactly per linear segment.

    omega_rad_per_hr is in radians/hour (NOT dimensionless omega(alpha)).
    A phase realization is real(output * exp(i * psi)).
    """
    return _average(coeff_times, complex_coeff, centers, float(exposure_hours), float(omega_rad_per_hr))


def response_days(
    times_hours,
    coefficients,
    starts,
    epoch_hours,
    omega_rad_per_hr: float,
    exposure_hours: float,
) -> tuple[NDArray[np.complexfloating], NDArray[np.complexfloating]]:
    """Return (frozen, evolving) daily complex response envelopes with phase zero at day 0.

    coefficients has shape (n_snapshots, n_features) and already includes reference
    normalization and cloud amplitude scaling b(alpha).
    Returns:
      frozen:   (n_snapshots, len(epoch_hours), n_features)
      evolving: (len(starts), len(epoch_hours), n_features)
    """
    t = np.asarray(times_hours, dtype=float)
    coeff = np.asarray(coefficients, dtype=np.complex128)
    s = np.asarray(starts, dtype=float)
    epochs = np.asarray(epoch_hours, dtype=float)
    w = float(omega_rad_per_hr)
    width = float(exposure_hours)
    if coeff.ndim != 2 or len(coeff) != len(t):
        raise ValueError("coefficients must have shape (n_snapshots, n_features)")
    if not np.isfinite(coeff).all():
        raise ValueError("nonfinite response coefficients: no imputation allowed")
    if s.ndim != 1 or not len(s):
        raise ValueError("starts must be a nonempty 1-D array")
    if epochs.ndim != 1 or not len(epochs) or not np.isfinite(epochs).all():
        raise ValueError("epoch_hours must be a nonempty finite 1-D array")
    frozen = (
        coeff[:, None, :]
        * (np.exp(1j * w * epochs) * np.sinc(w * width / (2.0 * np.pi)))[None, :, None]
    )
    evolving = average_modulated_response(
        s[:, None] + epochs[None, :], t, coeff, w, width
    )
    evolving = evolving * np.exp(-1j * w * s)[:, None, None]
    return frozen, evolving
