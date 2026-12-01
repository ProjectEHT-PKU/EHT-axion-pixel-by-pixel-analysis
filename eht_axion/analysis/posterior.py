"""Posterior and frequentist upper limits on coupling c, plus model-independent conversion."""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike, NDArray


def _validated_log_likelihood(values: ArrayLike) -> NDArray[np.floating]:
    result = np.asarray(values, dtype=float)
    if result.size == 0 or np.any(np.isnan(result)) or np.any(np.isposinf(result)):
        raise ValueError("log likelihood must be nonempty, with no NaN or +inf")
    return result


def normalized_posterior_cdf(
    grid: ArrayLike,
    log_likelihood: ArrayLike,
    *,
    prior: str,
) -> tuple[NDArray[np.floating], NDArray[np.floating]]:
    """Return normalized posterior density and CDF on an arbitrary grid.

    ``prior='log-uniform'`` means p(g) proportional to 1/g and requires strictly
    positive grid points; ``prior='uniform'`` allows a grid starting at 0.
    Integration uses trapezoids in g, so prior choice is explicit rather than an
    accidental consequence of a logarithmic grid.
    """
    grid_array = np.asarray(grid, dtype=float)
    log_like = _validated_log_likelihood(log_likelihood)
    if grid_array.ndim != 1 or grid_array.size < 2 or log_like.shape != grid_array.shape:
        raise ValueError("grid and log_likelihood must be matching 1-D arrays")
    if prior == "log-uniform":
        if (not np.all(np.isfinite(grid_array)) or np.any(grid_array <= 0)
                or np.any(np.diff(grid_array) <= 0)):
            raise ValueError("grid must be finite, positive and strictly increasing")
        log_prior = -np.log(grid_array)
    elif prior == "uniform":
        if (not np.all(np.isfinite(grid_array)) or np.any(grid_array < 0)
                or np.any(np.diff(grid_array) <= 0)):
            raise ValueError("grid must be finite, nonnegative and strictly increasing")
        log_prior = np.zeros_like(grid_array)
    else:
        raise ValueError("prior must be 'uniform' or 'log-uniform'")
    if not np.any(np.isfinite(log_like)):
        raise ValueError("posterior cannot be normalized from all -inf likelihoods")
    log_density = log_like + log_prior
    density = np.exp(log_density - np.max(log_density))
    increments = np.diff(grid_array) * (density[:-1] + density[1:]) / 2
    normalization = increments.sum()
    if not np.isfinite(normalization) or normalization <= 0:
        raise ValueError("posterior cannot be normalized on this grid")
    density /= normalization
    cdf = np.minimum(np.concatenate(([0.0], np.cumsum(increments) / normalization)), 1.0)
    cdf[-1] = 1.0
    return density, cdf


def posterior_upper_limit(
    grid: ArrayLike,
    log_likelihood: ArrayLike,
    *,
    credibility: float,
    prior: str,
) -> float:
    """Invert the same piecewise-linear density used by trapezoidal integration.

    Linear interpolation of CDF nodes instead assumes piecewise-constant
    density and is inconsistent, particularly on a coarse logarithmic grid.
    """
    if not 0 < credibility < 1:
        raise ValueError("credibility must lie strictly between zero and one")
    grid_array = np.asarray(grid, dtype=float)
    density, cdf = normalized_posterior_cdf(grid_array, log_likelihood, prior=prior)
    upper = int(np.searchsorted(cdf, credibility, side="left"))
    lower = upper - 1
    width = grid_array[upper] - grid_array[lower]
    # Solve d0*u + (d1-d0)*u**2/2 = local_mass/width. This
    # rationalized root avoids cancellation for nearly constant densities.
    d0, d1 = density[lower], density[upper]
    local = (credibility - cdf[lower]) / width
    scale = max(d0, d1)
    d0, d1, local = d0 / scale, d1 / scale, local / scale
    discriminant = max(0.0, d0**2 + 2 * (d1 - d0) * local)
    denominator = d0 + np.sqrt(discriminant)
    fraction = 0.0 if local == 0 else 2 * local / denominator
    return float(grid_array[lower] + width * np.clip(fraction, 0, 1))


def model_independent_coupling_limit(c_limit: float, b_alpha: float) -> dict[str, float | str]:
    """Convert a conditional limit on c = 2*pi*g_{a gamma gamma}*f_a into g_{a gamma gamma}*a_max (rad).

    In the paper Lagrangian L = -1/2 g_{a gamma gamma} a F F_tilde, peak EVPA rotation is
    g_{a gamma gamma} * a_max = b(alpha) * c / (2*pi) radians (independent of f_a and of the
    superradiance saturation model b(alpha)).
    """
    for name, value in (("c_limit", c_limit), ("b_alpha", b_alpha)):
        if (isinstance(value, (bool, np.bool_)) or not np.isscalar(value)
                or not np.isfinite(value) or value <= 0):
            raise ValueError(f"{name} must be a positive finite scalar")
    ga_max = float(b_alpha * c_limit / (2.0 * np.pi))
    return {
        "ga_max_rad": ga_max,
        "convention": "L = -1/2 g_{a gamma gamma} a F F_tilde (g_{a gamma gamma}*a_max = b*c/(2*pi) rad)",
    }
