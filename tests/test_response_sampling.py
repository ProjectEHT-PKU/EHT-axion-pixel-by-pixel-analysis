"""Unit tests for physical-hour piecewise-linear response sampling."""
from __future__ import annotations

import numpy as np
import pytest

from eht_axion.analysis.response_sampling import (
    average_modulated_response,
    response_days,
    valid_window_starts,
)


def test_constant_response_frozen_equals_evolving():
    times = np.arange(0.0, 40.0) * 8.893
    epochs = np.array([0.0, 24.0, 120.0, 144.0])
    exposure = 6.0
    omega_hr = 0.035
    const_vec = np.array([1.2 - 0.4j, -0.3 + 0.8j, 0.5 + 0.1j])
    coeffs = np.broadcast_to(const_vec, (len(times), len(const_vec))).copy()
    starts = valid_window_starts(times, epochs, exposure)
    frozen, evolving = response_days(times, coeffs, starts, epochs, omega_hr, exposure)
    assert frozen.shape == (len(times), 4, 3)
    assert evolving.shape == (len(starts), 4, 3)
    np.testing.assert_allclose(evolving, np.broadcast_to(frozen[0], evolving.shape), atol=1e-13, rtol=1e-13)


def test_linear_response_matches_high_order_quadrature():
    times = np.array([0.0, 8.0, 16.0, 24.0, 32.0])
    # Complex piecewise-linear function with nonzero slope across a knot at t=16
    vals = np.array([[1.0 + 0.2j], [2.5 - 0.5j], [0.4 + 1.1j], [-0.8 + 0.3j], [0.2 - 0.9j]])
    centers = np.array([15.0, 16.5])
    width = 6.0
    for w in (0.0, 1e-5, 0.12):
        actual = average_modulated_response(centers, times, vals, w, width)
        expected = np.empty_like(actual)
        for i, c in enumerate(centers):
            grid = np.linspace(c - width / 2.0, c + width / 2.0, 20001)
            re_interp = np.interp(grid, times, vals[:, 0].real)
            im_interp = np.interp(grid, times, vals[:, 0].imag)
            integrand = (re_interp + 1j * im_interp) * np.exp(1j * w * grid)
            expected[i, 0] = np.trapezoid(integrand, grid) / width
        np.testing.assert_allclose(actual, expected, atol=1e-9, rtol=1e-9)


def test_zero_exposure_is_point_interpolation():
    times = np.array([0.0, 10.0, 20.0])
    vals = np.array([[1.0 + 0.0j], [3.0 + 2.0j], [5.0 + 4.0j]])
    w = 0.07
    out = average_modulated_response(np.array([5.0, 12.5]), times, vals, w, 0.0)
    expected = np.array([
        [(2.0 + 1.0j) * np.exp(1j * w * 5.0)],
        [(3.5 + 2.5j) * np.exp(1j * w * 12.5)],
    ])
    np.testing.assert_allclose(out, expected, atol=1e-14)


def test_invalid_bounds_and_nonfinite_rejected():
    times = np.array([0.0, 10.0, 20.0])
    vals = np.ones((3, 2), dtype=complex)
    with pytest.raises(ValueError, match="inside time range"):
        average_modulated_response(np.array([1.0]), times, vals, 0.05, 6.0)
    bad = vals.copy()
    bad[1, 0] = np.nan
    with pytest.raises(ValueError, match="nonfinite"):
        response_days(times, bad, np.array([3.0]), np.array([0.0, 5.0]), 0.05, 6.0)
