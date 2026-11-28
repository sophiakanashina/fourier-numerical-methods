import numpy as np
import pytest

from fourier import grid
from fourier.interpolation import poly_interpolate_equispaced, trig_interpolate


@pytest.mark.parametrize("N", [5, 8, 16, 33])
def test_trig_interpolant_hits_the_samples(N):
    rng = np.random.default_rng(1)
    samples = rng.standard_normal(N)
    values_at_grid = trig_interpolate(samples, grid(N))
    assert np.allclose(values_at_grid, samples, atol=1e-12)


def test_trig_interpolant_is_exact_for_a_trig_polynomial():
    # cos(3x) has |k| = 3 < N/2, so 8 samples determine it everywhere, not just on the grid
    x_fine = np.linspace(0, 2 * np.pi, 501)
    approx = trig_interpolate(np.cos(3 * grid(8)), x_fine)
    assert np.max(np.abs(approx - np.cos(3 * x_fine))) < 1e-13


def test_trig_interpolant_is_real_for_real_data_even_N():
    samples = np.random.default_rng(2).standard_normal(8)
    assert np.isrealobj(trig_interpolate(samples, np.linspace(0, 1, 7)))


def test_aliasing_identity_on_the_grid():
    # e^{i(k+N)x_j} = e^{ikx_j}: frequency k+N is invisible to an N-point grid
    N, k = 8, 3
    x = grid(N)
    assert np.allclose(np.exp(1j * (k + N) * x), np.exp(1j * k * x))


def test_poly_interpolant_is_exact_for_a_cubic():
    cubic = lambda x: 2 * x**3 - x + 0.5
    x_fine = np.linspace(-1, 1, 101)
    assert np.allclose(poly_interpolate_equispaced(cubic, 3, x_fine), cubic(x_fine))
