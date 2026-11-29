import numpy as np
import pytest

from fourier import coefficients, grid
from fourier.applications import compress, lowpass


def sawtooth(x):
    # f(x) = x on (-pi, pi), extended periodically; midpoint value 0 at the jump x = pi
    s = np.where(x < np.pi, x, x - 2 * np.pi)
    return np.where(np.isclose(x, np.pi), 0.0, s)


def test_compress_all_coefficients_returns_input():
    x = grid(64)
    f = np.exp(np.sin(x))
    rec, kept = compress(f, 64)
    assert np.isrealobj(rec)
    assert np.allclose(rec, f)
    assert np.allclose(kept, coefficients(f))


def test_compress_zero_coefficients_returns_zero():
    x = grid(32)
    rec, kept = compress(np.exp(np.sin(x)), 0)
    assert np.allclose(rec, 0) and np.allclose(kept, 0)


def test_compress_keeps_the_largest():
    x = grid(32)
    f = 3 * np.cos(2 * x) + 0.1 * np.sin(7 * x)  # cos 2x: two coefficients of size 1.5
    rec, kept = compress(f, 2)
    assert np.allclose(rec, 3 * np.cos(2 * x))
    assert np.count_nonzero(kept) == 2


@pytest.mark.parametrize("m", [1, 4, 9, 20, 50])
@pytest.mark.parametrize("name", ["smooth", "jump"])
def test_compress_error_is_parseval(m, name):
    N = 128
    x = grid(N)
    f = np.exp(np.sin(x)) if name == "smooth" else sawtooth(x)
    rec, kept = compress(f, m)
    c = coefficients(f)
    dropped = c - kept
    measured = np.linalg.norm(f - rec)
    predicted = np.sqrt(N * np.sum(np.abs(dropped) ** 2))
    # equal up to round-off (absolute floor ~ machine precision times ||f||)
    assert np.isclose(measured, predicted, rtol=1e-10, atol=1e-13 * np.linalg.norm(f))


def test_compress_rejects_bad_m():
    with pytest.raises(ValueError):
        compress(np.ones(8), 9)


def test_lowpass_keeps_low_mode_unchanged():
    x = grid(64)
    f = 1 + np.cos(x) + 0.5 * np.sin(3 * x)
    assert np.allclose(lowpass(f, 3), f)


def test_lowpass_removes_high_mode():
    x = grid(64)
    low, high = np.cos(2 * x), 0.3 * np.sin(20 * x)
    filtered = lowpass(low + high, 5)
    assert np.isrealobj(filtered)
    assert np.allclose(filtered, low)


def test_lowpass_zero_keeps_mean():
    x = grid(32)
    f = 2.5 + np.sin(x)
    assert np.allclose(lowpass(f, 0), 2.5)
