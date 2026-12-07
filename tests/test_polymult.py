import numpy as np
import pytest

from fourier.polymult import poly_multiply


@pytest.mark.parametrize("na, nb", [(1, 1), (1, 5), (3, 4), (17, 33), (64, 64), (100, 7)])
def test_matches_numpy_convolve(na, nb):
    rng = np.random.default_rng(0)
    a, b = rng.standard_normal(na), rng.standard_normal(nb)
    c = poly_multiply(a, b)
    assert c.shape == (na + nb - 1,)
    assert np.allclose(c, np.convolve(a, b))


def test_square_of_one_plus_x():
    assert np.allclose(poly_multiply([1, 1], [1, 1]), [1, 2, 1])


def test_integer_inputs_round_to_exact_integers():
    rng = np.random.default_rng(1)
    a, b = rng.integers(-9, 10, 200), rng.integers(-9, 10, 150)
    c = poly_multiply(a, b)
    assert np.max(np.abs(c - np.rint(c))) < 0.5                     # rounding recovers the exact product
    assert np.array_equal(np.rint(c).astype(int), np.convolve(a, b))
