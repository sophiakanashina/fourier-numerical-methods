import numpy as np
import pytest

from fourier import coefficients, dft_naive, fft_radix2, grid, partial_sum, wavenumbers


@pytest.mark.parametrize("N", [1, 2, 4, 8, 64, 1024])
def test_fft_matches_numpy(N):
    rng = np.random.default_rng(0)
    f = rng.standard_normal(N) + 1j * rng.standard_normal(N)
    assert np.allclose(fft_radix2(f), np.fft.fft(f))
    assert np.allclose(dft_naive(f), np.fft.fft(f))


def test_fft_rejects_non_power_of_two():
    with pytest.raises(ValueError):
        fft_radix2(np.ones(6))


def test_dft_matrix_is_scaled_unitary():
    N = 16
    F = np.array([dft_naive(e) for e in np.eye(N)]).T  # columns = DFT of basis vectors
    assert np.allclose(F.conj().T @ F, N * np.eye(N))
    assert np.isclose(np.linalg.cond(F), 1.0)


@pytest.mark.parametrize("N", [6, 7, 98, 1024])
def test_wavenumbers_are_exact_integers(N):
    k = wavenumbers(N)
    assert np.array_equal(k, np.rint(k))
    assert np.array_equal(np.sort(k), np.arange(-(N // 2), N - N // 2))


def test_coefficients_known_function():
    # 1/(2 - cos x) has hat f_k = (2 - sqrt 3)^{|k|} / sqrt 3 exactly
    N = 64
    x = grid(N)
    c = coefficients(1 / (2 - np.cos(x)))
    k = wavenumbers(N)
    exact = (2 - np.sqrt(3)) ** np.abs(k) / np.sqrt(3)
    assert np.allclose(c.real, exact, atol=1e-14)


def test_spectral_derivative_snippet():
    N = 64
    x, k = grid(N), wavenumbers(N)
    c = coefficients(np.exp(np.sin(x)))
    du = np.fft.ifft(1j * k * c * N).real
    assert np.max(np.abs(du - np.cos(x) * np.exp(np.sin(x)))) < 1e-12


def test_sawtooth_partial_sum_converges_inside():
    coef = lambda k: 0.0 if k == 0 else 1j * (-1) ** k / k
    x = np.array([0.5, 1.0, -1.0])
    s = partial_sum(coef, 2000, x)
    assert np.allclose(s.imag, 0, atol=1e-12)
    assert np.allclose(s.real, x, atol=5e-3)
