"""Grids, DFT and FFT.

Conventions (PROJECT_CONTEXT.md section 7):
  grid        x_j = 2*pi*j/N, j = 0..N-1   (2*pi excluded)
  raw DFT     S_k = sum_j f_j exp(-2*pi*i*j*k/N)   (same as np.fft.fft)
  coefficient f~_k = S_k / N  ~=  (1/2pi) int f(x) exp(-ikx) dx
"""
from __future__ import annotations

import numpy as np


def grid(N: int) -> np.ndarray:
    """Equispaced periodic grid on [0, 2*pi), N points."""
    return 2 * np.pi * np.arange(N) / N


def wavenumbers(N: int) -> np.ndarray:
    """Integer wavenumbers k in NumPy FFT order: 0, 1, ..., N/2-1, -N/2, ..., -1."""
    # rint: fftfreq computes 1/(N*(1/N)), which is not exactly 1 for some N (e.g. N=98 gives 2.9999999999999996)
    return np.rint(np.fft.fftfreq(N, d=1.0 / N))


def dft_naive(f) -> np.ndarray:
    """Raw DFT S_k by direct summation, O(N^2). Reference implementation."""
    f = np.asarray(f, dtype=complex)
    N = f.size
    j = np.arange(N)
    F = np.exp(-2j * np.pi * np.outer(j, j) / N)  # F[k, j]
    return F @ f


def fft_radix2(f) -> np.ndarray:
    """Raw DFT S_k by recursive radix-2 Cooley-Tukey, O(N log N). len(f) must be a power of 2."""
    f = np.asarray(f, dtype=complex)
    N = f.size
    if N & (N - 1):
        raise ValueError(f"length must be a power of 2, got {N}")
    if N == 1:
        return f.copy()
    E = fft_radix2(f[0::2])                            # even samples
    O = fft_radix2(f[1::2])                            # odd samples
    w = np.exp(-2j * np.pi * np.arange(N // 2) / N)    # twiddle factors w^k
    return np.concatenate([E + w * O, E - w * O])      # butterflies


def coefficients(f_values) -> np.ndarray:
    """Discrete Fourier coefficients f~_k = (1/N) sum_j f_j e^{-i k x_j}, NumPy order."""
    f_values = np.asarray(f_values)
    return np.fft.fft(f_values) / f_values.size


def partial_sum(coef_fn, n: int, x) -> np.ndarray:
    """S_n f(x) = sum_{|k|<=n} c_k e^{ikx}, where coef_fn(k) returns the exact coefficient hat f_k."""
    x = np.asarray(x, dtype=float)
    k = np.arange(-n, n + 1)
    c = np.array([coef_fn(int(kk)) for kk in k], dtype=complex)
    return (c[:, None] * np.exp(1j * np.outer(k, x))).sum(axis=0)
