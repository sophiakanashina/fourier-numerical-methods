"""Applications A1 (compression) and A2 (denoising). Owner: C (Claudia).

  compress(f_values, m)  -> keep the m largest |coefficients| (A1)
  lowpass(y_values, K)   -> keep |k| <= K (A2)

A4 (poly_multiply) lives in fourier/polymult.py (owner B, Sandu), per docs/workflow.md.
See study_guides/parts2_3_dft_fft_applications.pdf section 4.
"""
from __future__ import annotations

import numpy as np

from .transforms import coefficients, wavenumbers


def _reconstruct(coef: np.ndarray) -> np.ndarray:
    """Samples on the grid from coefficients f~_k (NumPy order). Inverse of `coefficients`."""
    return np.fft.ifft(coef * coef.size)


def compress(f_values, m: int):
    """Keep the m largest discrete Fourier coefficients in magnitude, zero the rest.

    Returns (reconstruction, kept) where `kept` is the full coefficient array with
    the dropped entries set to zero (NumPy order, same scaling as `coefficients`).

    By discrete Parseval, sum_j |f_j - reconstruction_j|^2 = N * sum_dropped |f~_k|^2.

    For real f the coefficients come in conjugate pairs k, -k with equal size. If m
    keeps one member of a pair but not the other, the reconstruction is complex;
    otherwise it is returned as a real array.
    """
    f_values = np.asarray(f_values)
    N = f_values.size
    if not 0 <= m <= N:
        raise ValueError(f"m must be between 0 and N={N}, got {m}")
    c = coefficients(f_values)
    keep = np.argsort(-np.abs(c), kind="stable")[:m]
    kept = np.zeros_like(c)
    kept[keep] = c[keep]
    reconstruction = np.real_if_close(_reconstruct(kept), tol=1000)
    return reconstruction, kept


def lowpass(y_values, K: int) -> np.ndarray:
    """Low-pass filter: keep the modes with |k| <= K, zero the faster ones."""
    y_values = np.asarray(y_values)
    if K < 0:
        raise ValueError(f"K must be >= 0, got {K}")
    c = coefficients(y_values)
    c[np.abs(wavenumbers(y_values.size)) > K] = 0
    filtered = _reconstruct(c)
    return filtered.real if np.isrealobj(y_values) else filtered
