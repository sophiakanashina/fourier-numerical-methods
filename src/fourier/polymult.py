"""A4: polynomial multiplication with the FFT (owner B, Sandu).

The coefficients of a(x) b(x) are the (linear) convolution of the coefficient vectors.
Convolution theorem: after zero-padding both vectors to a common length L >= len(a)+len(b)-1,
circular convolution equals linear convolution, and circular convolution is a pointwise
product of DFTs. Cost O(L log L) instead of O(len(a) len(b)).
"""
from __future__ import annotations

import numpy as np

from .transforms import fft_radix2


def poly_multiply(a, b) -> np.ndarray:
    """Coefficients (lowest degree first) of a(x) b(x), via zero-padded radix-2 FFT. Real input -> real output."""
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    n = len(a) + len(b) - 1
    L = 1 << (n - 1).bit_length()                       # smallest power of 2 >= n (radix-2 needs N = 2^m)
    A = fft_radix2(np.pad(a, (0, L - len(a))))
    B = fft_radix2(np.pad(b, (0, L - len(b))))
    c = np.conj(fft_radix2(np.conj(A * B))) / L          # inverse DFT: ifft(X) = conj(fft(conj(X))) / L
    return c[:n].real                                   # the padding makes entries n..L-1 zero up to round-off
