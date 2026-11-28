"""Trigonometric and polynomial interpolation (strand A: the DFT as an approximation). Owner: Sophia.

Conventions (PROJECT_CONTEXT.md section 7): grid x_j = 2*pi*j/N on [0, 2*pi), coefficients c_k = fft(f)/N.
"""
from __future__ import annotations

import numpy as np
from scipy.interpolate import BarycentricInterpolator

from .transforms import coefficients, wavenumbers


def trig_interpolate(f_values, x_eval) -> np.ndarray:
    """Evaluate the trigonometric interpolant I_N f(x) = sum_k c_k e^{ikx} through N samples.

    f_values: samples f(x_j) on the grid x_j = 2*pi*j/N.
    x_eval:   points where we want the interpolant (any real numbers).
    Returns a real array if the samples are real, otherwise complex.
    """
    f_values = np.asarray(f_values)
    x_eval = np.asarray(x_eval, dtype=float)
    N = f_values.size

    # Step 1: the DFT coefficients c_k (trapezoidal-rule approximations of hat f_k).
    c = coefficients(f_values)
    k = wavenumbers(N)  # 0, 1, ..., N/2-1, -N/2, ..., -1 for even N

    # Step 2 (even N only): the Nyquist mode k = -N/2.
    # On the grid, e^{-i N/2 x_j} and e^{+i N/2 x_j} are the same numbers ((-1)^j), so the
    # samples cannot tell them apart. Giving each half of the coefficient makes the
    # interpolant symmetric in k, hence real for real data (c * cos(N x / 2) instead of a
    # complex wave), and it still matches every sample.
    if N % 2 == 0:
        nyquist_index = N // 2
        c_nyquist_half = c[nyquist_index] / 2
        c = c.copy()
        c[nyquist_index] = c_nyquist_half          # stays at k = -N/2
        k = np.append(k, N // 2)                   # add k = +N/2 ...
        c = np.append(c, c_nyquist_half)           # ... with the other half

    # Step 3: sum the series at every evaluation point: matrix [point, mode] times coefficients.
    waves = np.exp(1j * np.outer(x_eval, k))
    values = waves @ c

    if np.isrealobj(f_values):
        return values.real
    return values


def poly_interpolate_equispaced(f, n: int, x_eval, a: float = -1.0, b: float = 1.0) -> np.ndarray:
    """Evaluate the degree-n polynomial interpolating f at n+1 equispaced nodes on [a, b].

    Uses SciPy's barycentric formula: a stable way to evaluate the Lagrange interpolant,
    so any blow-up we see comes from the nodes (Runge), not from solving a Vandermonde system.
    """
    nodes = np.linspace(a, b, n + 1)
    interpolant = BarycentricInterpolator(nodes, f(nodes))
    return interpolant(np.asarray(x_eval, dtype=float))
