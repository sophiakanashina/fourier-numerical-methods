"""Spectral methods for periodic problems (application A3). Owner: C (Claudia).

All functions take samples on the grid x_j = 2*pi*j/N, j = 0..N-1 (see fourier.grid)
and follow the conventions in PROJECT_CONTEXT.md section 7.

  spectral_derivative(u_values, order=1)  -> IFFT((ik)^order * FFT(u))
  solve_linear_periodic(g_values)         -> u with -u'' + u = g:  u_hat = g_hat / (1 + k^2)
  solve_linear_periodic_fd(g_values)      -> same ODE with 2nd-order finite differences

A5 (nonlinear -u'' + u^3 = g with Newton) is optional and not implemented yet.
See study_guides/parts2_3_dft_fft_applications.pdf sections 4.3 and 4.5.
"""
from __future__ import annotations

import numpy as np
from scipy.linalg import solve_circulant

from .transforms import wavenumbers


def _as_real_if_input_real(result: np.ndarray, values: np.ndarray) -> np.ndarray:
    """Drop the round-off imaginary part when the input samples were real."""
    return result.real if np.isrealobj(values) else result


def spectral_derivative(u_values, order: int = 1) -> np.ndarray:
    """Derivative of the trigonometric interpolant of u_values, of the given order.

    Multiplies each coefficient by (ik)^order. For odd order and even N the Nyquist
    mode k = -N/2 is set to zero: on the grid it is cos(N x / 2), whose derivative
    -N/2 sin(N x / 2) vanishes at every grid point, so the mode has no usable
    derivative and keeping it would make the result complex for real data.
    """
    u_values = np.asarray(u_values)
    if order < 0:
        raise ValueError(f"order must be >= 0, got {order}")
    N = u_values.size
    k = wavenumbers(N)
    multiplier = (1j * k) ** order
    if order % 2 == 1 and N % 2 == 0:
        multiplier[N // 2] = 0.0  # Nyquist mode, k = -N/2
    du = np.fft.ifft(multiplier * np.fft.fft(u_values))
    return _as_real_if_input_real(du, u_values)


def solve_linear_periodic(g_values) -> np.ndarray:
    """Spectral solution of -u'' + u = g on [0, 2*pi), periodic.

    In the Fourier basis -d^2/dx^2 is diagonal with entries k^2, so the ODE becomes
    (1 + k^2) u_hat_k = g_hat_k: one division per mode, no linear system.
    """
    g_values = np.asarray(g_values)
    k = wavenumbers(g_values.size)
    u = np.fft.ifft(np.fft.fft(g_values) / (1 + k**2))
    return _as_real_if_input_real(u, g_values)


def solve_linear_periodic_fd(g_values) -> np.ndarray:
    """Second-order finite-difference solution of -u'' + u = g, periodic.

    Discretisation, with h = 2*pi/N and indices taken mod N:
        (-u_{j-1} + 2 u_j - u_{j+1}) / h^2 + u_j = g_j.
    The matrix is circulant (each row is the previous one shifted), so it is
    solved with scipy.linalg.solve_circulant. Error is O(h^2).
    """
    g_values = np.asarray(g_values)
    N = g_values.size
    if N < 3:
        raise ValueError(f"need at least 3 grid points, got {N}")
    h = 2 * np.pi / N
    first_column = np.zeros(N)
    first_column[0] = 2 / h**2 + 1
    first_column[1] = -1 / h**2
    first_column[-1] = -1 / h**2
    u = solve_circulant(first_column, g_values)
    return _as_real_if_input_real(np.asarray(u), g_values)
