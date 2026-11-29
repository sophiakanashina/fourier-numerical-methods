import numpy as np
import pytest

from fourier import grid
from fourier.spectral import solve_linear_periodic, solve_linear_periodic_fd, spectral_derivative


def u_exact(x):
    return np.exp(np.sin(x))


def g_manufactured(x):
    # u = e^{sin x}: u'' = (cos^2 x - sin x) e^{sin x}, so -u'' + u = e^{sin x} sin x (1 + sin x)
    return np.exp(np.sin(x)) * np.sin(x) * (1 + np.sin(x))


def test_first_derivative_of_exp_sin():
    x = grid(64)
    du = spectral_derivative(u_exact(x))
    assert np.isrealobj(du)
    assert np.max(np.abs(du - np.cos(x) * u_exact(x))) < 1e-12


def test_second_derivative_of_exp_sin():
    x = grid(64)
    d2u = spectral_derivative(u_exact(x), order=2)
    assert np.max(np.abs(d2u - (np.cos(x) ** 2 - np.sin(x)) * u_exact(x))) < 1e-11


def test_order_zero_is_identity():
    x = grid(16)
    f = np.cos(3 * x)
    assert np.allclose(spectral_derivative(f, order=0), f)


def test_trig_polynomial_derivative_is_exact():
    x = grid(16)
    du = spectral_derivative(np.sin(3 * x) + 2 * np.cos(5 * x))
    assert np.allclose(du, 3 * np.cos(3 * x) - 10 * np.sin(5 * x), atol=1e-12)


def test_nyquist_mode_zeroed_for_odd_order():
    N = 16
    x = grid(N)
    nyquist = np.cos(N // 2 * x)  # alternates +1, -1 on the grid
    assert np.allclose(spectral_derivative(nyquist, order=1), 0, atol=1e-12)
    # even order keeps it: (ik)^2 = -k^2 with k = N/2
    assert np.allclose(spectral_derivative(nyquist, order=2), -(N // 2) ** 2 * nyquist)


def test_manufactured_solution_formula():
    # check g against u computed with a spectral second derivative
    x = grid(64)
    u = u_exact(x)
    assert np.max(np.abs(-spectral_derivative(u, order=2) + u - g_manufactured(x))) < 1e-11


def test_spectral_solver_machine_precision():
    x = grid(64)
    u = solve_linear_periodic(g_manufactured(x))
    assert np.isrealobj(u)
    assert np.max(np.abs(u - u_exact(x))) < 1e-12


def test_spectral_solver_single_mode():
    # -u'' + u = (1 + 9) cos 3x has u = cos 3x
    x = grid(32)
    assert np.allclose(solve_linear_periodic(10 * np.cos(3 * x)), np.cos(3 * x))


@pytest.mark.parametrize("N", [32, 64, 128])
def test_fd_second_order(N):
    # error ratio approaches 4 when N doubles (O(h^2))
    errors = []
    for n in (N, 2 * N):
        x = grid(n)
        errors.append(np.max(np.abs(solve_linear_periodic_fd(g_manufactured(x)) - u_exact(x))))
    assert 3.8 < errors[0] / errors[1] < 4.2


def test_fd_matches_dense_solve():
    N = 12
    x = grid(N)
    g = g_manufactured(x)
    h = 2 * np.pi / N
    A = (2 / h**2 + 1) * np.eye(N) - (np.eye(N, k=1) + np.eye(N, k=-1)) / h**2
    A[0, -1] = A[-1, 0] = -1 / h**2
    assert np.allclose(solve_linear_periodic_fd(g), np.linalg.solve(A, g))
