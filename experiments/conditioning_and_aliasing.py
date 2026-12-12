"""Two numbers quoted in Section 3.1 of the report.

1. Conditioning: the Vandermonde (monomial) matrix of N equispaced points on [-1, 1] has
   kappa_2 ~ 4.6e3 (N = 10), 2.7e8 (N = 20), 1.8e13 (N = 30), computed in 80-digit arithmetic
   because in double precision kappa itself cannot be computed reliably at N = 30.
   The DFT matrix has kappa = 1 for every N (tested in tests/test_transforms.py).
2. Aliasing: for f(x) = 1/(2 - cos x), hat f_0 = 1/sqrt(3); the error of tilde f_0 is
   3.1e-5 (N = 8), 8.2e-10 (N = 16), 1.1e-16 (N = 32): doubling N squares the error.

Run from the repo root: python experiments/conditioning_and_aliasing.py   (prints only, no figure)
"""
import mpmath
import numpy as np

from fourier import coefficients, grid

mpmath.mp.dps = 80

print("Vandermonde matrix, N equispaced points on [-1, 1], kappa_2 in 80-digit arithmetic:")
for N in (10, 20, 30):
    x = [mpmath.mpf(-1) + 2 * mpmath.mpf(j) / (N - 1) for j in range(N)]
    V = mpmath.matrix([[xj ** k for k in range(N)] for xj in x])
    s = mpmath.svd_r(V, compute_uv=False)
    print(f"  N = {N:2d}: kappa = {mpmath.nstr(max(s) / min(s), 3)}")

print("\nAliasing error of tilde f_0 for f = 1/(2 - cos x), exact hat f_0 = 1/sqrt(3):")
exact = 1 / np.sqrt(3)
for N in (8, 16, 32):
    err = abs(coefficients(1 / (2 - np.cos(grid(N))))[0] - exact)   # index 0 is k = 0
    print(f"  N = {N:2d}: |tilde f_0 - hat f_0| = {err:.1e}")
