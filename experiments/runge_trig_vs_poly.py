"""Runge's function: equispaced polynomial interpolation vs trigonometric interpolation in theta = arccos(x).

f(x) = 1/(1 + 25x^2) on [-1, 1] is smooth (analytic on the real line), yet equispaced polynomial
interpolation diverges near the ends (Runge phenomenon, course notes on interpolation).

The Fourier way: g(theta) = f(cos theta) is 2pi-periodic, even and analytic, so its trigonometric
interpolant converges geometrically. Sampling g at theta_j = 2 pi j / N (N = 2n) uses the n+1 distinct
points x_j = cos(theta_j) (the Chebyshev points), the same number of function values as a degree-n
polynomial. This is Chebyshev interpolation computed with the DFT (Trefethen, ATAP).

Expected rate: f has poles at x = +-i/5, so the error decays like rho^-n with
rho = 1/5 + sqrt(1 + 1/25) ~ 1.22.

Run from the repo root: python experiments/runge_trig_vs_poly.py   -> figures/runge_trig_vs_poly.png
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from fourier import grid
from fourier.interpolation import poly_interpolate_equispaced, trig_interpolate


def runge(x):
    return 1 / (1 + 25 * x**2)


def trig_in_theta(f, n, x_eval):
    """Approximate f on [-1, 1] by trigonometric interpolation of g(theta) = f(cos theta), N = 2n."""
    N = 2 * n
    theta_grid = grid(N)
    g_samples = f(np.cos(theta_grid))          # only n+1 distinct values of f are used
    theta_eval = np.arccos(x_eval)             # the theta in [0, pi] that maps to each x
    return trig_interpolate(g_samples, theta_eval)


x_fine = np.linspace(-1, 1, 4001)
f_fine = runge(x_fine)

# ---------------------------------------------------------------------------
# Max error against the number of function values n + 1.
# ---------------------------------------------------------------------------
n_values = np.arange(2, 61, 2)
poly_errors = np.array([np.max(np.abs(poly_interpolate_equispaced(runge, n, x_fine) - f_fine)) for n in n_values])
trig_errors = np.array([np.max(np.abs(trig_in_theta(runge, n, x_fine) - f_fine)) for n in n_values])

# ---------------------------------------------------------------------------
# Plot: one example (left), error vs n (right).
# ---------------------------------------------------------------------------
colour_poly, colour_trig = "#f47230", "#257de0"
n_example = 12
fig, (ax_curves, ax_err) = plt.subplots(1, 2, figsize=(12, 4.8))

ax_curves.plot(x_fine, f_fine, color="#191919", lw=2.5, label=r"$f(x)=1/(1+25x^2)$")
ax_curves.plot(x_fine, poly_interpolate_equispaced(runge, n_example, x_fine), color=colour_poly, lw=2,
               label=f"polynomial, {n_example + 1} equispaced points")
ax_curves.plot(x_fine, trig_in_theta(runge, n_example, x_fine), color=colour_trig, lw=2, ls="--",
               label=rf"trigonometric in $\theta$, {n_example + 1} points $x_j=\cos\theta_j$")
x_equi = np.linspace(-1, 1, n_example + 1)
x_cheb = np.cos(np.pi * np.arange(n_example + 1) / n_example)
ax_curves.plot(x_equi, runge(x_equi), "s", color=colour_poly, ms=7)
ax_curves.plot(x_cheb, runge(x_cheb), "o", color=colour_trig, ms=7, mfc="white", mew=2)
ax_curves.set_ylim(-1.5, 2.0)
ax_curves.set_xlabel(r"$x$")
ax_curves.set_title(f"Same number of points ({n_example + 1}): polynomial oscillates at the ends")
ax_curves.legend(fontsize=9, loc="upper center")
ax_curves.grid(True, color="#e7e7e7", lw=0.8)

ax_err.semilogy(n_values + 1, poly_errors, "s-", color=colour_poly, lw=2, ms=5, label="polynomial, equispaced")
ax_err.semilogy(n_values + 1, trig_errors, "o-", color=colour_trig, lw=2, ms=5,
                label=r"trigonometric in $\theta$ (Chebyshev points)")
rho = 0.2 + np.sqrt(1 + 0.04)
ax_err.semilogy(n_values + 1, 2 * rho ** (-n_values.astype(float)), color="#666666", ls=":", lw=1.5,
                label=rf"$\rho^{{-n}}$, $\rho = 1/5+\sqrt{{1+1/25}} \approx {rho:.3f}$")
ax_err.set_ylim(1e-7, 1e10)
ax_err.set_xlabel(r"number of function values $n+1$")
ax_err.set_ylabel(r"$\max_{x\in[-1,1]} |f(x) - p(x)|$")
ax_err.set_title("Polynomial error grows, trigonometric error falls geometrically")
ax_err.legend(fontsize=9, loc="upper left")
ax_err.grid(True, which="major", color="#e7e7e7", lw=0.8)

fig.tight_layout()
out = Path(__file__).resolve().parents[1] / "figures" / "runge_trig_vs_poly.png"
fig.savefig(out, dpi=150)

# ---------------------------------------------------------------------------
# Numbers for the report.
# ---------------------------------------------------------------------------
print("n+1 points | polynomial max error | trigonometric max error")
for n in (4, 8, 12, 16, 20, 30, 40, 60):
    i = np.where(n_values == n)[0][0]
    print(f"  {n + 1:4d}     |  {poly_errors[i]:.2e}            |  {trig_errors[i]:.2e}")
fit = (n_values >= 10) & (trig_errors > 1e-14)
rate = np.polyfit(n_values[fit], np.log10(trig_errors[fit]), 1)[0]
print(f"trig: log10 error drops by {-rate:.4f} per unit n; theory log10(rho) = {np.log10(rho):.4f}")
print(f"saved {out}")

# The report quotes the polynomial errors in 60-digit arithmetic: in double precision the
# barycentric sums already lose digits at n + 1 = 61 (3.4e8 above instead of 2.3e8).
import mpmath

mpmath.mp.dps = 60
x_check = [mpmath.mpf(-1) + 2 * mpmath.mpf(i) / 4000 for i in range(4001)]
print("polynomial max error in 60-digit arithmetic (the values quoted in the report):")
for n in (4, 12, 20, 60):
    nodes = [mpmath.mpf(-1) + 2 * mpmath.mpf(j) / n for j in range(n + 1)]
    fn = [1 / (1 + 25 * xj**2) for xj in nodes]
    w = [1 / mpmath.fprod(nodes[j] - nodes[i] for i in range(n + 1) if i != j) for j in range(n + 1)]

    def p(x):
        if x in nodes:
            return fn[nodes.index(x)]
        t = [w[j] / (x - nodes[j]) for j in range(n + 1)]
        return mpmath.fsum(t[j] * fn[j] for j in range(n + 1)) / mpmath.fsum(t)

    err = max(abs(p(x) - 1 / (1 + 25 * x**2)) for x in x_check)
    print(f"  {n + 1:4d} points: {mpmath.nstr(err, 3)}")
