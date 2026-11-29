"""A3 (headline figure): spectral vs 2nd-order finite differences for -u'' + u = g, periodic.

Manufactured solution u = e^{sin x}, so g = e^{sin x} sin x (1 + sin x).
Error = max relative error on the grid. Run from repo root: python experiments/a3_spectral_vs_fd.py
"""
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from fourier import grid
from fourier.spectral import solve_linear_periodic, solve_linear_periodic_fd


def u_exact(x):
    return np.exp(np.sin(x))


def g(x):
    return np.exp(np.sin(x)) * np.sin(x) * (1 + np.sin(x))


def max_rel_error(u, x):
    return np.max(np.abs(u - u_exact(x))) / np.max(np.abs(u_exact(x)))


Ns = np.unique(np.concatenate([np.arange(4, 66, 2), 2 ** np.arange(7, 11)]))
err_spec, err_fd = [], []
for N in Ns:
    x = grid(N)
    err_spec.append(max_rel_error(solve_linear_periodic(g(x)), x))
    err_fd.append(max_rel_error(solve_linear_periodic_fd(g(x)), x))
err_spec, err_fd = np.array(err_spec), np.array(err_fd)

fig, ax = plt.subplots(figsize=(7, 5))
ax.loglog(Ns, err_fd, "o-", color="#D55E00", ms=4, label="finite differences (2nd order)")
ax.loglog(Ns, err_spec, "s-", color="#0072B2", ms=4, label="Fourier spectral")
ref = err_fd[Ns == 32][0] * (32 / Ns) ** 2
ax.loglog(Ns, ref, "k--", lw=1, label=r"reference $\propto N^{-2}$")
ax.axhline(2.2e-16, color="grey", ls=":", lw=1)
ax.text(Ns[0], 4e-16, r"machine precision $\varepsilon\approx2.2\times10^{-16}$", color="grey", fontsize=9)
ax.set_xlabel(r"number of grid points $N$")
ax.set_ylabel("max relative error on the grid")
ax.set_title(r"$-u''+u=g$, exact solution $u=e^{\sin x}$")
ax.legend()
ax.grid(True, which="both", alpha=0.3)
fig.tight_layout()
out = Path(__file__).resolve().parents[1] / "figures" / "a3_spectral_vs_fd.png"
fig.savefig(out, dpi=150)

print("N      spectral     finite diff   FD ratio (N/2 -> N)")
for N in (16, 32, 64, 128):
    i = np.where(Ns == N)[0][0]
    j = np.where(Ns == N // 2)[0][0]
    print(f"{N:<6d} {err_spec[i]:.2e}     {err_fd[i]:.2e}      {err_fd[j] / err_fd[i]:.2f}")

C = err_fd[Ns == 128][0] * 128**2  # FD error ~ C / N^2
for N in (16, 24):
    e = err_spec[Ns == N][0]
    print(f"FD would need N ~ {np.sqrt(C / e):.0f} points to match the spectral error at N={N} ({e:.1e})")
print(f"saved {out}")
