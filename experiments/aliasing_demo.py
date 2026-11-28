"""Aliasing: on an N-point grid, frequency k + N looks exactly like frequency k.

sin(9x) and sin(x) on N = 8 points: at x_j = 2 pi j / 8,
    sin(9 x_j) = sin(x_j + 8 x_j) = sin(x_j + 2 pi j) = sin(x_j),
so the samples cannot tell them apart and the DFT puts the k = 9 content onto k = 1.
That is the aliasing formula  tilde f_k = sum_p hat f_{k + pN}  in one picture.

Run from the repo root: python experiments/aliasing_demo.py   -> figures/aliasing_demo.png
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from fourier import coefficients, grid, wavenumbers

N = 8
x_grid = grid(N)
x_fine = np.linspace(0, 2 * np.pi, 2000)

samples_high = np.sin(9 * x_grid)
samples_low = np.sin(x_grid)
assert np.allclose(samples_high, samples_low)   # identical samples: that is aliasing

fig, ax = plt.subplots(figsize=(8, 3.6))
ax.plot(x_fine, np.sin(9 * x_fine), color="#f47230", lw=1.5, label=r"$\sin 9x$")
ax.plot(x_fine, np.sin(x_fine), color="#257de0", lw=2.5, label=r"$\sin x$")
ax.plot(x_grid, samples_high, "o", color="#191919", ms=9, mfc="white", mew=2,
        label=rf"samples on $N={N}$ points (identical for both)")
ax.set_xticks([0, np.pi / 2, np.pi, 3 * np.pi / 2, 2 * np.pi])
ax.set_xticklabels(["0", r"$\pi/2$", r"$\pi$", r"$3\pi/2$", r"$2\pi$"])
ax.set_xlabel(r"$x$")
ax.set_ylim(-1.25, 1.6)
ax.legend(fontsize=9, loc="upper center", ncol=3, frameon=False)
ax.grid(True, color="#e7e7e7", lw=0.8)
fig.tight_layout()
out = Path(__file__).resolve().parents[1] / "figures" / "aliasing_demo.png"
fig.savefig(out, dpi=150)

# The DFT of the sin(9x) samples: all the content shows up at k = +-1, none at 9 (which does not exist on this grid).
c = coefficients(samples_high)
k = wavenumbers(N)
print("DFT coefficients of sin(9x) on 8 points (k: value):")
for kk, ck in zip(k, c):
    if abs(ck) > 1e-12:
        print(f"  k={int(kk):+d}: {ck.real:+.3f}{ck.imag:+.3f}i")
print(f"saved {out}")
