"""A1: compression by keeping the m largest Fourier coefficients.

Relative discrete L2 error vs m for an analytic, a kinked and a discontinuous function;
markers = Parseval prediction sqrt(N * sum of dropped |f~_k|^2) / ||f||, which must match.
Run from repo root: python experiments/a1_compression.py
"""
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from fourier import coefficients, grid
from fourier.applications import compress

N = 256
x = grid(N)
sawtooth = np.where(np.isclose(x, np.pi), 0.0, np.where(x < np.pi, x, x - 2 * np.pi))
functions = {
    r"$e^{\sin x}$ (analytic)": (np.exp(np.sin(x)), "#0072B2"),
    r"$|x|$ (kink)": (np.where(x <= np.pi, x, 2 * np.pi - x), "#009E73"),
    r"sawtooth $x$ (jump)": (sawtooth, "#D55E00"),
}
ms = np.arange(1, N // 2 + 1)  # beyond N/2 only the last few tiny coefficients remain
marker_ms = np.unique(np.round(np.logspace(0, np.log10(N // 2), 14)).astype(int))

fig, ax = plt.subplots(figsize=(7, 5))
max_mismatch = 0.0
print("relative L2 error when keeping m of N=256 coefficients")
print(f"{'function':<28}" + "".join(f"m={m:<10d}" for m in (5, 17, 33, 65)))
for label, (f, color) in functions.items():
    norm_f = np.linalg.norm(f)
    c = coefficients(f)
    measured, predicted = [], []
    for m in ms:
        rec, kept = compress(f, m)
        measured.append(np.linalg.norm(f - rec) / norm_f)
        predicted.append(np.sqrt(N * np.sum(np.abs(c - kept) ** 2)) / norm_f)
    measured, predicted = np.array(measured), np.array(predicted)
    max_mismatch = max(max_mismatch, np.max(np.abs(measured - predicted)))
    keep = measured > 1e-15  # beyond this it is only round-off
    ax.semilogy(ms[keep], measured[keep], color=color, lw=1.6, label=label)
    sel = np.isin(ms, marker_ms) & keep
    ax.semilogy(ms[sel], predicted[sel], "o", mfc="none", color=color, ms=6)
    plain = label.replace("$", "").replace("\\sin", "sin").replace("^", "^")
    print(f"{plain:<28}" + "".join(f"{measured[m - 1]:<12.2e}" for m in (5, 17, 33, 65)))

ax.plot([], [], "o", mfc="none", color="k", label="Parseval prediction")
ax.set_xlabel(r"number of kept coefficients $m$ (out of $N=256$)")
ax.set_ylabel(r"relative error $\|f-f_m\|_2/\|f\|_2$ (on the grid)")
ax.set_title("Compression: keep the $m$ largest Fourier coefficients")
ax.legend()
ax.grid(True, which="both", alpha=0.3)
fig.tight_layout()
out = Path(__file__).resolve().parents[1] / "figures" / "a1_compression.png"
fig.savefig(out, dpi=150)
print(f"largest |measured - Parseval| over all m and functions: {max_mismatch:.1e}")
print(f"saved {out}")
