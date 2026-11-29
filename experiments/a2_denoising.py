"""A2: denoising by low-pass filtering (keep |k| <= K).

Smooth signal + Gaussian noise (fixed seed). Error vs cut-off K is U-shaped:
small K removes signal (bias), large K keeps noise (variance).
Run from repo root: python experiments/a2_denoising.py
"""
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from fourier import grid
from fourier.applications import lowpass

SEED, N, SIGMA = 0, 256, 0.3
rng = np.random.default_rng(SEED)
x = grid(N)
signal = 1 / (1.5 - np.cos(x))  # analytic, coefficients decay like (1.5 + sqrt(1.25))^-|k|
noisy = signal + SIGMA * rng.standard_normal(N)


def rel_error(y):
    return np.linalg.norm(y - signal) / np.linalg.norm(signal)


Ks = np.arange(0, N // 2 + 1)
errors = np.array([rel_error(lowpass(noisy, K)) for K in Ks])
K_best = Ks[np.argmin(errors)]

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.5))
ax1.plot(x, noisy, ".", color="grey", ms=3, label="noisy samples")
ax1.plot(x, signal, "k-", lw=2, label="true signal")
ax1.plot(x, lowpass(noisy, K_best), "-", color="#0072B2", lw=1.8, label=fr"filtered, $K={K_best}$")
ax1.plot(x, lowpass(noisy, 1), "--", color="#D55E00", lw=1.2, label=r"filtered, $K=1$ (too small)")
ax1.set_xlabel(r"$x$")
ax1.set_title(fr"Signal $1/(1.5-\cos x)$ with noise $\sigma={SIGMA}$, $N={N}$")
ax1.legend(fontsize=9, loc="upper right")

ax2.loglog(Ks[1:], errors[1:], "-", color="#0072B2", lw=1.6, label="filtered")
ax2.axhline(rel_error(noisy), color="grey", ls="--", lw=1, label="noisy (no filter)")
ax2.plot(K_best, errors.min(), "o", color="#0072B2", ms=8)
ax2.annotate(fr"best $K={K_best}$", (K_best, errors.min()), textcoords="offset points", xytext=(8, 8))
ax2.text(1.1, errors[1] * 0.95, "too small $K$:\nremoves signal (bias)", fontsize=9, va="top")
ax2.text(Ks[-1], errors[-1] * 0.85, "too large $K$:\nkeeps noise", fontsize=9, ha="right", va="top")
ax2.set_xlabel(r"cut-off $K$ (keep $|k|\leq K$), log scale")
ax2.set_ylabel(r"relative error $\|y_K-f\|_2/\|f\|_2$")
ax2.set_title("Error against the cut-off")
ax2.legend(fontsize=9, loc="lower right")
ax2.grid(True, which="both", alpha=0.3)
fig.tight_layout()
out = Path(__file__).resolve().parents[1] / "figures" / "a2_denoising.png"
fig.savefig(out, dpi=150)

print(f"seed={SEED}, N={N}, sigma={SIGMA}")
print(f"noisy error (no filter):  {rel_error(noisy):.3f}")
for K in (1, 3, K_best, 20, 64, N // 2):
    print(f"K={K:<4d} error {rel_error(lowpass(noisy, K)):.3f}")
print(f"best K = {K_best}, error {errors.min():.3f} ({rel_error(noisy) / errors.min():.1f}x smaller than noisy)")
print(f"saved {out}")
