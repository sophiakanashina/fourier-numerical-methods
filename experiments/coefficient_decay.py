"""Smoothness controls decay: |hat f_k| against k for four functions (report Section 2.5, Table 1).

Theory (derivative rule hat(f')_k = ik hat f_k):
    sawtooth x   (jump in f)          |hat f_k| = 1/k               slope -1
    |x|          (jump in f')         2/(pi k^2), k odd             slope -2
    |sin x|^3    (jump in f''')       ~ k^-4, k even                slope -4
    1/(2-cos x)  (analytic)           (2-sqrt3)^k/sqrt3 = rho^-k/sqrt3   straight line on semilog-y
The coefficients come from a DFT with N = 2^14 points (our coefficients(), i.e. fft/N); at that N
the aliasing error is far below what is plotted, except near machine precision.

Run from the repo root: python experiments/coefficient_decay.py   -> figures/coefficient_decay.png
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from fourier import coefficients, grid, wavenumbers

N = 2 ** 14
K_MAX = 1000


def to_symmetric(x):
    return (x + np.pi) % (2 * np.pi) - np.pi


def f_jump(x):
    s = to_symmetric(x)
    return np.where(np.isclose(np.abs(s), np.pi), 0.0, s)   # midpoint value at the jump (see dft_convergence.py)


functions = [
    # label, f, decay power p (None = geometric), colour, marker
    (r"$x$  (jump)", f_jump, 1, "#f2a600", "D"),
    (r"$|x|$  (kink)", lambda x: np.abs(to_symmetric(x)), 2, "#00b894", "^"),
    (r"$|\sin x|^3$  (jump in $f'''$)", lambda x: np.abs(np.sin(x)) ** 3, 4, "#f47230", "s"),
    (r"$1/(2-\cos x)$  (analytic)", lambda x: 1 / (2 - np.cos(x)), None, "#257de0", "o"),
]

x, k_all = grid(N), wavenumbers(N)
pos = (k_all >= 1) & (k_all <= K_MAX)
k = k_all[pos]                       # float array of integer values 1..K_MAX
mags = {label: np.abs(coefficients(f(x)))[pos] for label, f, *_ in functions}
rho = 2 + np.sqrt(3)

# Self-check against the exact coefficients we know in closed form.
assert np.allclose(mags[functions[0][0]][:50], 1 / k[:50], rtol=1e-4)   # aliasing ~ 3e-5 relative here
odd = k % 2 == 1
assert np.allclose(mags[functions[1][0]][odd][:25], 2 / (np.pi * k[odd][:25] ** 2), rtol=1e-4)
assert np.allclose(mags[functions[3][0]][:20], rho ** -k[:20] / np.sqrt(3), rtol=1e-9)

FLOOR = 1e-15   # below this the DFT values are round-off; keep them off the plot
fig, (ax_semi, ax_log) = plt.subplots(1, 2, figsize=(12, 4.8))
for label, _, p, colour, marker in functions:
    m = mags[label]; ok = m > FLOOR
    ax_semi.semilogy(k[ok & (k <= 60)], m[ok & (k <= 60)], marker=marker, ms=4, lw=0, color=colour, label=label)
    ax_log.loglog(k[ok], m[ok], marker=marker, ms=2.5, lw=0, color=colour, label=label)
    if p is not None:     # reference slope through the k = 10..1000 data, shifted up x3 so it does not hide them
        sel = ok & (k >= 10); C = np.exp(np.median(np.log(m[sel]) + p * np.log(k[sel])))
        ax_log.loglog(k[k >= 10], 3 * C * k[k >= 10] ** (-p), color="#666666", ls="--", lw=1.2)
        ax_log.text(K_MAX * 1.12, 3 * C * K_MAX ** (-p), rf"$k^{{-{p}}}$", color="#666666", fontsize=10, va="center")
kk = np.arange(1, 61)
ax_semi.semilogy(kk, 3 * rho ** -kk.astype(float) / np.sqrt(3), color="#666666", ls=":", lw=1.5, label=r"$\rho^{-k}$, $\rho=2+\sqrt{3}$")
ax_semi.set_title("Semilog: analytic $f$ decays geometrically (straight line)")
ax_log.set_title("Log-log: finite smoothness decays like $k^{-p}$ (slope $-p$)")
for ax in (ax_semi, ax_log):
    ax.set_xlabel("frequency $k$"); ax.set_ylabel(r"$|\hat f_k|$"); ax.set_ylim(1e-16, 3)
    ax.grid(True, which="major", color="#e7e7e7", lw=0.8)
ax_log.set_xlim(0.8, 2500)
ax_semi.legend(fontsize=9, loc="upper right")
fig.tight_layout()
out = Path(__file__).resolve().parents[1] / "figures" / "coefficient_decay.png"
fig.savefig(out, dpi=150)

print(f"N = {N}; fitted log-log slopes over the nonzero coefficients with 16 <= k <= 256 (expected -1, -2, -4):")
for label, _, p, *_ in functions[:3]:
    m = mags[label]; sel = (m > FLOOR) & (k >= 16) & (k <= 256)
    print(f"  {label:35s} slope {np.polyfit(np.log(k[sel]), np.log(m[sel]), 1)[0]:.2f}")
m = mags[functions[3][0]]; sel = (m > 1e-14)
rate = -np.polyfit(k[sel], np.log10(m[sel]), 1)[0]
print(f"Analytic: log10 |hat f_k| drops {rate:.4f} per unit k; theory log10(rho) = {np.log10(rho):.4f}; "
      f"reaches 1e-15 at k = {int(k[m < 1e-15][0])}")
print(f"saved {out}")
