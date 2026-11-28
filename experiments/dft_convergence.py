"""How accurate are the DFT coefficients? Error vs N for four functions of different smoothness.

Measures  E(N) = max over |k| < N/2 of |c_k - hat f_k|,  c_k = DFT coefficient (fft/N), hat f_k = exact.
Theory (aliasing formula, report Eq. aliasing): c_k - hat f_k = sum_{p != 0} hat f_{k+pN}, so the error is
about the size of the coefficients near |k| = N/2:
    jump  (|hat f_k| ~ 1/k)   -> E ~ N^-1
    kink  (~ 1/k^2)           -> E ~ N^-2
    |sin x|^3 (~ 1/k^4)       -> E ~ N^-4
    analytic (~ rho^-|k|)     -> E ~ rho^(-N/2), rho = 2 + sqrt(3)

Run from the repo root: python experiments/dft_convergence.py   -> figures/dft_convergence.png
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from fourier import coefficients, grid, wavenumbers

# ---------------------------------------------------------------------------
# 1. Test functions, sampled on the grid [0, 2pi). Each is the periodic extension of
#    a function on [-pi, pi], so we first map x in [0, 2pi) to s in [-pi, pi).
# ---------------------------------------------------------------------------
def to_symmetric(x):
    return (x + np.pi) % (2 * np.pi) - np.pi


def f_analytic(x):
    return 1 / (2 - np.cos(x))


def f_sin3(x):
    return np.abs(np.sin(x)) ** 3


def f_kink(x):
    return np.abs(to_symmetric(x))


def f_jump(x):
    s = to_symmetric(x)
    # At the jump (x = pi) the periodic extension of f(x) = x is undefined. The Fourier
    # series converges to the midpoint (pi + (-pi))/2 = 0 there, and the aliasing formula
    # assumes that value, so we sample the midpoint.
    s = np.where(np.isclose(np.abs(s), np.pi), 0.0, s)
    return s


# ---------------------------------------------------------------------------
# 2. Exact Fourier coefficients hat f_k = (1/2pi) int_{-pi}^{pi} f(x) e^{-ikx} dx.
# ---------------------------------------------------------------------------
def exact_analytic(k):
    return (2 - np.sqrt(3)) ** np.abs(k) / np.sqrt(3)


def exact_kink(k):
    # hat f_0 = pi/2;  hat f_k = ((-1)^k - 1)/(pi k^2) for k != 0  (notes_from_discussions.md section 15)
    k = np.asarray(k, dtype=float)
    k_safe = np.where(k == 0, 1.0, k)
    return np.where(k == 0, np.pi / 2, ((-1.0) ** np.abs(k) - 1) / (np.pi * k_safe**2))


def exact_jump(k):
    # hat f_0 = 0;  hat f_k = i (-1)^k / k for k != 0  (notes_from_discussions.md section 10)
    k = np.asarray(k, dtype=float)
    k_safe = np.where(k == 0, 1.0, k)
    return np.where(k == 0, 0.0, 1j * (-1.0) ** np.abs(k) / k_safe)


def exact_sin3(k):
    # |sin x|^3 is even, so hat f_k = (1/pi) int_0^pi sin^3(x) cos(kx) dx,
    # and sin^3 x = (3 sin x - sin 3x)/4 on [0, pi].
    # int_0^pi sin(mx) cos(kx) dx = (I(m+k) + I(m-k))/2  with  I(p) = int_0^pi sin(px) dx = (1 - (-1)^p)/p.
    def I(p):
        p = np.asarray(p, dtype=float)
        p_safe = np.where(p == 0, 1.0, p)
        return np.where(p == 0, 0.0, (1 - (-1.0) ** np.abs(p)) / p_safe)

    def J(m, k):
        return (I(m + k) + I(m - k)) / 2

    k = np.asarray(k, dtype=float)
    return (0.75 * J(1, k) - 0.25 * J(3, k)) / np.pi


functions = [
    # label, f, exact coefficients, colour, marker
    (r"$1/(2-\cos x)$  (analytic)", f_analytic, exact_analytic, "#257de0", "o"),
    (r"$|\sin x|^3$  (jump in $f'''$)", f_sin3, exact_sin3, "#f47230", "s"),
    (r"$|x|$  (kink)", f_kink, exact_kink, "#00b894", "^"),
    (r"$x$  (jump)", f_jump, exact_jump, "#f2a600", "D"),
]

# Self-check of the exact formulas against a very fine DFT (aliasing error ~1e-16 there,
# except for the jump, whose 1/k tail needs the looser tolerance).
N_check = 4096
k_check = wavenumbers(N_check)
inside = np.abs(k_check) < 20
for label, f, exact, _, _ in functions:
    c_check = coefficients(f(grid(N_check)))
    assert np.max(np.abs(c_check[inside] - exact(k_check[inside]))) < 1e-5, label


# ---------------------------------------------------------------------------
# 3. Error E(N) for even N from 4 to 1024.
# ---------------------------------------------------------------------------
def dft_error(f, exact, N):
    x = grid(N)
    c = coefficients(f(x))                 # DFT coefficients, NumPy order
    k = wavenumbers(N)
    below_nyquist = np.abs(k) < N / 2      # the Nyquist mode k = -N/2 has no single exact partner
    return np.max(np.abs(c[below_nyquist] - exact(k[below_nyquist])))


N_values = np.array(sorted(set(range(4, 129, 4)) | {160, 192, 256, 320, 384, 512, 640, 768, 1024}))
errors = {label: np.array([dft_error(f, exact, N) for N in N_values]) for label, f, exact, _, _ in functions}

# ---------------------------------------------------------------------------
# 4. Plot: semilog (left) shows geometric decay as a straight line, log-log (right) shows powers of N.
# ---------------------------------------------------------------------------
fig, (ax_semi, ax_log) = plt.subplots(1, 2, figsize=(12, 4.8))
eps = np.finfo(float).eps

for label, _, _, colour, marker in functions:
    E = np.maximum(errors[label], 1e-17)   # exact zeros would vanish on a log axis
    ax_semi.semilogy(N_values, E, marker=marker, ms=5, lw=2, color=colour, label=label)
    ax_log.loglog(N_values, E, marker=marker, ms=4, lw=2, color=colour, label=label)

small_N = N_values <= 128
ax_semi.set_xlim(0, 130)
ax_semi.set_title("Semilog: the analytic case is a straight line (geometric decay)")
rho = 2 + np.sqrt(3)
ax_semi.semilogy(N_values[small_N], 0.6 * rho ** (-N_values[small_N] / 2), color="#666666", ls=":", lw=1.5,
                 label=r"$\rho^{-N/2}$, $\rho=2+\sqrt{3}$")

# reference slopes through the last point of each algebraic curve
for power, label in [(1, r"$x$  (jump)"), (2, r"$|x|$  (kink)"), (4, r"$|\sin x|^3$  (jump in $f'''$)")]:
    E = errors[label]
    anchor_N, anchor_E = N_values[-1], E[-1]
    ref = 4 * anchor_E * (N_values / anchor_N) ** (-power)   # shifted up x4 so it doesn't hide the data
    ref_range = N_values >= 64
    ax_log.loglog(N_values[ref_range], ref[ref_range], color="#666666", ls="--", lw=1.2)
    ax_log.text(anchor_N * 1.08, ref[-1], rf"$N^{{-{power}}}$", color="#666666", fontsize=10, va="center")

ax_log.set_xlim(3, 2000)
ax_log.set_title("Log-log: finite smoothness gives straight lines with slope $-p$")
for ax in (ax_semi, ax_log):
    ax.axhline(eps, color="#c2c2c2", lw=1)
    ax.set_xlabel(r"number of grid points $N$")
    ax.set_ylabel(r"$\max_{|k|<N/2} |\tilde f_k - \hat f_k|$")
    ax.set_ylim(1e-17, 3)
    ax.grid(True, which="major", color="#e7e7e7", lw=0.8)
ax_semi.text(70, eps * 2.5, "machine precision", color="#666666", fontsize=9)
ax_semi.legend(fontsize=9, loc="upper right")

fig.tight_layout()
out = Path(__file__).resolve().parents[1] / "figures" / "dft_convergence.png"
fig.savefig(out, dpi=150)

# ---------------------------------------------------------------------------
# 5. Numbers for the report.
# ---------------------------------------------------------------------------
print("Error E(N) at selected N:")
for N in (8, 16, 32, 64, 256, 1024):
    i = np.where(N_values == N)[0][0]
    row = "  ".join(f"{errors[label][i]:.2e}" for label, *_ in functions)
    print(f"  N={N:5d}:  {row}")
print("  columns:", [label for label, *_ in functions])

print("\nFitted log-log slopes over N = 64..1024 (expected -4, -2, -1):")
fit = (N_values >= 64)
for label, *_ in functions[1:]:
    slope = np.polyfit(np.log(N_values[fit]), np.log(errors[label][fit]), 1)[0]
    print(f"  {label:35s} slope {slope:.2f}")

geo = (N_values >= 8) & (errors[functions[0][0]] > 1e-14)
rate = np.polyfit(N_values[geo], np.log10(errors[functions[0][0]][geo]), 1)[0]
print(f"\nAnalytic case: log10 E drops by {-rate:.3f} per extra grid point; "
      f"theory log10(rho)/2 = {np.log10(rho) / 2:.3f}")
first_eps = N_values[errors[functions[0][0]] < 1e-15][0]
print(f"Analytic case reaches 1e-15 at N = {first_eps}")
print(f"saved {out}")
