"""How accurate is the FFT in floating point? Relative round-off error against N.

Theory (Higham, Accuracy and Stability, Ch. 24 and Ch. 4):
    FFT        each output passes through log2 N butterfly levels  -> error ~ eps * log2 N
    naive DFT  each output is a sum of N terms (and needs twiddles of angle up to 2 pi N)
                                                                  -> error up to ~ eps * N
Two measurements:
  (left)  forward error against an mpmath reference with DIGITS decimal digits, N <= 2^10.
          The input is a double vector, so the reference is the exact DFT of exactly that input.
  (right) round-trip  ||ifft(fft(x)) - x|| / ||x||, which needs no reference, for N up to 2^18.
Inverse of our FFT and of the naive DFT: ifft(X) = conj(fft(conj(X))) / N.

Run from the repo root: python experiments/fft_roundoff.py   -> figures/fft_roundoff.png
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mpmath
import numpy as np

from fourier import dft_naive, fft_radix2

SEED, DIGITS, TRIALS = 0, 50, 3
mpmath.mp.dps = DIGITS
eps = np.finfo(float).eps
rng = np.random.default_rng(SEED)

N_ref = 2 ** np.arange(2, 11)             # mpmath reference: 2^2 .. 2^10 (cost N^2 in 50-digit arithmetic)
N_trip = 2 ** np.arange(2, 19)            # round trip: 2^2 .. 2^18
NAIVE_MAX = 2 ** 12                       # naive DFT builds an N x N matrix (268 MB at 2^12)

methods = [
    # label, forward transform, largest N, colour, marker
    ("naive DFT", dft_naive, NAIVE_MAX, "#f47230", "s"),
    ("our radix-2 FFT", fft_radix2, N_trip[-1], "#257de0", "o"),
    ("numpy.fft.fft", np.fft.fft, N_trip[-1], "#00b894", "^"),
]


def random_vector(N):
    return rng.standard_normal(N) + 1j * rng.standard_normal(N)


def dft_mpmath(x):
    """Exact (to DIGITS digits) raw DFT S_k = sum_j x_j w^{jk}, w = e^{-2 pi i/N}; uses w^{jk} = w^{jk mod N}."""
    N = len(x)
    w = [mpmath.expjpi(mpmath.mpf(-2 * m) / N) for m in range(N)]
    xs = [mpmath.mpc(complex(v)) for v in x]
    return np.array([complex(mpmath.fsum(xs[j] * w[(j * k) % N] for j in range(N))) for k in range(N)])


def rel_err(a, b):
    return np.linalg.norm(a - b) / np.linalg.norm(b)


def inverse(fn, X):
    return np.conj(fn(np.conj(X))) / len(X)


# Self-check: the mpmath reference agrees with numpy to round-off, and the inverse trick works.
x = random_vector(16)
assert rel_err(np.fft.fft(x), dft_mpmath(x)) < 1e-14
assert rel_err(inverse(fft_radix2, fft_radix2(x)), x) < 1e-14

# ---------------------------------------------------------------------------
# 1. Forward error against the mpmath reference (mean over TRIALS random inputs).
# ---------------------------------------------------------------------------
err_ref = {label: np.zeros(len(N_ref)) for label, *_ in methods}
for i, N in enumerate(N_ref):
    for _ in range(TRIALS):
        x = random_vector(N)
        S = dft_mpmath(x)
        for label, fn, *_ in methods:
            err_ref[label][i] += rel_err(fn(x), S) / TRIALS
    print(f"reference N=2^{int(np.log2(N)):2d}: " + "  ".join(f"{l} {err_ref[l][i]:.2e}" for l in err_ref), flush=True)

# ---------------------------------------------------------------------------
# 2. Round-trip error (mean over TRIALS random inputs).
# ---------------------------------------------------------------------------
err_trip = {label: np.full(len(N_trip), np.nan) for label, *_ in methods}
for i, N in enumerate(N_trip):
    xs = [random_vector(N) for _ in range(TRIALS)]
    for label, fn, N_max, *_ in methods:
        if N <= N_max:
            err_trip[label][i] = np.mean([rel_err(inverse(fn, fn(x)), x) for x in xs])
    print(f"round trip N=2^{int(np.log2(N)):2d}: " + "  ".join(f"{l} {err_trip[l][i]:.2e}" for l in err_trip),
          flush=True)

# ---------------------------------------------------------------------------
# 3. Plot.
# ---------------------------------------------------------------------------
fig, (ax_ref, ax_trip) = plt.subplots(1, 2, figsize=(12, 4.8), sharey=True)
for ax, Ns, errs in ((ax_ref, N_ref, err_ref), (ax_trip, N_trip, err_trip)):
    for label, _, _, colour, marker in methods:
        ok = ~np.isnan(errs[label])
        ax.loglog(Ns[ok], errs[label][ok], marker=marker, ms=5, lw=2, color=colour, label=label)
    ax.loglog(Ns, eps * np.log2(Ns), color="#666666", ls=":", lw=1.5, label=r"$\varepsilon\log_2 N$")
    ax.loglog(Ns, eps * Ns, color="#666666", ls="--", lw=1.2, label=r"$\varepsilon N$")
    ax.set_xlabel(r"transform length $N$")
    ax.grid(True, which="major", color="#e7e7e7", lw=0.8)
ax_ref.set_ylabel("relative error (2-norm)")
ax_ref.set_title(f"Forward error vs mpmath ({DIGITS} digits)")
ax_trip.set_title(r"Round trip $\|\mathrm{ifft}(\mathrm{fft}(x))-x\|\,/\,\|x\|$")
ax_ref.legend(fontsize=9, loc="upper left")
fig.tight_layout()
out = Path(__file__).resolve().parents[1] / "figures" / "fft_roundoff.png"
fig.savefig(out, dpi=150)

# ---------------------------------------------------------------------------
# 4. Numbers for the report.
# ---------------------------------------------------------------------------
print(f"\neps = {eps:.2e};  at N = 2^10: eps*log2 N = {eps * 10:.1e},  eps*N = {eps * 1024:.1e}")
print("Fitted log-log slopes over the reference range N = 2^4..2^10 (log N growth ~ 0.2-0.4, N growth ~ 1):")
fit = N_ref >= 16
for label in err_ref:
    print(f"  {label:16s} {np.polyfit(np.log(N_ref[fit]), np.log(err_ref[label][fit]), 1)[0]:.2f}")
i12 = np.where(N_trip == NAIVE_MAX)[0][0]
print(f"Round trip at N = 2^12: " + ", ".join(f"{l} {err_trip[l][i12]:.1e}" for l in err_trip))
print(f"Round trip at N = 2^18: our FFT {err_trip['our radix-2 FFT'][-1]:.1e}, numpy {err_trip['numpy.fft.fft'][-1]:.1e}")
print(f"seed={SEED}, digits={DIGITS}, trials={TRIALS}")
print(f"saved {out}")
