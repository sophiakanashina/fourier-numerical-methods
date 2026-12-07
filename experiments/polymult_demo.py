"""A4: multiply two polynomials with the FFT. When does it beat direct convolution?

Product coefficients = linear convolution of the coefficient vectors.
    np.convolve           direct sum, O(n^2) operations, compiled C
    poly_multiply         our zero-padded radix-2 FFT (fourier.polymult), O(n log n), recursive Python
    same with numpy.fft   the identical algorithm with a compiled FFT, to separate algorithm from implementation
Each pair of polynomials has n = 2^m coefficients (degree n - 1), random integers in [-9, 9]; times are the
best of REPEATS runs (timeit), as in fft_timing.py. Rounding the FFT result to integers recovers the exact
product while every coefficient error is below 1/2, which we check.

Run from the repo root: python experiments/polymult_demo.py   -> figures/polymult_timing.png
"""
import timeit
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from fourier.polymult import poly_multiply

SEED, REPEATS = 0, 7
rng = np.random.default_rng(SEED)
n_values = 2 ** np.arange(6, 17)          # coefficients per polynomial: 2^6 .. 2^16 (degree n - 1)


def numpy_fft_multiply(a, b):
    n = len(a) + len(b) - 1; L = 1 << (n - 1).bit_length()
    return np.fft.irfft(np.fft.rfft(a, L) * np.fft.rfft(b, L), L)[:n]


methods = [
    ("np.convolve (direct)", np.convolve, "#f47230", "s"),
    ("our FFT (poly_multiply)", poly_multiply, "#257de0", "o"),
    ("same algorithm, numpy.fft", numpy_fft_multiply, "#00b894", "^"),
]


def best_time(fn, a, b):
    t = timeit.Timer(lambda: fn(a, b))
    number, _ = t.autorange()
    return min(t.repeat(repeat=REPEATS, number=number)) / number


times = {label: [] for label, *_ in methods}
max_err = []
for n in n_values:
    a, b = rng.integers(-9, 10, n).astype(float), rng.integers(-9, 10, n).astype(float)
    exact = np.convolve(a, b)
    err = np.max(np.abs(poly_multiply(a, b) - exact)); max_err.append(err)
    assert err < 0.5, "rounding would no longer recover the exact integer product"
    for label, fn, *_ in methods:
        times[label].append(best_time(fn, a, b))
    print(f"n=2^{int(np.log2(n)):2d} (degree {n - 1:5d}): " +
          "  ".join(f"{l} {times[l][-1]:.3e} s" for l in times) + f"   max |error| {err:.1e}", flush=True)
times = {k: np.array(v) for k, v in times.items()}


def crossover(label):
    wins = np.where(times[label] < times["np.convolve (direct)"])[0]
    return None if len(wins) == 0 else int(n_values[wins[0]])


fig, ax = plt.subplots(figsize=(7.5, 5))
for label, _, colour, marker in methods:
    ax.loglog(n_values - 1, times[label], marker=marker, ms=5, lw=2, color=colour, label=label)
d = n_values - 1
ax.loglog(d, times["np.convolve (direct)"][-1] * (d / d[-1]) ** 2, color="#666666", ls="--", lw=1.2, label=r"$\propto n^2$")
nlogn = n_values * np.log2(n_values)
ax.loglog(d, times["our FFT (poly_multiply)"][-1] * nlogn / nlogn[-1], color="#666666", ls=":", lw=1.2, label=r"$\propto n\log_2 n$")
ax.set_xlabel("degree of each polynomial"); ax.set_ylabel(f"time per product (s), best of {REPEATS}")
ax.set_title("Polynomial multiplication: direct vs FFT")
ax.grid(True, which="major", color="#e7e7e7", lw=0.8); ax.legend(fontsize=9)
fig.tight_layout()
out = Path(__file__).resolve().parents[1] / "figures" / "polymult_timing.png"
fig.savefig(out, dpi=150)

print()
for label in ("our FFT (poly_multiply)", "same algorithm, numpy.fft"):
    n = crossover(label)
    print(f"{label}: " + ("no crossover within the tested range (degree up to "
                          f"{n_values[-1] - 1})" if n is None else
                          f"first beats np.convolve at n = {n} coefficients (degree {n - 1})"))
print(f"largest coefficient error before rounding: {max(max_err):.1e} (must stay < 0.5)")
print(f"seed={SEED}, repeats={REPEATS}")
print(f"saved {out}")
