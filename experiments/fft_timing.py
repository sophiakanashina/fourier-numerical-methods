"""How fast is the FFT? Wall time of the naive DFT, our radix-2 FFT and numpy.fft against N.

Theory (report Section 3.2):
    naive DFT  = matrix-vector product            -> T ~ N^2
    radix-2    T(N) = 2 T(N/2) + cN               -> T ~ N log2 N
    numpy.fft  same order, compiled C (pocketfft)  -> same slope, smaller constant

Each time is the MINIMUM over REPEATS runs (timeit): the minimum is the run least disturbed
by the operating system, so it is the best estimate of the algorithm's own cost.
The naive DFT stops at 2^12: its N x N complex matrix is N^2 * 16 bytes = 268 MB there.

Run from the repo root: python experiments/fft_timing.py   -> figures/fft_timing.png
"""
import platform
import timeit
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from fourier import dft_naive, fft_radix2

SEED, REPEATS = 0, 7
N_values = 2 ** np.arange(6, 19)          # 2^6 .. 2^18
NAIVE_MAX = 2 ** 12

rng = np.random.default_rng(SEED)
methods = [
    # label, function, largest N, colour, marker
    ("naive DFT", dft_naive, NAIVE_MAX, "#f47230", "s"),
    ("our radix-2 FFT", fft_radix2, N_values[-1], "#257de0", "o"),
    ("numpy.fft.fft", np.fft.fft, N_values[-1], "#00b894", "^"),
]


def cpu_name():
    try:
        return next(l.split(":", 1)[1].strip() for l in open("/proc/cpuinfo") if l.startswith("model name"))
    except (OSError, StopIteration):  # not Linux: fall back to what platform knows
        return platform.processor() or platform.machine()


def best_time(fn, x):
    """Minimum seconds per call over REPEATS runs; autorange picks how many calls per run (>= 0.2 s)."""
    t = timeit.Timer(lambda: fn(x))
    number, _ = t.autorange()
    return min(t.repeat(repeat=REPEATS, number=number)) / number


# Self-check: all three give the same numbers (the FFT changes the cost, not the result).
x = rng.standard_normal(256) + 1j * rng.standard_normal(256)
assert np.allclose(dft_naive(x), np.fft.fft(x)) and np.allclose(fft_radix2(x), np.fft.fft(x))

times = {label: [] for label, *_ in methods}
for N in N_values:
    x = rng.standard_normal(N) + 1j * rng.standard_normal(N)
    for label, fn, N_max, *_ in methods:
        times[label].append(best_time(fn, x) if N <= N_max else np.nan)
    print(f"N=2^{int(np.log2(N)):2d}: " + "  ".join(f"{label} {times[label][-1]:.3e} s" for label, *_ in methods),
          flush=True)
times = {k: np.array(v) for k, v in times.items()}

# ---------------------------------------------------------------------------
# Plot: log-log, reference lines anchored at the last point of the curve they describe.
# ---------------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(7.5, 5))
for label, _, _, colour, marker in methods:
    ok = ~np.isnan(times[label])
    ax.loglog(N_values[ok], times[label][ok], marker=marker, ms=5, lw=2, color=colour, label=label)

naive = times["naive DFT"]; i_n = np.where(~np.isnan(naive))[0][-1]
ref_N = N_values[: i_n + 1]
ax.loglog(ref_N, naive[i_n] * (ref_N / ref_N[-1]) ** 2, color="#666666", ls="--", lw=1.2, label=r"$\propto N^2$")
nlogn = N_values * np.log2(N_values)
for label in ("our radix-2 FFT", "numpy.fft.fft"):
    ax.loglog(N_values, times[label][-1] * nlogn / nlogn[-1], color="#666666", ls=":", lw=1.2,
              label=r"$\propto N\log_2 N$" if label.startswith("our") else None)
ax.set_xlabel(r"transform length $N$")
ax.set_ylabel("time per transform (s), best of %d" % REPEATS)
ax.set_title("Naive DFT vs FFT: run time")
ax.grid(True, which="major", color="#e7e7e7", lw=0.8)
ax.legend(fontsize=9)
fig.tight_layout()
out = Path(__file__).resolve().parents[1] / "figures" / "fft_timing.png"
fig.savefig(out, dpi=150)

# ---------------------------------------------------------------------------
# Numbers for the report.
# ---------------------------------------------------------------------------
own, npf = times["our radix-2 FFT"], times["numpy.fft.fft"]
fit = N_values >= 2 ** 10
print("\nFitted log-log slopes (N^2 -> 2, N log N -> just above 1):")
for label in times:
    ok = fit & ~np.isnan(times[label]) if label != "naive DFT" else (N_values >= 2 ** 8) & ~np.isnan(naive)
    print(f"  {label:16s} {np.polyfit(np.log(N_values[ok]), np.log(times[label][ok]), 1)[0]:.2f}")
print(f"\nAt N = 2^{int(np.log2(N_values[i_n]))} (largest naive): naive {naive[i_n]:.3e} s, "
      f"our FFT {own[i_n]:.3e} s, numpy {npf[i_n]:.3e} s")
print(f"  speed-up naive / our FFT = {naive[i_n] / own[i_n]:.0f}x,  naive / numpy = {naive[i_n] / npf[i_n]:.0f}x")
print(f"  N / log2 N = {N_values[i_n] / np.log2(N_values[i_n]):.0f}  (the operation-count ratio, constants aside)")
print(f"At N = 2^18: our FFT / numpy = {own[-1] / npf[-1]:.0f}x  (same order, constant factor)")
print(f"\nseed={SEED}, repeats={REPEATS}, Python {platform.python_version()}, NumPy {np.__version__}, "
      f"{cpu_name()} / {platform.platform()}")
print(f"saved {out}")
