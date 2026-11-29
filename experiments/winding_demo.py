"""The DFT coefficient as a centre of mass (the 3Blue1Brown "winding" picture).

tilde f_k = (1/N) sum_j f(x_j) e^{-i k x_j}:
each term is the sample value f(x_j) placed at angle -k x_j (the samples wound k times around 0),
and (1/N) sum is the average of these N points, i.e. their centre of mass.

f(x) = 1 + cos 3x has hat f_0 = 1, hat f_{+-3} = 1/2 and nothing else, so with N = 16 samples:
    winding k = 2: points spread evenly        -> centre of mass 0     (= tilde f_2)
    winding k = 3: points pile up on one side  -> centre of mass 1/2   (= tilde f_3)

Run from the repo root: python experiments/winding_demo.py   -> figures/winding_demo.png
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from fourier import coefficients, grid


def f(x):
    return 1 + np.cos(3 * x)


N = 16
x_samples = grid(N)
x_curve = np.linspace(0, 2 * np.pi, 2000)
dft = coefficients(f(x_samples))          # dft[k] = tilde f_k for k >= 0

fig, axes = plt.subplots(1, 2, figsize=(10, 5))
for ax, k in zip(axes, (2, 3)):
    wound_curve = f(x_curve) * np.exp(-1j * k * x_curve)        # whole function wound k times
    wound_samples = f(x_samples) * np.exp(-1j * k * x_samples)  # the N samples wound k times
    centre_of_mass = wound_samples.mean()                       # = (1/N) sum = tilde f_k
    assert np.isclose(centre_of_mass, dft[k])

    ax.plot(wound_curve.real, wound_curve.imag, color="#c2c2c2", lw=1.5, zorder=1)
    ax.plot(wound_samples.real, wound_samples.imag, "o", color="#257de0", ms=8, zorder=2,
            label=rf"$f(x_j)\,e^{{-i{k}x_j}}$, $j=0,\dots,{N - 1}$")
    ax.plot(centre_of_mass.real, centre_of_mass.imag, "X", color="#f47230", ms=16, mec="white", mew=1.5,
            zorder=3, label=rf"centre of mass $=\tilde f_{k} = {abs(centre_of_mass):.2f}$")
    ax.axhline(0, color="#e7e7e7", lw=0.8, zorder=0)
    ax.axvline(0, color="#e7e7e7", lw=0.8, zorder=0)
    ax.set_aspect("equal")
    ax.set_xlim(-2.3, 2.3)
    ax.set_ylim(-2.3, 2.6)
    ax.set_xlabel("real part")
    ax.set_ylabel("imaginary part")
    if k == 3:
        title = r"winding at $k=3$: $f$ contains frequency 3" + "\n" + r"points pile up, centre of mass $=\hat f_3=\frac{1}{2}$"
    else:
        title = r"winding at $k=2$: $f$ has no frequency 2" + "\n" + r"points spread evenly, centre of mass $=0$"
    ax.set_title(title, fontsize=11)
    ax.legend(fontsize=9, loc="upper center", frameon=False)

fig.suptitle(r"$f(x)=1+\cos 3x$, $N=16$ samples wound around the origin", fontsize=12)
fig.tight_layout()
out = Path(__file__).resolve().parents[1] / "figures" / "winding_demo.png"
fig.savefig(out, dpi=150)

for k in range(5):
    print(f"tilde f_{k} = {dft[k].real:+.3f}{dft[k].imag:+.3f}i")
print(f"saved {out}")
