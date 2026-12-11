"""Gibbs phenomenon for the sawtooth f(x)=x. Run from repo root: python experiments/gibbs_sawtooth.py"""
from pathlib import Path
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def S(n, x):
    k = np.arange(1, n+1)[:, None]
    return (2*(-1.0)**(k+1)/k * np.sin(k*x)).sum(0)

x = np.linspace(-3*np.pi, 3*np.pi, 6000)
saw = (x + np.pi) % (2*np.pi) - np.pi
cols = {5:"#E69F00", 20:"#009E73", 80:"#0072B2"}

fig = plt.figure(figsize=(12, 9))
gs = fig.add_gridspec(2, 2, height_ratios=[1, 1])

# (1) full picture
ax = fig.add_subplot(gs[0, :])
ax.plot(x, saw, color="k", lw=2, label=r"$f(x)=x$, extended periodically")
for n, c in cols.items():
    ax.plot(x, S(n, x), color=c, lw=1.2, label=fr"$S_{{{n}}}f$")
for m in [-3, -1, 1, 3]:
    ax.axvline(m*np.pi, color="grey", ls=":", lw=0.8)
ax.set_xticks([-3*np.pi,-2*np.pi,-np.pi,0,np.pi,2*np.pi,3*np.pi])
ax.set_xticklabels([r"$-3\pi$",r"$-2\pi$",r"$-\pi$","0",r"$\pi$",r"$2\pi$",r"$3\pi$"])
ax.set_title("1. The sawtooth and its partial sums: good everywhere except near the jumps (dotted lines)")
ax.legend(loc="upper left", fontsize=9, ncol=4)

# (2) zoom near the jump at x = pi
ax = fig.add_subplot(gs[1, 0])
xz = np.linspace(np.pi-1.2, np.pi, 3000)
ax.plot(xz, xz, color="k", lw=2, label="f")
peak = 2*0.5*np.pi*1.17897974  # pi * Si(pi)/(pi/2) = 2 Si(pi)
for n, c in cols.items():
    y = S(n, xz); i = y.argmax()
    ax.plot(xz, y, color=c, lw=1.4, label=fr"$S_{{{n}}}f$")
    ax.plot(xz[i], y[i], "o", color=c)
ax.axhline(np.pi, color="k", ls="--", lw=0.8)
ax.axhline(peak, color="crimson", ls="--", lw=0.8)
ax.annotate("", xy=(np.pi-1.12, peak), xytext=(np.pi-1.12, np.pi),
            arrowprops=dict(arrowstyle="<->", color="crimson"))
ax.text(np.pi-1.09, (peak+np.pi)/2, r"overshoot $\approx 0.56$" "\n" r"$\approx 9\%$ of jump $2\pi$",
        color="crimson", va="center", fontsize=10)
ax.set_xlim(np.pi-1.2, np.pi+0.02); ax.set_ylim(1.8, 4.0)
ax.set_xlabel(r"$x$ (zoomed in, just left of the jump at $\pi$)")
ax.set_title("2. Zoom near the jump: as n grows the peak settles\n≈0.56 above f and squeezes toward the jump")
ax.legend(fontsize=9, loc="lower right")

# (3) why L2 error still -> 0
ax = fig.add_subplot(gs[1, 1])
ns = np.arange(1, 401)
xg = np.linspace(-np.pi, np.pi, 40001)[1:-1]
maxerr, l2err = [], []
for n in ns:
    e = S(n, xg) - xg
    # max error away from the endpoint itself (overshoot region)
    maxerr.append(np.max(S(n, xg)) - np.pi)
    l2err.append(np.sqrt(4*np.pi*np.sum(1/np.arange(n+1, 200000)**2)))
ax.loglog(ns, maxerr, color="crimson", lw=2, label="height of the overshoot")
ax.loglog(ns, l2err, color="#0072B2", lw=2, label=r"$\|f-S_nf\|_2$ (average error)")
ax.loglog(ns, 3.5*ns**-0.5, color="#0072B2", ls=":", lw=1, label=r"slope $n^{-1/2}$")
ax.set_xlabel(r"$n$ (number of terms)")
ax.set_title("3. The overshoot levels off at ≈0.56 and never goes away,\nbut the average error keeps shrinking like n^(-1/2)")
ax.legend(fontsize=9); ax.grid(True, which="both", alpha=0.3)

fig.tight_layout()
out = Path(__file__).resolve().parents[1] / "figures" / "gibbs_sawtooth.png"
fig.savefig(out, dpi=150)
from scipy.special import sici
si_pi = sici(np.pi)[0]
print(f"limit of the peak: 2 Si(pi) = {2 * si_pi:.4f}  (pi = {np.pi:.4f}), overshoot {2 * si_pi - np.pi:.4f}"
      f" = {(2 * si_pi - np.pi) / (2 * np.pi):.1%} of the jump 2 pi")
print("measured overshoot max S_n f - pi:", ", ".join(f"n={n}: {maxerr[n - 1]:.4f}" for n in (5, 20, 80, 400)))
print(f"saved {out}")
