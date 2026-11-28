# Workflow: the 3-hour sprint (all three in one room)

**Goal:** all code, tests and figures merged on `main`, and everyone has started their own report sections in Overleaf.
**Roles:** Sophia = **A** (DFT as approximation) · Sandu = **B** (FFT as algorithm) · Claudia = **C** (applications).

> **Claude Code users:** read `PROJECT_CONTEXT.md` first, then this file. Do **only** the section for your person below, edit **only** the files listed there, and follow the conventions in `PROJECT_CONTEXT.md` §7.
> Tell it something like: *"Read PROJECT_CONTEXT.md and docs/workflow.md. I am Sandu (B). Plan my section, then implement it."*

---

## 1. The one rule: each person only edits their own files

Git only has conflicts when two people change the same file. So:

| | Sophia (A) | Sandu (B) | Claudia (C) |
|---|---|---|---|
| Branch | `sophia/dft` | `sandu/fft` | `claudia/applications` |
| Shared code | `src/fourier/interpolation.py` (new) | `src/fourier/polymult.py` (new) | `src/fourier/spectral.py`, `src/fourier/applications.py` |
| Tests | `tests/test_interpolation.py` | `tests/test_polymult.py` | `tests/test_spectral.py`, `tests/test_applications.py` |
| Experiments | `experiments/dft_convergence.py`, `experiments/runge_trig_vs_poly.py`, `experiments/aliasing_demo.py` (optional) | `experiments/fft_timing.py`, `experiments/fft_roundoff.py`, `experiments/coefficient_decay.py`, `experiments/polymult_demo.py` | `experiments/a1_compression.py`, `experiments/a2_denoising.py`, `experiments/a3_spectral_vs_fd.py` |
| Figures (in `figures/`) | `dft_convergence.png`, `runge_trig_vs_poly.png`, `aliasing_demo.png` | `fft_timing.png`, `fft_roundoff.png`, `coefficient_decay.png` | `a1_compression.png`, `a2_denoising.png`, `a3_spectral_vs_fd.png` (**headline**) |
| Report sections | see `report/README.md` | | |

**Nobody edits:** `src/fourier/__init__.py`, `src/fourier/transforms.py` (done and shared), `PROJECT_CONTEXT.md` (Sophia only), `report/main.tex` (Sophia only).
Import directly from the module instead of adding to `__init__.py`:
```python
from fourier import grid, wavenumbers, coefficients          # already exported
from fourier.spectral import solve_linear_periodic            # your new module
```

**Figure names are fixed** (the report skeleton already points to them). Keep them exactly as in the table.

---

## 2. Timeline

| Time | What | Done when |
|---|---|---|
| **0:00–0:15** | Setup (section 3). Sandu and Claudia accept the GitHub invite first. | `pytest` passes for everyone, you are on your branch |
| **0:15–1:00** | Shared functions + their tests | your new tests pass |
| **1:00** | **5-min check-in.** Everyone pushes their branch, even half done. If Claudia is behind, Sandu takes A2 (`lowpass` + `a2_denoising.py`). | |
| **1:00–1:45** | Experiments + figures | every figure in your row exists and looks right |
| **1:45–2:15** | `git pull --rebase origin main`, push, open a PR. Review one other PR: **A reviews B, B reviews C, C reviews A.** Run their experiment and ask "why does this curve look like that?" | PR approved |
| **2:15–2:30** | Merge in order **B → A → C**. On `main`: `pytest` and run every experiment. | all figures regenerate on `main` |
| **2:30–3:00** | Each person explains their figures to the other two (5 min each), then starts writing their report sections in Overleaf (the blue boxes in `report/` say what goes where). | |

Commit small and often (`git add -p`, a short message per step).

---

## 3. Setup (everyone)

```bash
git clone https://github.com/sophiakanashina/fourier-numerical-methods.git
cd fourier-numerical-methods
python -m venv .venv && source .venv/bin/activate      # or a conda env
pip install -r requirements.txt
pip install -e .
pytest                                                   # 11 tests should pass
git checkout -b sandu/fft                                # your branch name from the table
```

Push and PR:
```bash
git push -u origin sandu/fft
gh pr create --fill          # or open the PR on github.com
```
Before opening the PR: `git pull --rebase origin main` and `pytest` again.

---

## 4. Shared rules for code and figures

- Conventions in `PROJECT_CONTEXT.md` §7 (grid on $[0,2\pi)$, `coefficients = np.fft.fft(f)/N`, `wavenumbers` order, zero the Nyquist mode for odd derivatives).
- Every new shared function gets at least one test that checks it against something **known exactly** (a formula, `numpy`, or a function whose answer you know).
- Experiments: one script per figure, run from the repo root (`python experiments/x.py`), import from `fourier`, save to `figures/<name>.png` at `dpi=150`, and `print` the key numbers the report will quote.
- Plots: log scale on the error axis, axis labels with units/symbols, a legend, and a reference slope line (e.g. $N^{-2}$) where a rate is claimed. Error floors at about $10^{-15}$ are machine precision; say so in the report.
- Errors: report the **max error on the grid** (or on a fine grid for interpolation), relative unless stated otherwise.
- Use the test functions from §7: $e^{\sin x}$ (analytic), $1/(2-\cos x)$ (analytic, exact coefficients), $|\sin x|^3$ (finite smoothness), $|x|$ (kink), sawtooth $x$ (jump), and $e^x$ on $[-\pi,\pi]$ (not periodic: deliberate counterexample).

---

## 5. Sophia (A): DFT as an approximation

**Question your strand answers:** how accurate are the DFT coefficients and the trigonometric interpolant, and why?

**Code: `src/fourier/interpolation.py`**
- `trig_interpolate(f_values, x_eval)`: evaluate the trigonometric interpolant $I_Nf(x)=\sum_k \tilde f_k e^{ikx}$ through the $N$ samples at arbitrary points. For even $N$, split the Nyquist coefficient half/half between $k=\pm N/2$ so the interpolant is real for real data.
- `poly_interpolate_equispaced(f, n, x_eval)` for the Runge comparison (`scipy.interpolate.BarycentricInterpolator` is fine; say so in the report).

**Tests: `tests/test_interpolation.py`**
- interpolant reproduces the samples exactly at the grid points;
- interpolates $\cos 3x$ exactly for $N\ge 8$;
- aliasing check: on an $N$-point grid, $e^{i(k+N)x_j}=e^{ikx_j}$.

**Experiments**
1. `dft_convergence.py` → `dft_convergence.png`: max error of the DFT coefficients (vs exact ones where known) **or** of the interpolant, vs $N$, for $1/(2-\cos x)$, $|\sin x|^3$, $|x|$, sawtooth. Semilog-y + log-log panels. Expect: geometric for the analytic one ($\rho = 2+\sqrt3$), algebraic for the others. Add the left-rectangle rule on a non-periodic integral as the $\mathcal O(h)$ contrast if time.
2. `runge_trig_vs_poly.py` → `runge_trig_vs_poly.png`: $f(x)=1/(1+25x^2)$ on $[-1,1]$. Equispaced polynomial interpolation (diverges, Runge) vs trigonometric interpolation of $g(\theta)=f(\cos\theta)$ (converges). Left: the curves for one $n$; right: max error vs $n$.
3. *(optional)* `aliasing_demo.py` → `aliasing_demo.png`: $\sin(9x)$ sampled on $N=8$ points looks exactly like $\sin(x)$.

---

## 6. Sandu (B): FFT as an algorithm

**Question your strand answers:** how much faster is the FFT, and does speed cost accuracy?

`fft_radix2` and `dft_naive` already exist in `transforms.py` (tested). Do not edit that file.

**Code: `src/fourier/polymult.py`**
- `poly_multiply(a, b)`: coefficients of $a(x)b(x)$ via zero-padded FFT (pad to a power of 2 $\ge$ `len(a)+len(b)-1`), return a real array of length `len(a)+len(b)-1`.

**Tests: `tests/test_polymult.py`**
- matches `np.convolve` on random inputs;
- $(1+x)^2 = 1 + 2x + x^2$; integer inputs give integers after `np.rint`.

**Experiments**
1. `fft_timing.py` → `fft_timing.png`: wall time of `dft_naive` (stop at $N=2^{12}$, it builds an $N\times N$ matrix), `fft_radix2` and `np.fft.fft` for $N=2^6\dots2^{18}$. Log-log, with reference lines $\propto N^2$ and $\propto N\log_2 N$. Use the best of several repeats (`timeit`). Print the speed-up at the largest $N$ where naive ran.
2. `fft_roundoff.py` → `fft_roundoff.png`: relative error of `dft_naive` and `fft_radix2` vs a high-precision reference (`mpmath`, already in `requirements.txt`, for $N\le 2^{10}$), and/or the round-trip error $\|\mathrm{ifft}(\mathrm{fft}(x))-x\|/\|x\|$ for larger $N$. Reference lines $\varepsilon\log_2 N$ and $\varepsilon N$ ($\varepsilon\approx2.2\times10^{-16}$).
3. `coefficient_decay.py` → `coefficient_decay.png` (theory figure, Section 2 of the report): $|\hat f_k|$ vs $k$ (semilog-y and log-log) for sawtooth ($1/k$), $|x|$ ($1/k^2$), $|\sin x|^3$ ($1/k^4$) and $1/(2-\cos x)$ ($\rho^{-k}$), using a large $N$ DFT. Add slope lines.
4. `polymult_demo.py`: time `poly_multiply` vs `np.convolve` for degrees $2^6\dots2^{16}$ (figure optional, print the crossover degree).

---

## 7. Claudia (C): applications

**Question your strand answers:** what do these properties buy in practice? Main result: the spectral ODE solver vs finite differences.

**Code: `src/fourier/spectral.py`** (signatures in the file's TODO)
- `spectral_derivative(u_values, order=1)`: $\mathrm{IFFT}((ik)^{\text{order}}\,\mathrm{FFT}(u))$; zero the Nyquist mode for odd order with even $N$.
- `solve_linear_periodic(g_values)`: $-u''+u=g$ ⇒ $\hat u_k=\hat g_k/(1+k^2)$.
- `solve_linear_periodic_fd(g_values)`: second-order finite differences, $\frac{-u_{j-1}+2u_j-u_{j+1}}{h^2}+u_j=g_j$, periodic (circulant) system. `scipy.linalg.solve_circulant` solves it.

**Code: `src/fourier/applications.py`**
- `compress(f_values, m)`: keep the $m$ largest $|\tilde f_k|$, zero the rest, return the reconstruction (and the kept coefficients).
- `lowpass(y_values, K)`: keep $|k|\le K$.

**Tests**
- `spectral_derivative` of $e^{\sin x}$ matches $\cos x\,e^{\sin x}$ to $10^{-12}$ at $N=64$;
- manufactured solution: $u=e^{\sin x}$ gives $g=-u''+u=e^{\sin x}\sin x\,(1+\sin x)$ (checked); spectral solver error $<10^{-12}$ at $N=64$, FD error falls by $\approx4\times$ when $N$ doubles;
- `compress` with $m=N$ returns the input; with exact Parseval: $\|f-\text{compressed}\|^2$ (discrete) equals $N\sum_{\text{dropped}}|\tilde f_k|^2$;
- `lowpass` of a pure low mode returns it unchanged.

**Experiments**
1. `a3_spectral_vs_fd.py` → `a3_spectral_vs_fd.png` (**the headline figure**): max error vs $N$ on one log-log plot, spectral (falls to $\sim10^{-15}$ by small $N$) vs FD (slope $-2$, add an $N^{-2}$ line). Print both errors at $N=16,32,64,128$.
2. `a1_compression.py` → `a1_compression.png`: relative $L^2$ error vs number of kept coefficients $m$ for a smooth and a non-smooth function; mark that the error equals the Parseval formula exactly.
3. `a2_denoising.py` → `a2_denoising.png`: noisy samples of a smooth signal, filtered result, and error vs cut-off $K$ (U-shape: too small $K$ = bias, too big = noise). Fix the random seed.
4. *(optional, only if all of the above is merged)* A5 nonlinear ODE $-u''+u^3=g$ with Newton.

---

## 8. After the sprint

- Report: each person writes their own sections (owners in `report/README.md`). The blue boxes in the annotated PDF say what to write, which formulas and figures to use and what to study.
- Rehearsal: everyone answers every question in `docs/project_plan.md`.
- Email Miguel to book the presentation slot.
