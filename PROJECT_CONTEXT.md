# Project context: read this first

This is the single source of truth for our Numerical Methods final project. It is written for us **and** for any AI assistant (Claude Code etc.) working in this repo: everything decided so far is here, with pointers to the detailed files.

> **AI assistants:** read this file fully, then `docs/notes_from_discussions.md` for derivations already explained, then the study guides in `study_guides/` as needed. Course notes are in `course_materials/`. Follow the conventions in §7 exactly. Do not commit personal assistant config files (e.g. `CLAUDE.md`); they are gitignored on purpose.

---

## 1. Basics

| | |
|---|---|
| Course | Numerical Methods, IE University, 2026–27 |
| Professor | Miguel (M. Vaquero) |
| Group | Sophia Kanashina, Sandu, Claudia (3 people) |
| Deadline | **December 16, 2026**: report **and** presentation |
| Report | Brief written report via **Turnitin**: motivation, theory, methods, main findings, conclusions, numerical results, cited sources. **30%** of grade |
| Presentation | Zoom or face to face with the professor, date agreed by email, on or before Dec 16. Includes Q&A; he may interrupt anytime. **70%** of grade |
| Full brief | `course_materials/project_instructions.pdf` |

**Grading criteria (from the brief):** understanding and clarity; responses to questions (*every member must be able to answer about the whole project*); originality and insight; complexity and scope relative to group size. "Do not add complexity for its own sake."

## 2. Topic (approved by the professor)

**Title:** Fourier Approximation as an Orthogonal Basis Method: Theory, DFT/FFT, and Applications

**Research question:** What does approximating functions in an orthogonal Fourier basis gain in accuracy, stability and computational cost, compared with the polynomial interpolation and finite-difference methods covered in class?

**Sub-questions**
1. *Theory:* why is the truncated Fourier series the best $L^2$ approximation, and how does its error depend on the smoothness of $f$?
2. *Numerical methods:* how well does the DFT approximate the Fourier coefficients (aliasing, convergence in $N$), why is it well conditioned, and how does the FFT reduce cost from $\mathcal O(N^2)$ to $\mathcal O(N\log N)$?
3. *Applications:* how do these properties play out in compression, denoising, fast polynomial multiplication, and solving periodic ODEs compared with finite differences?

**Professor's guidance (Oct 22 meeting):** first introduce Fourier approximation (new to all of us), then the numerical methods that compute it quickly (DFT, FFT: behaviour, convergence), then apply it: something simple, or ODEs if ambitious. Bring everything back to numerical methods. Confirmation email sent Nov 12 (text in `docs/email_to_professor.md`).

**Distinct from topic 2 (orthogonal polynomials)** in the brief: we use trigonometric bases, the DFT/FFT and spectral methods. Topic 7 (2-norm approximation) is the closest course link.

## 3. The storyline (the thread through the whole presentation)

1. Interpolation = choosing a basis and solving for coefficients (course notes). Monomials give an ill-conditioned Vandermonde/Hilbert system.
2. An **orthogonal** basis makes that system diagonal: each coefficient is one inner product.
3. $e^{ikx}$ is an orthogonal basis of $L^2(-\pi,\pi)$; the truncated Fourier series is the best $L^2$ approximation; error = size of dropped coefficients (Parseval).
4. Smoothness ⇒ fast coefficient decay ⇒ **spectral accuracy** (order adapts to smoothness; analytic $f$ beats every $h^p$).
5. Sampling gives the **DFT**: discrete orthogonality survives exactly ⇒ DFT matrix is a scaled unitary matrix, $\kappa = 1$. Price: aliasing.
6. The **FFT** computes the same numbers in $\mathcal O(N\log N)$.
7. **Applications**: compression, denoising, FFT polynomial multiplication, spectral ODE solver vs finite differences (headline plot).

**Headline result we aim for:** one log-log plot where finite-difference error falls like $h^2$ and the Fourier spectral error drops exponentially to machine precision.

**Geometric perspective is the backbone**, not a side topic: projections, Pythagoras, conditioning as "nearly parallel vs perpendicular axes". Use geometry only where it explains a formula or a numerical result.

## 4. Structure, roles and ownership

Everyone learns Part 1. Then each person leads a strand (but must be able to explain all of them).

| Part | Content | Lead | Study material |
|---|---|---|---|
| 1 | Fourier approximation theory: $L^2$, orthogonality, projections, best approximation, Bessel/Parseval, convergence, Gibbs, smoothness vs decay | **all** | `study_guides/part1_fourier_approximation.pdf` |
| 2a | DFT as approximation: trapezoidal rule, discrete orthogonality, conditioning, aliasing, trig interpolation, Runge comparison | **A: Sophia** | `study_guides/parts2_3_...pdf` §2 |
| 2b | FFT as algorithm: Cooley–Tukey, cost, own implementation, timing, round-off, A4 | **B: Sandu** | same, §3 |
| 3 | Applications A1–A3, A5 (below) | **C: Claudia** | same, §4 |

Who edits which files, the sprint timeline and each person's concrete tasks: **`docs/workflow.md`**. Report section owners: `report/README.md`.

**Applications** (A1 + A3 are core; A2, A4 add range; A5 optional)

| # | Application | Level | Key idea |
|---|---|---|---|
| A1 | Compression: keep largest $m$ coefficients | easy | Parseval gives the error exactly |
| A2 | Denoising by low-pass filtering | easy | bias–variance in the cut-off $K$ |
| A3 | Periodic linear ODE $-u''+u=g$ | medium | $\hat u_k = \hat g_k/(1+k^2)$; compare with 2nd-order FD ($\mathcal O(h^2)$) |
| A4 | Fast polynomial multiplication | medium | convolution theorem |
| A5 | Nonlinear periodic ODE $-u''+u^3=g$ | ambitious | collocation + Newton for systems (rootfinding notes §8.4), check quadratic convergence |

## 5. Timeline

| When | What |
|---|---|
| Oct 22 – mid Nov | Part 1 together |
| mid Nov – early Dec | Strands in parallel: code + experiments |
| Nov 30 – Dec 9 | Report draft |
| Dec 7 – Dec 15 | Rehearsal, cross-quizzing on every part |
| late Nov | **Email the professor to book the presentation slot** |
| **Dec 16** | Report on Turnitin + presentation done |

(As of Nov 28 we are behind on Part 1 versus this plan: prioritise finishing Part 1 and starting code this weekend.)

## 6. Repo layout

```
PROJECT_CONTEXT.md        <- this file
README.md                 <- quick start
docs/
  project_plan.md         <- full plan incl. presentation outline & Q&A list
  workflow.md             <- who edits what + the 3-hour sprint plan
  project_plan_original_oct22.pdf <- first version of the plan (Oct 22)
  email_to_professor.md   <- confirmation email (sent Nov 12)
  notes_from_discussions.md <- step-by-step explanations of things we got stuck on
study_guides/             <- LaTeX study guides (PDF + .tex source)
course_materials/         <- project brief + course notes (PRIVATE, do not make repo public)
src/fourier/              <- shared, tested Python code
tests/                    <- pytest tests for src/
experiments/              <- one script per experiment, saves to figures/
figures/                  <- generated plots
report/                   <- report (BAM LaTeX template, see report/README.md)
presentation/             <- slides
```

## 7. Conventions (agree on these; most bugs come from mismatches)

**Math**
- Interval $[-\pi,\pi]$ in theory, grid on $[0,2\pi)$ in code (same coefficients for periodic $f$).
- Inner product $\langle f,g\rangle=\int_{-\pi}^{\pi} f\bar g\,dx$ (no $1/2\pi$). So $\|e^{ikx}\|^2=2\pi$, Parseval is $\|f\|_2^2 = 2\pi\sum|\hat f_k|^2$.
- Coefficients $\hat f_k=\frac1{2\pi}\int_{-\pi}^{\pi} f e^{-ikx}dx$, partial sum $S_nf=\sum_{|k|\le n}\hat f_k e^{ikx}$.
- Complex form everywhere; real form ($a_k,b_k$) only for intuition/plots.
- DFT: $\tilde f_k=\frac1N\sum_{j=0}^{N-1} f(x_j)e^{-ikx_j}$, $x_j = 2\pi j/N$.

**Python**
- `np.fft.fft(f)` returns $N\tilde f_k$ (no $1/N$); our coefficients are `np.fft.fft(f)/N`. `ifft` includes $1/N$.
- Wavenumbers: `k = np.fft.fftfreq(N, d=1/N)` (integers, NumPy order: $0,1,\dots,N/2-1,-N/2,\dots,-1$). `fftshift` for plotting.
- Grid excludes $2\pi$: `x = 2*np.pi*np.arange(N)/N`.
- Odd derivatives with even $N$: zero the Nyquist mode $k=-N/2$.
- Shared functions live in `src/fourier/` with a test in `tests/`. Experiments import from there and save figures to `figures/`.
- Python ≥ 3.10, dependencies in `requirements.txt`. Run tests with `pytest`.

**Good test functions:** $e^{\sin x}$ (analytic), $\frac1{2-\cos x}$ (analytic, $\hat f_k=(2-\sqrt3)^{|k|}/\sqrt3$ exactly), $|\sin x|^3$ (finite smoothness), $|x|$ (kink), sawtooth $x$ and square wave (jump). Deliberate counterexample: $e^x$ on $[-\pi,\pi]$ (smooth but its periodic extension jumps ⇒ slow, Gibbs).

## 8. Key results to know cold (Part 1)

- Orthogonality: $\int_{-\pi}^{\pi} e^{i\ell x}dx = 2\pi$ if $\ell=0$, else $0$.
- Best approximation: $S_nf$ minimises $\|f-p\|_2$ over $\mathcal T_n$ (error ⟂ subspace + Pythagoras).
- Error formula: $\|f-S_nf\|_2^2 = 2\pi\sum_{|k|>n}|\hat f_k|^2$.
- Derivative rule (needs periodicity): $\widehat{(f')}_k = ik\hat f_k$.
- Decay ⇒ rate: $|\hat f_k|\sim|k|^{-p}$ ⇒ $\|f-S_nf\|_2\sim n^{-(p-1/2)}$. Jump: $p=1$; kink: $p=2$; analytic: $\rho^{-|k|}$ ⇒ $\rho^{-n}$.
- Gibbs: ≈9% overshoot of the jump, never disappears; $L^2$ error still → 0 (spike gets thinner).

## 9. Known issues / to-do

- [x] Assign owners A, B, C (§4).
- [ ] Email professor to book presentation date/time.
- [ ] Part 1 guide, Section 6 table: rows mix exact rates (jump, kink, analytic) with a general upper bound ($C^m$ row). Clearer to label rows by decay power $p$ (see `docs/notes_from_discussions.md`). Fix in `.tex` if we reuse it in the report.
- [ ] Code + experiments for each strand: see `docs/workflow.md`.
- [x] Report skeleton in `report/` (BAM template, annotated, one column).
- [ ] Slides in `presentation/`.

## 10. Sources

- E. Süli, D. F. Mayers, *An Introduction to Numerical Analysis*, CUP 2003, Ch. 8–9.
- E. M. Stein, R. Shakarchi, *Fourier Analysis: An Introduction*, Princeton 2003, Ch. 2–3.
- L. N. Trefethen, *Spectral Methods in MATLAB*, SIAM 2000 ([book page + code](https://people.maths.ox.ac.uk/trefethen/spectral.html)).
- L. N. Trefethen, J. A. C. Weideman, [The exponentially convergent trapezoidal rule](https://people.maths.ox.ac.uk/trefethen/sirev56-3_385.pdf), SIAM Review 56(3), 2014.
- N. J. Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed., SIAM 2002, Ch. 24.
- J. W. Cooley, J. W. Tukey, Math. Comp. 19 (1965), 297–301.
- Videos: 3Blue1Brown [Fourier series](https://www.youtube.com/watch?v=r6sGWTCMz2k), [Fourier transform](https://www.youtube.com/watch?v=spUNpyF58BY); Steve Brunton [Fourier Series Part 1](https://www.youtube.com/watch?v=MB6XGQWLV04); Reducible [FFT](https://www.youtube.com/watch?v=h7apO7q16V0).
- Course notes (M. Vaquero): Introduction and Errors, Polynomial Interpolation, Rootfinding, Numerical Integration (`course_materials/`).
