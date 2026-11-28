# Project plan

Fourier approximation as an orthogonal-basis method, computed with the DFT/FFT, applied to compression, denoising, polynomial multiplication and periodic ODEs. Deadline Dec 16, 2026 (presentation + Q&A 70%, report 30%).

**Central question:** what does choosing an orthogonal basis buy us, in accuracy, stability and cost, compared with the polynomial and finite-difference methods from class?

## Part 1: Fourier approximation (everyone)

Follow the course's pattern for each method: problem → construction → existence/uniqueness → error.

1. Functions as vectors: $L^2(-\pi,\pi)$, inner product, norm, orthogonality.
2. Trigonometric basis: orthogonality of $e^{ikx}$ (and of $1,\cos kx,\sin kx$).
3. Coefficients as projections; contrast with solving a Vandermonde/Gram system.
4. Best approximation (projection theorem), Bessel, Parseval, error formula.
5. Convergence: $L^2$, pointwise (Dirichlet), uniform; Gibbs phenomenon.
6. Smoothness vs coefficient decay (integration by parts); spectral accuracy.

**Checkpoint:** each of us can derive items 3, 4 and 6 at a whiteboard without notes.

## Part 2: DFT and FFT

**DFT, the approximation question (lead A)**
1. DFT = trapezoidal rule on the coefficient integral.
2. Discrete orthogonality ⇒ DFT matrix unitary up to $\sqrt N$ ⇒ $\kappa=1$.
3. Aliasing formula $\tilde f_k = \sum_p \hat f_{k+pN}$ ⇒ error bound.
4. Trigonometric interpolation: existence, uniqueness, error ≤ 2 × truncation.
5. Experiments: coefficient/interpolation error vs $N$ for smooth / kinked / discontinuous $f$; Runge function: equispaced polynomial vs trig (via $x=\cos\theta$); compare with left-rectangle rule $\mathcal O(h)$.

**FFT, the cost question (lead B)**
1. Radix-2 Cooley–Tukey; $T(N)=2T(N/2)+\mathcal O(N)$ ⇒ $\mathcal O(N\log N)$.
2. Matrix-factorisation view.
3. Experiments: own FFT vs `numpy.fft` (correctness); timing naive DFT / own FFT / numpy for $N=2^6..2^{18}$; round-off growth.

**Stability:** unitary ⇒ condition number 1; contrast with Vandermonde/Hilbert ($\kappa(H_{12})\approx1.7\times10^{16}$).

## Part 3: Applications (lead C)

| # | Application | Level | Shows | Course link |
|---|---|---|---|---|
| A1 | Compression: keep largest $m$ coefficients | easy | coefficient decay; Parseval error | truncation error |
| A2 | Denoising by low-pass filter | easy | cut-off trade-off | modelling vs data error |
| A3 | $-u''+u=g$ periodic | medium | spectral vs FD error | order $\mathcal O(h^2)$ vs spectral |
| A4 | FFT polynomial multiplication | medium | convolution theorem | cost, round-off |
| A5 | $-u''+u^3=g$ periodic (optional) | ambitious | collocation + Newton | Newton for systems, Jacobians |

**A3:** $(k^2+1)\hat u_k=\hat g_k$. Manufactured solution $u=e^{\sin x}$; FFT solver vs 2nd-order FD; both errors vs $N$ on one log-log plot (the headline figure).

## Roles

| Person | Leads | Theory to present | Code to own |
|---|---|---|---|
| A | DFT as approximation | trapezoidal view, discrete orthogonality, aliasing, trig interpolation | convergence experiments, Runge comparison |
| B | FFT as algorithm | Cooley–Tukey, $\mathcal O(N\log N)$, factorisation, stability | own FFT, timing, round-off, A4 |
| C | Applications | spectral differentiation, A3 error analysis | A1, A2, A3 vs FD, A5 if time |

Shared: one Git repo (this one), one Python package `src/fourier` of tested functions, one plotting style.

## Presentation (≈25–30 min, each person presents their strand)

1. Motivation: choosing a basis; why monomials go badly.
2. Fourier approximation: orthogonality, best $L^2$ approximation, decay vs smoothness, Gibbs.
3. DFT: quadrature view, aliasing, interpolation; convergence plots.
4. FFT: derivation, timing plot, stability.
5. Applications: A1–A3 results; spectral vs FD as the headline figure.
6. Limitations (periodicity needed; Chebyshev as the fix) and conclusions.

**Report sections:** motivation · theory · methods · results · conclusions · references.

## Questions to rehearse (everyone answers all)

- [ ] Why is the trapezoidal rule so accurate for periodic functions but only $\mathcal O(h^2)$ otherwise?
- [ ] Why does the FFT not change the accuracy of the DFT?
- [ ] What happens to spectral accuracy if $f$ is not periodic, or has a jump? (e.g. $e^x$)
- [ ] Why is the DFT well conditioned while the Vandermonde system is not?
- [ ] When would you not use a Fourier method?
- [ ] Why does Gibbs not contradict $L^2$ convergence?
- [ ] Where exactly is periodicity used in $\widehat{(f')}_k = ik\hat f_k$?
- [ ] What does completeness add beyond orthogonality? (Bessel ≤ → Parseval =)
