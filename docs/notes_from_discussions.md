# Notes from discussions

Step-by-step explanations of questions that came up while studying Part 1. They complement `study_guides/part1_fourier_approximation.pdf` (section numbers refer to it).

---

## 1. $e^{it}$ and the unit circle

- $e^{it}=\cos t + i\sin t$ is the point at angle $t$ (radians) on the unit circle; $|e^{it}|^2=\cos^2t+\sin^2t=1$.
- It is polar coordinates in one number: $z = re^{i\theta}$, $r=|z|$, $\theta=\arg z$. Multiplying adds angles: $r_1e^{i\theta_1}\cdot r_2e^{i\theta_2}=r_1r_2e^{i(\theta_1+\theta_2)}$; multiplying by $i=e^{i\pi/2}$ rotates by $90^\circ$.
- Why it moves on a circle: $\frac{d}{dt}e^{it}=ie^{it}$, velocity ⟂ position with speed 1, so circular motion; arc length = angle.
- Rates: $e^{i\omega t}$ has angular speed $\omega$ rad/s, period $2\pi/\omega$, frequency $\omega/2\pi$ turns/s. $e^{2\pi i f t}$ makes $f$ turns per second.
- On $[-\pi,\pi]$ (length $2\pi$), $e^{i\ell x}$ turns through $2\pi\ell$ radians = $\ell$ full turns. Only **integer** $\ell$ complete whole turns, which is why $\int_{-\pi}^{\pi}e^{i\ell x}dx=0$ for $\ell\ne0$. Counterexample $\ell=\tfrac12$: integral $=4\neq0$.

Parametrizations: unit circle $e^{it}$; clockwise $e^{-it}$; radius $R$ centre $z_0$: $z_0+Re^{it}$; $k$ turns: $e^{ikt}$; ellipse $a\cos t+ib\sin t$; polar curve $r=f(\theta)$: $f(\theta)e^{i\theta}$. Speed of $e^{ikt}$ is $|k|$.

## 2. Real vs complex form: which to use

Use **complex** $e^{ikx}$ everywhere (FFT libraries are complex; derivative rule is one line $ik\hat f_k$; proofs shorter; aliasing/FFT cleaner). Real form only for intuition and plots. For real $f$: $\hat f_{-k}=\overline{\hat f_k}$, so partial sums are real.

Real ↔ complex: $\hat f_k=\tfrac12(a_k-ib_k)$, $\hat f_{-k}=\tfrac12(a_k+ib_k)$, $\hat f_0 = a_0/2$, with $a_k=\frac1\pi\int f\cos kx$, $b_k=\frac1\pi\int f\sin kx$.

**Derivation of the real form:** split $S_nf=\hat f_0+\sum_{k=1}^n(\hat f_ke^{ikx}+\hat f_{-k}e^{-ikx})$; substitute the formulas above and Euler; the imaginary terms cancel in pairs, leaving $a_k\cos kx+b_k\sin kx$.

`L^2` here is the **complex** $L^2$ (complex-valued functions, complex scalars, $\langle f,g\rangle=\int f\bar g$). Real functions sit inside it (for them the conjugate does nothing), but form only a *real* subspace.

## 3. Orthogonality and norms of sines and cosines on $[-\pi,\pi]$

Product-to-sum: $\cos A\cos B=\tfrac12[\cos(A-B)+\cos(A+B)]$, $\sin A\sin B=\tfrac12[\cos(A-B)-\cos(A+B)]$, $\sin A\cos B=\tfrac12[\sin(A+B)+\sin(A-B)]$. With $\int_{-\pi}^\pi\cos nx=2\pi[n=0]$, $\int\sin nx=0$:

- $\sin kx\perp\cos mx$ always (odd integrand).
- $\cos kx\perp\cos mx$, $\sin kx\perp\sin mx$ for $k\ne m$.
- $\|1\|^2=2\pi$, $\|\cos kx\|^2=\|\sin kx\|^2=\pi$ ($k\ge1$), since $\cos^2$ averages $\tfrac12$.

Orthogonal, **not** orthonormal. That's why $a_k$ has $\frac1\pi$ but the constant term is $\frac{a_0}{2}$. In complex form all norms are $2\pi$, so no special case.

## 4. Why "up to the factor $2\pi$" (Section 1)

Mean-square error = total ÷ length: $\text{MSE}=\frac1{2\pi}\int_{-\pi}^{\pi}|f-g|^2$. So $\|f-g\|_2^2 = 2\pi\cdot\text{MSE}$. A constant factor doesn't change which approximation is best or rates. Some books put $\frac1{2\pi}$ in the inner product (orthonormal $e^{ikx}$, Parseval without $2\pi$). Check conventions when comparing sources.

## 5. What $L^2$ and the finiteness condition mean

$L^2=\{f:\int|f|^2<\infty\}$ = functions of finite length ("finite energy"). Needed so distances, inner products (Cauchy–Schwarz: $|\langle f,g\rangle|\le\|f\|\|g\|$) and Parseval are finite numbers, and so $L^2$ is a vector space ($|f+g|^2\le2|f|^2+2|g|^2$). Every bounded function is in $L^2$. Excluded: functions that blow up too fast, e.g. $|x|^{-1/2}$ ($\int 1/|x|=\infty$); allowed though unbounded: $|x|^{-1/4}$ ($\int|x|^{-1/2}=4\sqrt\pi$). Functions differing on a measure-zero set are the same element.

## 6. $\dim\mathcal T_n=2n+1$

Count: $k=-n,\dots,-1$ ($n$), $k=0$ (1), $k=1,\dots,n$ ($n$). They are linearly independent because nonzero orthogonal vectors always are (inner product with $e^{imx}$ isolates $a_m$). Real form: $1$, $n$ cosines, $n$ sines. Compare $\dim\mathcal P_n=n+1$. Consequence: trig interpolation needs $N=2n+1$ points (odd $N$).

## 7. Gram matrix: "orthogonal basis ⇔ diagonal Gram matrix"

Best approximation $p=\sum c_m\phi_m$ ⇔ $\langle f-p,\phi_k\rangle=0$ ∀k ⇔ normal equations $G\mathbf c=\mathbf b$, $G_{km}=\langle\phi_m,\phi_k\rangle$, $b_k=\langle f,\phi_k\rangle$. Orthogonal basis ⇔ $G$ diagonal; Fourier: $G=2\pi I$, so $c_k=b_k/2\pi=\hat f_k$. Monomials on $[0,1]$: $G_{km}=\frac1{m+k+1}$ = Hilbert matrix:

| $n$ | $\kappa(G)$ |
|---|---|
| 4 | $1.6\times10^4$ |
| 8 | $1.5\times10^{10}$ |
| 12 | $1.7\times10^{16}$ |

Fourier: $\kappa=1$ for every $n$. (Exact values from 60-digit `mpmath`. `np.linalg.cond(scipy.linalg.hilbert(12))` gives $1.75\times10^{16}$: at this size even computing $\kappa$ in double precision is inaccurate, which is itself the point. Good slide.)

## 8. Error formula, derived fully

1. $f=S_nf+(f-S_nf)$, pieces orthogonal ⇒ Pythagoras: $\|f-S_nf\|^2=\|f\|^2-\|S_nf\|^2$.
2. $\|S_nf\|^2=\sum_{k,m}\hat f_k\overline{\hat f_m}\langle e^{ikx},e^{imx}\rangle=2\pi\sum_{|k|\le n}|\hat f_k|^2$.
3. So $\|f-S_nf\|^2=\|f\|^2-2\pi\sum_{|k|\le n}|\hat f_k|^2$ (exact, every $n$).
4. Parseval $\|f\|^2=2\pi\sum_{\text{all }k}|\hat f_k|^2$ ⇒ $\boxed{\|f-S_nf\|^2=2\pi\sum_{|k|>n}|\hat f_k|^2}$.

Shortcut: $g=f-S_nf$ has $\hat g_k=0$ for $|k|\le n$ and $\hat g_k=\hat f_k$ otherwise; Parseval on $g$.

## 9. What completeness adds (Bessel ≤ → Parseval =)

From (3), Parseval ⇔ $\|f-S_nf\|\to0$. **Complete** = every $f\in L^2$ is approximable arbitrarily well by trig polynomials: ∀ε ∃N, $p\in\mathcal T_N$ with $\|f-p\|<\varepsilon$. Then for $n\ge N$: $p\in\mathcal T_n$ and $S_nf$ is best in $\mathcal T_n$, so $\|f-S_nf\|\le\|f-p\|<\varepsilon$. Without completeness Bessel can be strict (drop $k=0$; $f=1$ has all remaining coefficients 0). Proof of completeness: Fejér + density of continuous functions (Stein–Shakarchi). State and cite, don't prove.

## 10. Parseval example: $\sum1/k^2=\pi^2/6$ (sawtooth)

- $f(x)=x$ on $(-\pi,\pi)$, extended periodically ⇒ "sawtooth" (rises, drops by $2\pi$ at $\pm\pi$; odd function).
- Left side: $\int_{-\pi}^{\pi}x^2dx=\frac{2\pi^3}{3}$.
- Coefficients: $\hat f_0=0$ (odd). For $k\ne0$, by parts with $u=x$, $dv=e^{-ikx}dx$: leftover integral $\frac1{-ik}\int e^{-ikx}=0$, but the **boundary term** is $\frac{2\pi(-1)^k}{-ik}\ne0$ because $x$ takes different values ($\pm\pi$) at the ends (the jump). So $\hat f_k=\frac{i(-1)^k}{k}$. Check $k=1$ directly: $\int x\cos x=0$, $\int x\sin x=2\pi$ ⇒ $\hat f_1=-i$ ✓.
- $|\hat f_k|^2=1/k^2$ ⇒ right side $2\pi\sum_{k\ne0}k^{-2}=4\pi\sum_{k\ge1}k^{-2}$.
- Equate: $\sum_{k\ge1}k^{-2}=\frac{2\pi^3/3}{4\pi}=\frac{\pi^2}{6}$.

## 11. Gibbs phenomenon (see `figures/gibbs_sawtooth.png`, `experiments/gibbs_sawtooth.py`)

Near a jump of size $J$, $S_nf$ overshoots by ≈ $0.09J$ (sawtooth: $0.09\cdot2\pi\approx0.56$; limit peak $2\,\mathrm{Si}(\pi)\approx3.704$ vs $\pi$). The peak height levels off and never disappears; it only moves toward the jump and gets thinner (width ~ $1/n$). The $L^2$ error ≈ height² × width → 0. "Close on average" ≠ "close at every point".

## 12. Fourier needs periodicity

Fourier series represent the **periodic extension** $\tilde f$. Accuracy depends on smoothness of $\tilde f$, not $f$. Mismatched ends ⇒ jump ⇒ $1/|k|$ decay + Gibbs, even for smooth $f$. Example: $e^x$: $\hat f_k=\frac{(-1)^k\sinh\pi}{\pi(1-ik)}$, $|\hat f_k|\sim1/|k|$. Fixes: even extension (cosine series/DCT, $1/k^2$); Chebyshev $x=\cos\theta$ (spectral for any smooth $f$ on an interval, FFT-computable). Whole real line: Fourier transform (out of scope). Use $e^x$ as a deliberate counterexample in the project; "Chebyshev is the fix" for the limitations slide.

## 13. Coefficient bound $|\widehat{(f^{(m)})}_k|\le C_m$

Triangle inequality for integrals $|\int h|\le\int|h|$ plus $|e^{-ikx}|=1$. (Not Cauchy–Schwarz, though C–S also works: $|\hat g_k|\le\|g\|_2/\sqrt{2\pi}$.)

## 14. Sum ≤ integral (lower Riemann sum)

$g(t)=t^{-2m}$ decreasing; rectangle on $[k-1,k]$ with height $g(k)$ lies under the curve, so $\sum_{k=n+1}^\infty k^{-2m}\le\int_n^\infty t^{-2m}dt=\frac{1}{(2m-1)n^{2m-1}}$ (needs $m\ge1$). Check $m=1,n=10$: $0.0952\le0.1$.

## 15. The decay/rate table, row by row (Section 6)

General rule: $|\hat f_k|\sim|k|^{-p}$ ⇒ $\|f-S_nf\|_2^2\sim\sum_{k>n}k^{-2p}\sim n^{-(2p-1)}$ ⇒ error $\sim n^{-(p-1/2)}$ (valid for $p>\tfrac12$).

| $f$ | $\hat f_k$ | $p$ | Error |
|---|---|---|---|
| sawtooth $x$ (jump) | $\frac{i(-1)^k}{k}$ | 1 | $\le\sqrt{4\pi}\,n^{-1/2}$ |
| $\lvert x\rvert$ (kink) | $\frac{(-1)^k-1}{\pi k^2}$ ($-\frac2{\pi k^2}$ odd $k$, 0 even) | 2 | $\le\sqrt{16/3\pi}\,n^{-3/2}$ |
| $C^m$ periodic | $\le C_m|k|^{-m}$ (upper bound) | $\ge m$ | $\mathcal O(n^{-(m-1/2)})$ |
| analytic | $\le C\rho^{-\lvert k\rvert}$, $\rho>1$ | — | $\mathcal O(\rho^{-n})$ (geometric series) |

- The jump row is **not** "$m=0$" of the $C^m$ row (that formula breaks for $m=0$: the integral diverges). Piecewise-smooth functions decay one power better than their number of continuous derivatives: first jump in the $j$-th derivative ⇒ $|k|^{-(j+1)}$.
- $\rho$ (rho) is a number $>1$: each coefficient ≈ $\rho$ times smaller than the previous. Set by the nearest complex singularity: $\frac1{2-\cos x}$ has poles at $\pm i\,\mathrm{arccosh}\,2$, so $\rho=2+\sqrt3\approx3.73$.
- Analytic tail: $\sum_{k>n}\rho^{-2k}=\frac{\rho^{-2(n+1)}}{1-\rho^{-2}}$ ⇒ error $\mathcal O(\rho^{-n})$. Beats every power: $\rho^{-20}\approx3.6\times10^{-12}$ vs $20^{-2}=0.0025$.
- Course link: a method of order $p$ has error $Ch^p$. With $h\sim2\pi/n$, Fourier's "order" is $p-\tfrac12$ and grows with smoothness; analytic beats every order = **spectral accuracy**. FD for $u''$ stays at order 2.

## 16. Analytic functions

$f$ equals its Taylor series near every point (the infinite series converges to exactly $f(x)$; finite Taylor polynomials only approximate). Stronger than $C^\infty$: $e^{-1/x^2}$ (0 at 0) has all derivatives 0 at 0 so its Taylor series is $0\ne f$. "Near" matters: $\frac1{1+x^2}=\sum(-1)^jx^{2j}$ only for $|x|<1$ (poles at $\pm i$), yet it's analytic on $\mathbb R$. Taylor (analytic) converges pointwise/uniformly locally; Fourier only guaranteed in $L^2$, hence Gibbs.
