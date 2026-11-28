# Confirmation email to the professor (drafted Nov 12, 2026)

**Subject:** Numerical Methods final project: group and topic

Dear Miguel,

As we discussed after class, I'm writing to confirm our group and topic for the final project. Our group is Sophia Kanashina, Sandu and Claudia.

**Topic:** Fourier Approximation as an Orthogonal Basis Method: Theory, DFT/FFT, and Applications

**Research question:** What does approximating functions in an orthogonal Fourier basis gain in accuracy, stability and computational cost, compared with the polynomial interpolation and finite-difference methods covered in class?

Following your suggestion, the project has three parts:

1. **Fourier approximation.** We will introduce L^2 as an inner product space and the trigonometric functions as an orthogonal basis, and show that the truncated Fourier series is the best L^2 approximation (Bessel and Parseval). We will also study how the approximation error depends on the smoothness of the function, and the Gibbs phenomenon. We plan to connect this to polynomial interpolation from class: interpolation is a choice of basis, and an orthogonal basis removes the need to solve an ill-conditioned Vandermonde system.

2. **Numerical methods: DFT and FFT.** We will treat the DFT as trapezoidal-rule quadrature of the Fourier coefficients and analyse its error (aliasing, convergence as N grows, trigonometric interpolation compared with polynomial interpolation on Runge's function). We will also explain why the DFT is well conditioned. For the FFT, we will derive the Cooley-Tukey algorithm and its O(N log N) cost, implement it ourselves, check it against NumPy, and study its running time and round-off error.

3. **Applications.** We would like to include function compression and signal denoising, fast polynomial multiplication via the FFT, and solving a linear periodic ODE (for example -u'' + u = f) with a Fourier spectral method, comparing its accuracy with second-order finite differences. If time allows, we would also extend this to a nonlinear periodic ODE, where the discretised problem becomes a nonlinear system that we would solve with Newton's method.

Could you let us know whether this scope looks right to you, or whether you would add or remove anything?

Thank you, and best regards,
Sophia Kanashina
(on behalf of Sophia, Sandu and Claudia)

---

*Status: record the professor's reply here when it arrives.*
