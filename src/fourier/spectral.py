"""Spectral methods for periodic problems (application A3, A5). Owner: C.

TODO:
  spectral_derivative(u_values, order=1)   -> IFFT((ik)^order * FFT(u)); zero Nyquist mode for odd order, even N
  solve_linear_periodic(g_values)          -> u with -u'' + u = g:  u_hat = g_hat / (1 + k^2)
  solve_linear_periodic_fd(g_values)       -> 2nd-order finite differences, periodic (circulant) system
  solve_nonlinear_periodic(g_values, ...)  -> -u'' + u^3 = g, collocation + Newton (A5, optional)
See study_guides/parts2_3_dft_fft_applications.pdf section 4.3 and 4.5.
"""
