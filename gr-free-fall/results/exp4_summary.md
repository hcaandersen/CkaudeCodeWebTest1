# Experiment 4 - freely falling particle lattice in plane gravitational waves

Metric: ds^2 = -dt^2 + X(t,z)^2 dx^2 + Y(t,z)^2 dy^2 + L(t,z)^2 dz^2 (t = proper time of the particles, (x,y,z) = comoving labels).

Script: `experiments/exp4_trajectory_lattice_gw.py` (symbolic part: `experiments/exp4_symbolic.py`). Only numpy/sympy/matplotlib are used: the scipy installation in this environment is broken (`scipy.special` missing), sympy had to be pip-installed.

## Step 0 - vacuum Einstein equations (sympy)

Evolution equations (R_xx = R_yy = R_zz = 0 solved for second time derivatives):

```
X_tt = -Xt*Yt/Y - Lt*Xt/L + Xz*Yz/(L**2*Y) + Xzz/L**2 - Lz*Xz/L**3
Y_tt = -Xt*Yt/X - Lt*Yt/L + Yzz/L**2 + Xz*Yz/(L**2*X) - Lz*Yz/L**3
L_tt = -Lt*Yt/Y - Lt*Xt/X + Yzz/(L*Y) + Xzz/(L*X) - Lz*Yz/(L**2*Y) - Lz*Xz/(L**2*X)
```

Constraints:

```
C_H = G_tt = (L**3*Xt*Yt + L**2*Lt*X*Yt + L**2*Lt*Xt*Y - L*X*Yzz - L*Xz*Yz - L*Xzz*Y + Lz*X*Yz + Lz*Xz*Y)/(L**3*X*Y)
C_M = G_tz = -Ytz/Y - Xtz/X + Lt*Yz/(L*Y) + Lt*Xz/(L*X)
```

Tidal frame components (computed from the Riemann tensor, R^i_{tit}, no sum): K_x = -X_tt/X, K_y = -Y_tt/Y, K_z = -L_tt/L

Symbolic checks (all must be 0): Kx_eq_minus_Xtt_over_X: 0, Ky_eq_minus_Ytt_over_Y: 0, Kz_eq_minus_Ltt_over_L: 0, traceK_equals_R_tt: 0

Hence K_x + K_y + K_z = R_tt, which vanishes in vacuum: the tidal tensor is trace-free. Structural remark: X_tt and Y_tt have wave principal parts X_zz/L^2, Y_zz/L^2, whereas L_tt contains no L_zz at all, only X_zz/(L X) + Y_zz/(L Y). The principal symbol of the second-order system u_tt = A u_zz has A = [[1/L^2,0,0],[0,1/L^2,0],[1/(LX),1/(LY),0]]: eigenvalues 1/L^2,1/L^2,0. The zero eigenvalue (zero-speed longitudinal mode) is what makes geodesic-slicing ADM only weakly hyperbolic in the first-order sense (L ~ c1 + c2 t mode, i.e. growth ~ k t in an H^1-type norm).

Sanity check of the silent E-equation on Kasner (exact vacuum solution with H_ab = 0): max residual 7.1e-18, 1.1e-17, 1.2e-18 (so the sign conventions of the silent system are right).

## Step 1 - exact Rosen plane wave and its lattice caustic

Symbolic check with X = F(u)e^beta(u), Y = F(u)e^-beta(u), L = 1, u = t - z, after using F'' = -beta'^2 F: residuals of (X_tt eq, Y_tt eq, L_tt eq, C_H, C_M) = 0, 0, 0, 0, 0

| A | u_c (F(u_c)=0) | F' behind pulse | weak-field estimate -sqrt(pi/2)A^2 |
|---|---|---|---|
| 0.05 | 319.646870 | -3.128441e-03 | -3.133285e-03 |
| 0.10 | 80.279634 | -1.245573e-02 | -1.253314e-02 |
| 0.20 | 20.430714 | -4.890019e-02 | -5.013257e-02 |
| 0.30 | 9.335955 | -1.066118e-01 | -1.127983e-01 |
| 0.50 | 3.616700 | -2.668652e-01 | -3.133285e-01 |

Behind the pulse beta = 0 and F is linear, so X = Y = F and the metric -dt^2 + F^2(dx^2+dy^2) + dz^2 is flat (all Riemann components vanish), yet the transverse separations of the particles shrink to zero at u = u_c: a caustic of the congruence (focusing of the lattice), not of spacetime.

Numerical check of the interpolated exact solution (A=0.2, z in [-15,15], t=0): max residuals X_tt 0.0e+00, Y_tt 5.6e-17, L_tt 1.1e-16, C_H 1.2e-16, C_M 1.1e-16.

## Step 2 - evolution of the lattice (single wave), convergence, constraints, noise

Setup: z in [-10, 10], 4th-order centred finite differences (D1, D2 stencils), RK4, dt = 0.25 h min(L), no artificial dissipation. Boundaries: exact Dirichlet data in two ghost points per side, refreshed at every RK stage (the exact solution is known everywhere). Pulse centred at z=0 at t=0, moving to +z. With Zmax = 10 and A = 0.2 the caustic u = u_c reaches the left boundary at t = u_c - Zmax = 10.431, so the convergence study stops at t = 8.

A = 0.05 (z in [-10, 10], t_end = 8):

| N | h | max error (all 6 fields) at t_end | same, excluding 5% of points at each boundary | rms C_H at t_end | rms C_M at t_end |
|---|---|---|---|---|---|
| 201 | 0.1 | 2.971e-05 | 2.971e-05 | 2.321e-06 | 2.394e-06 |
| 401 | 0.05 | 1.877e-06 | 1.877e-06 | 1.499e-07 | 1.546e-07 |
| 801 | 0.025 | 1.176e-07 | 1.176e-07 | 9.450e-09 | 9.746e-09 |
| 1601 | 0.0125 | 7.358e-09 | 7.358e-09 | 5.933e-10 | 6.108e-10 |

Observed convergence orders (error, whole grid): 3.98, 4.00, 4.00; (error, interior): 3.98, 4.00, 4.00; (C_H): 3.95, 3.99, 3.99

A = 0.20 (z in [-10, 10], t_end = 8):

| N | h | max error (all 6 fields) at t_end | same, excluding 5% of points at each boundary | rms C_H at t_end | rms C_M at t_end |
|---|---|---|---|---|---|
| 201 | 0.1 | 1.676e-04 | 1.676e-04 | 4.795e-05 | 4.829e-05 |
| 401 | 0.05 | 1.084e-05 | 1.084e-05 | 3.091e-06 | 3.116e-06 |
| 801 | 0.025 | 6.803e-07 | 6.803e-07 | 1.948e-07 | 1.964e-07 |
| 1601 | 0.0125 | 4.255e-08 | 4.255e-08 | 1.221e-08 | 1.230e-08 |

Observed convergence orders (error, whole grid): 3.95, 3.99, 4.00; (error, interior): 3.95, 3.99, 4.00; (C_H): 3.96, 3.99, 4.00

A = 0.50 (z in [-2, 2], t_end = 1):

| N | h | max error (all 6 fields) at t_end | same, excluding 5% of points at each boundary | rms C_H at t_end | rms C_M at t_end |
|---|---|---|---|---|---|
| 201 | 0.02 | 1.873e-07 | 1.873e-07 | 2.007e-07 | 3.011e-07 |
| 401 | 0.01 | 6.292e-08 | 3.034e-08 | 2.085e-08 | 2.422e-08 |
| 801 | 0.005 | 3.210e-08 | 8.814e-09 | 6.091e-09 | 5.485e-09 |
| 1601 | 0.0025 | 1.629e-08 | 2.963e-09 | 3.327e-09 | 2.410e-09 |

Observed convergence orders (error, whole grid): 1.57, 0.97, 0.98; (error, interior): 2.63, 1.78, 1.57; (C_H): 3.27, 1.78, 0.87

### Noise-growth (weak hyperbolicity) test

Uniform random noise of amplitude 1e-10 is added at t=0 either to all six fields (variant "all") or only to L_t (variant "Lt": excites the zero-speed longitudinal mode). The same run without noise is subtracted. Measured: dU = max|U_noisy - U_clean| over the six fields, the energy-type norm Ed = max(|dX_t|,|dY_t|,|dL_t|,|D1 dX|,|D1 dY|,|D1 dL|) (the natural norm for a 2nd-order system), and d(C_H). Strong hyperbolicity + stable scheme => Ed(t)/Ed(0) bounded independently of h. Weak hyperbolicity (Jordan block of the zero-speed mode) => polynomial growth ~ k t, i.e. Ed(8)/Ed(0) roughly doubling with each doubling of N in variant "Lt". Ill-posed/unstable => exponential growth with rate increasing with N. Backgrounds: flat (A=0) and the A=0.2 wave, t in [0,8]. "far" = restricted to z > -3 (away from the left edge, where the lattice is approaching its caustic and perturbations are geometrically amplified by 1/F).

Background A = 0.0, noise variant "all":

| N | dU t=0 -> 8 | dL t=8 | per-field |dU| t=8 (X,Y,L,Xt,Yt,Lt) | Ed t=0 -> 8 (growth) [z of max] | Ed far: growth | d(C_H) t=0 -> 8 | exp-fit rate (t>1) Ed, Ed_far | power-law exponent of Ed, Ed_far (t=2..8) |
|---|---|---|---|---|---|---|---|---|
| 201 | 9.99e-11 -> 2.73e-09 | 1.93e-09 | 1.2e-10, 1.4e-10, 1.9e-09, 1.9e-09, 1.9e-09, 2.7e-09 | 1.32e-09 -> 2.28e-08 (x17.3) [3.00] | x17.3 | 6.95e-08 -> 4.30e-08 | 0.231, 0.232 | 0.91, 1.00 |
| 401 | 9.99e-11 -> 5.67e-09 | 2.27e-09 | 1.4e-10, 1.2e-10, 2.3e-09, 3.2e-09, 4.4e-09, 5.7e-09 | 2.67e-09 -> 4.55e-08 (x17.0) [-6.20] | x16.9 | 2.63e-07 -> 2.31e-07 | 0.218, 0.220 | 0.92, 0.91 |
| 801 | 1.00e-10 -> 9.72e-09 | 2.10e-09 | 1.4e-10, 1.3e-10, 2.1e-09, 6.3e-09, 6.9e-09, 9.7e-09 | 5.56e-09 -> 9.05e-08 (x16.3) [-5.27] | x16.2 | 1.36e-06 -> 7.72e-07 | 0.220, 0.230 | 0.90, 0.90 |
| 1601 | 1.00e-10 -> 1.87e-08 | 2.30e-09 | 1.3e-10, 1.3e-10, 2.3e-09, 1.4e-08, 1.4e-08, 1.9e-08 | 1.10e-08 -> 1.99e-07 (x18.2) [-8.68] | x16.5 | 4.94e-06 -> 3.05e-06 | 0.218, 0.212 | 0.93, 0.88 |

Background A = 0.0, noise variant "Lt":

| N | dU t=0 -> 8 | dL t=8 | per-field |dU| t=8 (X,Y,L,Xt,Yt,Lt) | Ed t=0 -> 8 (growth) [z of max] | Ed far: growth | d(C_H) t=0 -> 8 | exp-fit rate (t>1) Ed, Ed_far | power-law exponent of Ed, Ed_far (t=2..8) |
|---|---|---|---|---|---|---|---|---|
| 201 | 9.92e-11 -> 7.94e-10 | 7.94e-10 | 0.0e+00, 0.0e+00, 7.9e-10, 0.0e+00, 0.0e+00, 9.9e-11 | 9.92e-11 -> 1.06e-08 (x106.9) [-4.80] | x103.2 | 0.00e+00 -> 0.00e+00 | 0.261, 0.261 | 1.00, 1.00 |
| 401 | 9.94e-11 -> 7.96e-10 | 7.96e-10 | 0.0e+00, 0.0e+00, 8.0e-10, 0.0e+00, 0.0e+00, 9.9e-11 | 9.94e-11 -> 2.17e-08 (x218.6) [-3.70] | x191.3 | 0.00e+00 -> 0.00e+00 | 0.258, 0.258 | 1.00, 1.00 |
| 801 | 9.99e-11 -> 7.99e-10 | 7.99e-10 | 0.0e+00, 0.0e+00, 8.0e-10, 0.0e+00, 0.0e+00, 1.0e-10 | 9.99e-11 -> 4.56e-08 (x456.2) [-6.88] | x438.8 | 0.00e+00 -> 0.00e+00 | 0.258, 0.258 | 1.00, 1.00 |
| 1601 | 1.00e-10 -> 8.00e-10 | 8.00e-10 | 0.0e+00, 0.0e+00, 8.0e-10, 0.0e+00, 0.0e+00, 1.0e-10 | 1.00e-10 -> 8.78e-08 (x878.1) [-3.31] | x846.9 | 0.00e+00 -> 0.00e+00 | 0.261, 0.261 | 1.00, 1.00 |

Background A = 0.2, noise variant "all":

| N | dU t=0 -> 8 | dL t=8 | per-field |dU| t=8 (X,Y,L,Xt,Yt,Lt) | Ed t=0 -> 8 (growth) [z of max] | Ed far: growth | d(C_H) t=0 -> 8 | exp-fit rate (t>1) Ed, Ed_far | power-law exponent of Ed, Ed_far (t=2..8) |
|---|---|---|---|---|---|---|---|---|
| 201 | 1.00e-10 -> 1.49e-07 | 1.13e-08 | 6.9e-10, 6.7e-10, 1.1e-08, 1.1e-08, 1.1e-08, 1.5e-07 | 1.27e-09 -> 1.49e-07 (x116.9) [-9.30] | x18.7 | 1.15e-07 -> 2.89e-06 | 0.424, 0.241 | 2.18, 0.95 |
| 401 | 1.00e-10 -> 2.36e-07 | 7.13e-09 | 4.9e-10, 4.8e-10, 7.1e-09, 2.1e-08, 2.1e-08, 2.4e-07 | 2.68e-09 -> 2.36e-07 (x87.9) [-8.85] | x21.0 | 4.45e-07 -> 8.12e-06 | 0.348, 0.260 | 1.64, 1.13 |
| 801 | 1.00e-10 -> 7.44e-07 | 7.92e-09 | 6.0e-10, 5.4e-10, 7.9e-09, 4.8e-08, 5.0e-08, 7.4e-07 | 5.44e-09 -> 7.44e-07 (x136.9) [-9.75] | x22.2 | 2.14e-06 -> 2.88e-05 | 0.352, 0.209 | 2.08, 1.10 |
| 1601 | 1.00e-10 -> 1.05e-06 | 9.61e-09 | 5.8e-10, 6.2e-10, 9.6e-09, 6.7e-08, 7.3e-08, 1.0e-06 | 1.12e-08 -> 1.05e-06 (x93.7) [-9.75] | x20.6 | 7.07e-06 -> 1.54e-04 | 0.375, 0.258 | 1.89, 1.14 |

Background A = 0.2, noise variant "Lt":

| N | dU t=0 -> 8 | dL t=8 | per-field |dU| t=8 (X,Y,L,Xt,Yt,Lt) | Ed t=0 -> 8 (growth) [z of max] | Ed far: growth | d(C_H) t=0 -> 8 | exp-fit rate (t>1) Ed, Ed_far | power-law exponent of Ed, Ed_far (t=2..8) |
|---|---|---|---|---|---|---|---|---|
| 201 | 9.98e-11 -> 1.32e-09 | 1.32e-09 | 3.4e-11, 2.2e-11, 1.3e-09, 3.0e-11, 2.9e-11, 5.5e-10 | 9.98e-11 -> 1.37e-08 (x136.8) [-9.30] | x116.7 | 1.77e-11 -> 1.31e-10 | 0.287, 0.273 | 1.18, 1.07 |
| 401 | 9.99e-11 -> 1.63e-09 | 1.63e-09 | 4.7e-11, 4.4e-11, 1.6e-09, 1.2e-10, 8.2e-11, 7.9e-10 | 9.99e-11 -> 2.45e-08 (x245.5) [-7.50] | x191.8 | 1.86e-11 -> 2.33e-10 | 0.282, 0.259 | 1.13, 1.01 |
| 801 | 9.99e-11 -> 1.48e-09 | 1.48e-09 | 1.7e-11, 1.6e-11, 1.5e-09, 2.0e-11, 1.4e-11, 6.2e-10 | 9.99e-11 -> 5.99e-08 (x599.3) [-9.28] | x405.0 | 1.76e-11 -> 8.30e-10 | 0.302, 0.255 | 1.27, 0.99 |
| 1601 | 9.99e-11 -> 1.67e-09 | 1.67e-09 | 2.0e-11, 1.9e-11, 1.7e-09, 4.8e-11, 3.1e-11, 8.7e-10 | 9.99e-11 -> 1.42e-07 (x1426.0) [-9.25] | x864.8 | 1.86e-11 -> 4.73e-09 | 0.322, 0.261 | 1.36, 1.00 |

## Step 3 - running into the lattice caustic

A = 0.20, u_c = 20.4307, domain z in [-10, 10], variant "plain". The caustic is a null plane u = t - z = u_c moving to +z; the first evolved particles to reach it do so at t_pred = 10.4307. Plain: exact Dirichlet data only in the ghost points.

| N | stop reason | t_stop | at t_pred-1: Xmin (evolved pts), |K| at that point, max err | same at t_pred-0.1 |
|---|---|---|---|---|
| 401 | max|U| > 1e6 at t=10.449287 | 10.4493 | 4.857e-02, 1.45e-05, 1.46e-05 | 4.561e-03, 3.61e-01, 1.35e-02 |
| 801 | max|U| > 1e6 at t=10.437291 | 10.4373 | 4.887e-02, 7.37e-07, 9.57e-07 | 4.864e-03, 1.80e-02, 7.25e-04 |
| 1601 | max|U| > 1e6 at t=10.441417 | 10.4414 | 4.887e-02, 5.13e-08, 6.16e-08 | 4.864e-03, 1.10e-03, 4.47e-05 |

First time any grid value X <= 0: N=401: (10.43684788336076, -10.0), N=801: (10.431213581180302, -10.0), N=1601: (10.431246865126056, -10.0)

Passing through the caustic (watch points; the code was NOT stopped at X=0):

| N | z | predicted t_c | X changed sign? at t | max|X-X_exact| before t_c | X-X_exact at t_c+0.5 | max|K| after t_c | t_last, X_last |
|---|---|---|---|---|---|---|---|
| 401 | -9.500 | 10.9307 | False None | 2.426e-06 | None | None | 10.4493, 2.354e-02 |
| 401 | -9.000 | 11.4307 | False None | 2.130e-06 | None | None | 10.4493, 4.799e-02 |
| 401 | -8.000 | 12.4307 | False None | 1.921e-06 | None | None | 10.4493, 9.689e-02 |
| 801 | -9.500 | 10.9307 | False None | 1.414e-07 | None | None | 10.4373, 2.413e-02 |
| 801 | -9.000 | 11.4307 | False None | 1.304e-07 | None | None | 10.4373, 4.858e-02 |
| 801 | -8.000 | 12.4307 | False None | 1.191e-07 | None | None | 10.4373, 9.748e-02 |
| 1601 | -9.500 | 10.9307 | False None | 8.596e-09 | None | None | 10.4414, 2.393e-02 |
| 1601 | -9.000 | 11.4307 | False None | 8.200e-09 | None | None | 10.4414, 4.838e-02 |
| 1601 | -8.000 | 12.4307 | False None | 7.487e-09 | None | None | 10.4414, 9.728e-02 |

Tidal eigenvalues measured by the lattice at interior watch points as their exact F -> 0 (highest resolution N=1601):

| z | predicted caustic time | F | t | X (numerical) | K_x | K_y | K_z |
|---|---|---|---|---|---|---|---|
| -9.500 | 10.9307 | 0.5 | 0.7062 | 5.000e-01 | -2.29e-11 | -2.29e-11 | -4.57e-11 |
| -9.500 | 10.9307 | 0.1 | 8.8875 | 9.991e-02 | 7.38e-09 | -1.72e-08 | -4.29e-09 |
| -9.000 | 11.4307 | 0.5 | 1.2062 | 5.000e-01 | -2.76e-11 | -2.76e-11 | -5.51e-11 |
| -9.000 | 11.4307 | 0.1 | 9.3875 | 9.991e-02 | -5.73e-08 | -5.68e-08 | -2.11e-08 |
| -8.000 | 12.4307 | 0.5 | 2.2062 | 5.000e-01 | 6.18e-11 | 2.55e-11 | 8.72e-11 |
| -8.000 | 12.4307 | 0.1 | 10.3875 | 9.991e-02 | -8.43e-08 | -9.22e-08 | -7.86e-08 |

A = 0.20, u_c = 20.4307, domain z in [-10, 10], variant "layer". The caustic is a null plane u = t - z = u_c moving to +z; the first evolved particles to reach it do so at t_pred = 12.4307. Layer: exact data imposed for z < max(-Zmax+2, z_caustic(t) - 0.05/|F'|), so the first evolved point to reach the caustic is 2 units inside the domain (t_pred = u_c - Zmax + 2), not next to the ghost zone.

| N | stop reason | t_stop | at t_pred-1: Xmin (evolved pts), |K| at that point, max err | same at t_pred-0.1 |
|---|---|---|---|---|
| 401 | max|U| > 1e6 at t=12.448485 | 12.4485 | 4.857e-02, 3.01e-04, 1.30e-04 | 4.575e-03, 6.57e-01, 2.71e-02 |
| 801 | max|U| > 1e6 at t=12.437160 | 12.4372 | 4.887e-02, 1.82e-05, 7.93e-06 | 4.865e-03, 3.13e-02, 1.39e-03 |
| 1601 | max|U| > 1e6 at t=12.436188 | 12.4362 | 4.887e-02, 1.12e-06, 4.94e-07 | 4.864e-03, 1.85e-03, 8.28e-05 |

First time any grid value X <= 0: N=401: None, N=801: (12.43116940702338, -8.0), N=1601: (12.431243741092292, -8.0)

Passing through the caustic (watch points; the code was NOT stopped at X=0):

| N | z | predicted t_c | X changed sign? at t | max|X-X_exact| before t_c | X-X_exact at t_c+0.5 | max|K| after t_c | t_last, X_last |
|---|---|---|---|---|---|---|---|
| 401 | -8.000 | 12.4307 | False None | 1.773e-05 | None | 2.325e+12 | 12.4485, 2.587e+07 |
| 401 | -7.500 | 12.9307 | False None | 3.282e-06 | None | None | 12.4485, 2.358e-02 |
| 401 | -7.000 | 13.4307 | False None | 2.032e-06 | None | None | 12.4485, 4.803e-02 |
| 801 | -8.000 | 12.4307 | True 1.243e+01 | 4.055e-07 | None | 9.656e+09 | 12.4372, -3.210e+01 |
| 801 | -7.500 | 12.9307 | False None | 1.882e-07 | None | None | 12.4372, 2.413e-02 |
| 801 | -7.000 | 13.4307 | False None | 1.220e-07 | None | None | 12.4372, 4.858e-02 |
| 1601 | -8.000 | 12.4307 | True 1.243e+01 | 3.222e-08 | None | 6.666e+12 | 12.4362, 5.986e+00 |
| 1601 | -7.500 | 12.9307 | False None | 1.147e-08 | None | None | 12.4362, 2.418e-02 |
| 1601 | -7.000 | 13.4307 | False None | 7.573e-09 | None | None | 12.4362, 4.863e-02 |

Tidal eigenvalues measured by the lattice at interior watch points as their exact F -> 0 (highest resolution N=1601):

| z | predicted caustic time | F | t | X (numerical) | K_x | K_y | K_z |
|---|---|---|---|---|---|---|---|
| -8.000 | 12.4307 | 0.5 | 2.2062 | 5.000e-01 | -1.74e-11 | -1.10e-11 | -2.82e-11 |
| -8.000 | 12.4307 | 0.1 | 10.3875 | 9.991e-02 | 3.98e-10 | 3.64e-11 | 1.14e-07 |
| -8.000 | 12.4307 | 0.02 | 12.0219 | 1.999e-02 | 1.55e-07 | 1.53e-07 | 1.98e-05 |
| -8.000 | 12.4307 | 0.005 | 12.3312 | 4.864e-03 | 4.64e-05 | 4.64e-05 | 1.85e-03 |
| -8.000 | 12.4307 | 0.001 | 12.4125 | 8.908e-04 | -1.49e-03 | -1.49e-03 | 4.62e-01 |
| -7.500 | 12.9307 | 0.5 | 2.7062 | 5.000e-01 | 5.07e-11 | 3.22e-11 | 8.30e-11 |
| -7.500 | 12.9307 | 0.1 | 10.8875 | 9.991e-02 | 1.62e-08 | 1.60e-08 | 1.30e-07 |
| -7.000 | 13.4307 | 0.5 | 3.2062 | 5.000e-01 | -1.81e-11 | -2.67e-11 | -4.47e-11 |
| -7.000 | 13.4307 | 0.1 | 11.3875 | 9.991e-02 | 3.75e-08 | 3.74e-08 | 1.73e-07 |

A = 0.50, u_c = 3.6167, domain z in [-2, 2], variant "plain". The caustic is a null plane u = t - z = u_c moving to +z; the first evolved particles to reach it do so at t_pred = 1.6167. Plain: exact Dirichlet data only in the ghost points.

| N | stop reason | t_stop | at t_pred-1: Xmin (evolved pts), |K| at that point, max err | same at t_pred-0.1 |
|---|---|---|---|---|
| 401 | max|U| > 1e6 at t=1.644863 | 1.6449 | 2.668e-01, 2.69e-02, 7.79e-08 | 2.647e-02, 5.67e-04, 4.63e-07 |
| 801 | max|U| > 1e6 at t=1.628652 | 1.6287 | 2.668e-01, 2.69e-02, 3.76e-08 | 2.647e-02, 5.66e-04, 6.65e-08 |
| 1601 | max|U| > 1e6 at t=1.623397 | 1.6234 | 2.670e-01, 2.69e-02, 1.86e-08 | 2.664e-02, 5.66e-04, 3.18e-08 |

First time any grid value X <= 0: N=401: (1.6174999684809757, -2.0), N=801: (1.6174999970954664, -2.0), N=1601: (1.6168749998423981, -2.0)

Passing through the caustic (watch points; the code was NOT stopped at X=0):

| N | z | predicted t_c | X changed sign? at t | max|X-X_exact| before t_c | X-X_exact at t_c+0.5 | max|K| after t_c | t_last, X_last |
|---|---|---|---|---|---|---|---|
| 401 | -1.500 | 2.1167 | False None | 8.191e-10 | None | None | 1.6449, 1.259e-01 |
| 401 | -1.000 | 2.6167 | False None | 2.146e-09 | None | None | 1.6449, 2.595e-01 |
| 401 | 0.000 | 3.6167 | False None | 2.387e-09 | None | None | 1.6449, 5.440e-01 |
| 801 | -1.500 | 2.1167 | False None | 4.797e-11 | None | None | 1.6287, 1.302e-01 |
| 801 | -1.000 | 2.6167 | False None | 1.291e-10 | None | None | 1.6287, 2.638e-01 |
| 801 | 0.000 | 3.6167 | False None | 1.455e-10 | None | None | 1.6287, 5.494e-01 |
| 1601 | -1.500 | 2.1167 | False None | 3.562e-12 | None | None | 1.6234, 1.316e-01 |
| 1601 | -1.000 | 2.6167 | False None | 8.453e-12 | None | None | 1.6234, 2.652e-01 |
| 1601 | 0.000 | 3.6167 | False None | 9.022e-12 | None | None | 1.6234, 5.512e-01 |

Tidal eigenvalues measured by the lattice at interior watch points as their exact F -> 0 (highest resolution N=1601):

| z | predicted caustic time | F | t | X (numerical) | K_x | K_y | K_z |
|---|---|---|---|---|---|---|---|
| -1.500 | 2.1167 | 0.5 | 0.2431 | 5.120e-01 | -3.32e-01 | 3.32e-01 | 3.57e-10 |
| -1.000 | 2.6167 | 0.5 | 0.7431 | 5.120e-01 | -3.32e-01 | 3.32e-01 | -1.56e-09 |

A = 0.50, u_c = 3.6167, domain z in [-2, 2], variant "layer". The caustic is a null plane u = t - z = u_c moving to +z; the first evolved particles to reach it do so at t_pred = 3.6167. Layer: exact data imposed for z < max(-Zmax+2, z_caustic(t) - 0.05/|F'|), so the first evolved point to reach the caustic is 2 units inside the domain (t_pred = u_c - Zmax + 2), not next to the ghost zone.

| N | stop reason | t_stop | at t_pred-1: Xmin (evolved pts), |K| at that point, max err | same at t_pred-0.1 |
|---|---|---|---|---|
| 401 | max|U| > 1e6 at t=3.632495 | 3.6325 | 2.668e-01, 2.68e-02, 1.61e-07 | 2.647e-02, 5.07e-04, 6.39e-06 |
| 801 | max|U| > 1e6 at t=3.623750 | 3.6237 | 2.668e-01, 2.69e-02, 5.24e-08 | 2.647e-02, 5.27e-04, 1.09e-06 |
| 1601 | max|U| > 1e6 at t=3.628919 | 3.6289 | 2.670e-01, 2.69e-02, 1.71e-08 | 2.664e-02, 5.94e-04, 2.59e-07 |

First time any grid value X <= 0: N=401: (3.6174997686808488, 0.0), N=801: (3.617499951571246, 0.0), N=1601: (3.6168749850408735, 0.0)

Passing through the caustic (watch points; the code was NOT stopped at X=0):

| N | z | predicted t_c | X changed sign? at t | max|X-X_exact| before t_c | X-X_exact at t_c+0.5 | max|K| after t_c | t_last, X_last |
|---|---|---|---|---|---|---|---|
| 401 | 0.000 | 3.6167 | True 3.617e+00 | 1.212e-08 | None | 1.219e+07 | 3.6325, -4.274e-03 |
| 401 | 0.500 | 4.1167 | False None | 2.032e-08 | None | None | 3.6325, 1.292e-01 |
| 401 | 1.000 | 4.6167 | False None | 1.090e-08 | None | None | 3.6325, 2.628e-01 |
| 801 | 0.000 | 3.6167 | True 3.617e+00 | 6.864e-09 | None | 8.575e+09 | 3.6237, -2.118e-02 |
| 801 | 0.500 | 4.1167 | False None | 1.231e-09 | None | None | 3.6237, 1.316e-01 |
| 801 | 1.000 | 4.6167 | False None | 7.101e-10 | None | None | 3.6237, 2.651e-01 |
| 1601 | 0.000 | 3.6167 | True 3.617e+00 | 7.625e-10 | None | 2.622e+12 | 3.6289, -2.185e-01 |
| 1601 | 0.500 | 4.1167 | False None | 8.866e-11 | None | None | 3.6289, 1.302e-01 |
| 1601 | 1.000 | 4.6167 | False None | 5.388e-11 | None | None | 3.6289, 2.637e-01 |

Tidal eigenvalues measured by the lattice at interior watch points as their exact F -> 0 (highest resolution N=1601):

| z | predicted caustic time | F | t | X (numerical) | K_x | K_y | K_z |
|---|---|---|---|---|---|---|---|
| 0.000 | 3.6167 | 0.5 | 1.7431 | 5.120e-01 | -3.32e-01 | 3.32e-01 | -9.42e-09 |
| 0.000 | 3.6167 | 0.1 | 3.2425 | 9.986e-02 | -1.01e-03 | 1.01e-03 | -2.71e-07 |
| 0.000 | 3.6167 | 0.02 | 3.5419 | 1.997e-02 | -4.12e-04 | 4.16e-04 | -8.79e-06 |
| 0.000 | 3.6167 | 0.005 | 3.5981 | 4.957e-03 | -9.84e-04 | 9.13e-04 | -1.24e-03 |
| 0.000 | 3.6167 | 0.001 | 3.6131 | 9.542e-04 | -1.43e-02 | -6.07e-03 | -2.71e-01 |
| 0.500 | 4.1167 | 0.5 | 2.2431 | 5.120e-01 | -3.32e-01 | 3.32e-01 | -3.30e-08 |
| 1.000 | 4.6167 | 0.5 | 2.7431 | 5.120e-01 | -3.32e-01 | 3.32e-01 | -4.47e-08 |

## Step 4 - purely local ("silent") rule along one worldline

The pulse is centred at z=0 at t=0, so z=0 is already inside the pulse at t=0; the test is therefore done on the worldline z = 4, which the pulse crosses at t = 4 (the physics is identical, translated). Lattice run: A=0.2, N=1601, Zmax=10, time series recorded at every RK4 step.

Lattice vs exact on this worldline: max|E_lattice - E_exact| = 7.10e-08, max|Theta_lattice - Theta_exact| = 1.71e-08 (max|E| = 0.400).

Silent ODE integrated (RK4 on the lattice time grid) from t_start to t = 8 or until it blows up (|y| > 1e6). Errors are over the interval where the ODE solution exists; "pulse window" = t_start..6.

| t_start | true E at start (K_x,K_y,K_z) | silent ODE blow-up time | max|E| true | max|E| silent | max|E_silent - E_true| (relative), pulse window | same, whole interval | max|sigma_silent - sigma_true| (max|sigma_true|) |
|---|---|---|---|---|---|---|---|
| 1.50 | (-8.88e-03, 8.88e-03, -9.78e-12) | None | 4.001e-01 | 1.163e-02 | 4.093e-01 (1.02) | 4.093e-01 (1.02) | 2.15e-01 (1.84e-01) |
| 2.50 | (-1.48e-01, 1.48e-01, -2.38e-09) | 6.044e+00 | 4.001e-01 | 4.433e+04 | 2.188e+02 (546.87) | 4.433e+04 (110807.48) | 2.12e+02 (1.84e-01) |
| 3.50 | (1.64e-01, -1.64e-01, -5.47e-09) | None | 4.001e-01 | 5.094e+02 | 3.621e-01 (0.91) | 5.094e+02 (1273.19) | 2.32e+01 (1.84e-01) |

With the TRUE E(t) inserted, the theta and sigma equations (geodesic deviation / Raychaudhuri) reproduce the lattice: max|sigma_ODE - sigma_lattice| = 7.07e-07, max|theta_ODE - theta_lattice| = 7.71e-07; pointwise residuals (centred differences of the lattice time series) theta-eq 1.04e-06, sigma-eq 4.08e-06. The silent E-equation residual is 8.24e-01, i.e. as large as dE/dt itself (max 7.98e-01): the missing term (curl H) is the whole wave.

## Step 5 - head-on collision of two pulses

Initial data: right-mover factor F(u)e^{+-beta(u)} with u = t - z - 6 (pulse centred at z=-6), left-mover F(v)e^{+-s beta(v)} with v = t + z - 6 (centred at z=+6); X = X_R X_L, Y = Y_R Y_L, L = 1; s = +1 aligned, s = -1 opposite sign of beta in the second pulse (both collinear, so the metric stays diagonal). The product is an exact solution wherever one of the two factors is trivial, i.e. outside the future of the region where both pulses are non-zero. Ghost points carry this exact product data; they stay exact (to 1e-8) until the tail of the other pulse reaches the boundary.

Exact relations used as independent checks:

* Area law (Szekeres): R_xx/X^2 + R_yy/Y^2 = 0 implies that the transverse area XY obeys the flat 2D wave equation of the (t,z) metric, hence XY = F(s_R)^2 + F(s_L)^2 - 1, where s_R, s_L are the null labels of the two null rays through the event. In the code rays dz/dt = +1/L are launched from z = -6 - s at t = 0 and integrated through the numerical L; when a ray reaches z = 0 the prediction XY(t,0) = 2F(s)^2 - 1 is compared with the simulation (symmetric collision, s_L = s_R). XY(z=0) -> 0 is predicted where F(s*) = 1/sqrt(2), i.e. BEFORE either single-wave focal point (F = 0).
* On the symmetry plane z = 0 all z-gradients of X, Y, L vanish, and the evolution equations give (XY)_tt/(XY) = L_tt/L with identical initial data, hence L(t,0) = X(t,0)Y(t,0) exactly. So the longitudinal stretch at the centre must collapse together with the transverse area.
* Singularity diagnostics at z=0 (where B_ab = 0 by the reflection symmetry in the aligned case, so K^2 = K_x^2+K_y^2+K_z^2 = Kretschmann/8 is an invariant; the code also evaluates the Kretschmann scalar directly from the sympy Riemann tensor as a check). If X, Y, L ~ tau^(a_x,a_y,a_z) (tau = proper time to the singularity), Raychaudhuri fixes sum a = sum a^2 =: S, and p = Theta/theta = a/S. Because L = XY at z=0, L follows the second root a_z = 1 - q_z of its geodesic-deviation equation L_tt = -K_z L; the spacetime (Kasner) exponents are then q = (a_x, a_y, 1 - a_z), and a vacuum Kasner singularity requires sum q = sum q^2 = 1 and S^2 K/theta^2 = q(1-q). K ~ 1/tau^2 -> infinity means a curvature singularity; a mere caustic of the lattice has K bounded (as in Step 3).
* Domains: "fixed-domain" = all points evolved, ghost points exact. "exact-layer tol=..." = in addition the exact product data are imposed on all points where one pulse factor is below tol (|v| or |u| beyond sqrt(ln(A/tol)) from the pulse centre), i.e. only the interaction region is evolved. Needed for A=0.3 because the single-wave caustic behind each incoming pulse reaches the boundary (t = 6 + u_c - Zmax = 7.84) before the centre collapses. The neglected tail (tol) is a modelling error, checked by varying tol.

### A=0.1,aligned,fixed-domain

| N | h | initial max|C_H|, max|C_M| | stop reason | t_end | max|L(0)-XY(0)| | area law: rays arrived, max|XY_num - XY_pred| | predicted t(XY(0)=0) from ray s* | last: L(0) | XY(0) | K^2 at z=0 | max K^2 (int. region) at z | max|C_H| | rms C_H (int.) | max L |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 401 | 0.2 | 5.3e-05, 1.5e-04 | L < 1e-3 at z=0.000, t=32.582716 | 32.58272 | 4.0e-07 | 23/25, 4.534e-04 | None | 9.998e-04 | 9.994e-04 | 8.798e+05 | 8.798e+05 at 0.00 | 7.56e+02 | 4.48e+01 | 6.172 |
| 801 | 0.1 | 3.6e-06, 1.1e-05 | L < 1e-3 at z=0.000, t=32.590930 | 32.59093 | 2.6e-08 | 23/25, 2.504e-05 | None | 1.000e-03 | 9.999e-04 | 5.836e+02 | 5.836e+02 at 0.00 | 4.96e-02 | 8.66e-03 | 6.302 |
| 1601 | 0.05 | 2.3e-07, 6.9e-07 | L < 1e-3 at z=0.000, t=32.593361 | 32.59336 | 1.7e-09 | 23/25, 8.798e-07 | None | 1.000e-03 | 1.000e-03 | 5.775e+02 | 5.779e+02 at 0.15 | 4.37e-02 | 2.28e-03 | 6.350 |
| 3201 | 0.025 | 1.5e-08, 4.4e-08 | L < 1e-3 at z=0.000, t=32.593554 | 32.59355 | 1.1e-10 | 23/25, 1.459e-07 | None | 1.000e-03 | 1.000e-03 | 5.892e+02 | 5.892e+02 at 0.00 | 5.56e-01 | 2.40e-02 | 6.351 |

First non-positive X / Y / L among evolved points: N=401: none; N=801: none; N=1601: none; N=3201: none

First time the maximum of K^2 = K_x^2+K_y^2+K_z^2 over evolved points exceeds a threshold, where, and the state there:

| N | threshold | t | z | X | Y | L | (K_x,K_y,K_z) | C_H there | max|C_H| | XY(z=0) | L(z=0) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 401 | 10 | 32.08202 | 0.000 | 8.393e-02 | 8.496e-02 | 7.131e-03 | (-5.25e-01, -5.15e-01, -3.14e+00) | -2.1e+00 | 2.1e+00 | 7.131e-03 | 0.0071 |
| 401 | 100 | 32.24206 | 0.000 | 6.949e-02 | 7.042e-02 | 4.894e-03 | (-2.74e+00, -3.02e+00, -9.46e+00) | -7.6e+00 | 7.6e+00 | 4.894e-03 | 0.0049 |
| 401 | 1000 | 32.35378 | 0.000 | 5.845e-02 | 5.929e-02 | 3.466e-03 | (-1.15e+01, -1.08e+01, -2.85e+01) | -2.5e+01 | 2.5e+01 | 3.466e-03 | 0.0035 |
| 401 | 10000 | 32.43782 | 0.000 | 4.940e-02 | 5.016e-02 | 2.478e-03 | (-3.85e+01, -3.76e+01, -8.64e+01) | -8.1e+01 | 8.1e+01 | 2.478e-03 | 0.0025 |
| 401 | 1e+06 | 32.55424 | 0.000 | 3.524e-02 | 3.584e-02 | 1.263e-03 | (-4.04e+02, -4.06e+02, -8.39e+02) | -8.2e+02 | 8.2e+02 | 1.263e-03 | 0.0013 |
| 801 | 10 | 32.32654 | 0.000 | 6.179e-02 | 6.269e-02 | 3.873e-03 | (1.29e+00, 1.30e+00, -2.58e+00) | 6.8e-03 | 6.8e-03 | 3.873e-03 | 0.0039 |
| 801 | 100 | 32.50787 | 0.000 | 4.206e-02 | 4.277e-02 | 1.799e-03 | (4.09e+00, 4.11e+00, -8.15e+00) | 2.2e-02 | 2.2e-02 | 1.799e-03 | 0.0018 |
| 1601 | 10 | 32.32901 | 0.050 | 6.173e-02 | 6.263e-02 | 4.932e-02 | (1.29e+00, 1.30e+00, -2.58e+00) | 8.3e-04 | 8.9e-04 | 3.866e-03 | 0.0039 |
| 1601 | 100 | 32.51053 | -0.050 | 4.201e-02 | 4.272e-02 | 5.689e-02 | (4.07e+00, 4.10e+00, -8.16e+00) | 2.3e-03 | 3.3e-03 | 1.795e-03 | 0.0018 |
| 3201 | 10 | 32.32917 | 0.000 | 6.173e-02 | 6.263e-02 | 3.866e-03 | (1.29e+00, 1.29e+00, -2.58e+00) | 5.4e-05 | 8.0e-05 | 3.866e-03 | 0.0039 |
| 3201 | 100 | 32.51074 | 0.025 | 4.201e-02 | 4.271e-02 | 1.561e-02 | (4.07e+00, 4.09e+00, -8.17e+00) | 2.3e-04 | 9.3e-04 | 1.794e-03 | 0.0018 |

Approach to the centre singularity, sampled when L(z=0) first drops below a level (K^2 = K_x^2+K_y^2+K_z^2 at z=0; p = Theta/theta; Kasner prediction K_i/theta^2 = p_i(1-p_i)):

| N | L(0) level | t | K^2(z=0) | Kretschmann/8 at z=0 | max|Kretschmann| (evolved) | XY(0) | p = Theta/theta | sum p^2 | K/theta^2 | Kasner q = (a_x, a_y, 1-a_z) | sum q, sum q^2 | q(1-q) | S^2 K/theta^2 | t_sing estimate | rms C_H (int.) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 401 | 0.5 | 16.84751 | 4.6234e-06 | 4.6234e-06 | 5.407e-03 | 4.997e-01 | (0.250, 0.250, 0.500) | 0.3750 | (0.0311, 0.0313, -0.0625) | (0.668, 0.665, -0.333) | 1.000, 1.000 | (0.222, 0.223, -0.444) | (0.221, 0.223, -0.445) | 32.7602 | 7.3e-04 |
| 401 | 0.2 | 24.75214 | 7.2090e-05 | 7.2090e-05 | 1.238e-02 | 2.000e-01 | (0.251, 0.249, 0.500) | 0.3750 | (0.0316, 0.0311, -0.0624) | (0.668, 0.665, -0.333) | 1.000, 1.000 | (0.222, 0.223, -0.444) | (0.224, 0.221, -0.443) | 32.7561 | 1.9e-03 |
| 401 | 0.1 | 27.99668 | 5.7989e-04 | 5.7988e-04 | 1.807e-02 | 9.996e-02 | (0.251, 0.249, 0.500) | 0.3750 | (0.0293, 0.0335, -0.0622) | (0.668, 0.665, -0.333) | 1.000, 1.000 | (0.222, 0.223, -0.444) | (0.208, 0.239, -0.442) | 32.7487 | 3.4e-03 |
| 401 | 0.05 | 29.92196 | 4.6333e-03 | 4.6321e-03 | 3.718e-02 | 4.997e-02 | (0.251, 0.249, 0.500) | 0.3750 | (0.0361, 0.0281, -0.0608) | (0.669, 0.665, -0.333) | 1.000, 1.000 | (0.222, 0.223, -0.444) | (0.257, 0.200, -0.433) | 32.7416 | 5.1e-03 |
| 401 | 0.02 | 31.32183 | 6.8644e-02 | 6.7649e-02 | 5.879e-01 | 1.999e-02 | (0.251, 0.249, 0.500) | 0.3750 | (0.0450, 0.0300, -0.0500) | (0.668, 0.665, -0.333) | 1.000, 1.000 | (0.222, 0.223, -0.444) | (0.320, 0.213, -0.355) | 32.7357 | 7.8e-03 |
| 401 | 0.01 | 31.89452 | 1.2917e+00 | 1.1752e+00 | 9.401e+00 | 9.993e-03 | (0.251, 0.249, 0.500) | 0.3750 | (-0.0068, 0.0215, -0.1103) | (0.669, 0.665, -0.333) | 1.000, 1.000 | (0.222, 0.223, -0.444) | (-0.048, 0.153, -0.785) | 32.7339 | 3.0e-02 |
| 401 | 0.005 | 32.24692 | 1.1299e+01 | 1.0873e+01 | 8.699e+01 | 4.829e-03 | (0.251, 0.249, 0.500) | 0.3750 | (-0.0247, 0.0565, -0.0932) | (0.669, 0.665, -0.333) | 1.000, 1.000 | (0.222, 0.223, -0.444) | (-0.176, 0.402, -0.663) | 32.7331 | 5.6e-02 |
| 401 | 0.002 | 32.50048 | 4.8811e+02 | 4.8777e+02 | 3.902e+03 | 1.799e-03 | (0.251, 0.249, 0.500) | 0.3750 | (-0.0772, 0.1334, -0.0688) | (0.669, 0.665, -0.333) | 1.000, 1.000 | (0.222, 0.223, -0.444) | (-0.549, 0.949, -0.489) | 32.7336 | 5.4e-02 |
| 801 | 0.5 | 16.84027 | 4.6303e-06 | 4.6303e-06 | 4.013e-04 | 4.997e-01 | (0.250, 0.250, 0.500) | 0.3750 | (0.0313, 0.0312, -0.0625) | (0.668, 0.665, -0.333) | 1.000, 1.000 | (0.222, 0.223, -0.444) | (0.223, 0.222, -0.444) | 32.7451 | 5.3e-05 |
| 801 | 0.2 | 24.74605 | 7.2366e-05 | 7.2366e-05 | 8.299e-04 | 1.998e-01 | (0.251, 0.249, 0.500) | 0.3750 | (0.0312, 0.0313, -0.0625) | (0.668, 0.665, -0.333) | 1.000, 1.000 | (0.222, 0.223, -0.444) | (0.222, 0.222, -0.444) | 32.7447 | 1.4e-04 |
| 801 | 0.1 | 27.98760 | 5.7854e-04 | 5.7854e-04 | 4.628e-03 | 9.995e-02 | (0.251, 0.249, 0.500) | 0.3750 | (0.0312, 0.0313, -0.0624) | (0.669, 0.665, -0.333) | 1.000, 1.000 | (0.222, 0.223, -0.444) | (0.222, 0.223, -0.444) | 32.7440 | 2.4e-04 |
| 801 | 0.05 | 29.91558 | 4.6300e-03 | 4.6300e-03 | 3.704e-02 | 4.997e-02 | (0.251, 0.249, 0.500) | 0.3750 | (0.0312, 0.0314, -0.0624) | (0.669, 0.665, -0.333) | 1.000, 1.000 | (0.222, 0.223, -0.444) | (0.222, 0.223, -0.444) | 32.7431 | 3.5e-04 |
| 801 | 0.02 | 31.32017 | 7.2350e-02 | 7.2349e-02 | 5.788e-01 | 2.000e-02 | (0.251, 0.249, 0.500) | 0.3750 | (0.0312, 0.0314, -0.0623) | (0.669, 0.665, -0.333) | 1.000, 1.000 | (0.222, 0.223, -0.444) | (0.222, 0.223, -0.443) | 32.7421 | 5.0e-04 |
| 801 | 0.01 | 31.89659 | 5.8010e-01 | 5.8010e-01 | 4.641e+00 | 9.998e-03 | (0.251, 0.249, 0.500) | 0.3750 | (0.0312, 0.0314, -0.0623) | (0.669, 0.665, -0.333) | 1.000, 1.000 | (0.222, 0.223, -0.444) | (0.222, 0.223, -0.443) | 32.7416 | 6.5e-04 |
| 801 | 0.005 | 32.23906 | 4.6491e+00 | 4.6491e+00 | 3.719e+01 | 4.999e-03 | (0.251, 0.249, 0.500) | 0.3750 | (0.0312, 0.0314, -0.0623) | (0.669, 0.665, -0.333) | 1.000, 1.000 | (0.222, 0.223, -0.444) | (0.222, 0.223, -0.443) | 32.7413 | 1.1e-03 |
| 801 | 0.002 | 32.48862 | 7.2824e+01 | 7.2824e+01 | 5.826e+02 | 2.000e-03 | (0.251, 0.249, 0.500) | 0.3750 | (0.0312, 0.0314, -0.0623) | (0.669, 0.665, -0.333) | 1.000, 1.000 | (0.222, 0.223, -0.444) | (0.222, 0.223, -0.443) | 32.7411 | 3.3e-03 |
| 1601 | 0.5 | 16.83792 | 4.6286e-06 | 4.6286e-06 | 4.408e-05 | 4.997e-01 | (0.250, 0.250, 0.500) | 0.3750 | (0.0313, 0.0312, -0.0625) | (0.668, 0.665, -0.333) | 1.000, 1.000 | (0.222, 0.223, -0.444) | (0.223, 0.222, -0.444) | 32.7441 | 3.4e-06 |
| 1601 | 0.2 | 24.74109 | 7.2227e-05 | 7.2227e-05 | 5.778e-04 | 2.000e-01 | (0.251, 0.249, 0.500) | 0.3750 | (0.0312, 0.0313, -0.0625) | (0.668, 0.665, -0.333) | 1.000, 1.000 | (0.222, 0.223, -0.444) | (0.222, 0.222, -0.444) | 32.7441 | 9.1e-06 |
| 1601 | 0.1 | 27.98565 | 5.7790e-04 | 5.7790e-04 | 4.623e-03 | 9.999e-02 | (0.251, 0.249, 0.500) | 0.3750 | (0.0312, 0.0313, -0.0625) | (0.669, 0.665, -0.333) | 1.000, 1.000 | (0.222, 0.223, -0.444) | (0.222, 0.223, -0.444) | 32.7440 | 1.5e-05 |
| 1601 | 0.05 | 29.91487 | 4.6247e-03 | 4.6247e-03 | 3.700e-02 | 4.999e-02 | (0.251, 0.249, 0.500) | 0.3750 | (0.0312, 0.0313, -0.0625) | (0.669, 0.665, -0.333) | 1.000, 1.000 | (0.222, 0.223, -0.444) | (0.222, 0.223, -0.444) | 32.7440 | 2.3e-05 |
| 1601 | 0.02 | 31.32097 | 7.2260e-02 | 7.2260e-02 | 5.781e-01 | 2.000e-02 | (0.251, 0.249, 0.500) | 0.3750 | (0.0312, 0.0313, -0.0625) | (0.669, 0.665, -0.333) | 1.000, 1.000 | (0.222, 0.223, -0.444) | (0.222, 0.223, -0.444) | 32.7439 | 3.2e-05 |
| 1601 | 0.01 | 31.89782 | 5.7815e-01 | 5.7815e-01 | 4.625e+00 | 9.998e-03 | (0.251, 0.249, 0.500) | 0.3750 | (0.0312, 0.0313, -0.0625) | (0.669, 0.665, -0.333) | 1.000, 1.000 | (0.222, 0.223, -0.444) | (0.222, 0.223, -0.444) | 32.7439 | 4.5e-05 |
| 1601 | 0.005 | 32.24079 | 4.6257e+00 | 4.6257e+00 | 3.701e+01 | 4.999e-03 | (0.251, 0.249, 0.500) | 0.3750 | (0.0312, 0.0314, -0.0625) | (0.669, 0.665, -0.333) | 1.000, 1.000 | (0.222, 0.223, -0.444) | (0.222, 0.223, -0.444) | 32.7438 | 9.0e-05 |
| 1601 | 0.002 | 32.49080 | 7.2293e+01 | 7.2293e+01 | 5.783e+02 | 2.000e-03 | (0.251, 0.249, 0.500) | 0.3750 | (0.0312, 0.0313, -0.0625) | (0.669, 0.665, -0.333) | 1.000, 1.000 | (0.222, 0.223, -0.444) | (0.222, 0.223, -0.444) | 32.7438 | 3.1e-04 |
| 3201 | 0.5 | 16.83370 | 4.6238e-06 | 4.6238e-06 | 4.458e-05 | 4.999e-01 | (0.250, 0.250, 0.500) | 0.3750 | (0.0313, 0.0312, -0.0625) | (0.668, 0.665, -0.333) | 1.000, 1.000 | (0.222, 0.223, -0.444) | (0.223, 0.222, -0.444) | 32.7441 | 2.2e-07 |
| 3201 | 0.2 | 24.74131 | 7.2237e-05 | 7.2237e-05 | 5.779e-04 | 2.000e-01 | (0.251, 0.249, 0.500) | 0.3750 | (0.0312, 0.0313, -0.0625) | (0.668, 0.665, -0.333) | 1.000, 1.000 | (0.222, 0.223, -0.444) | (0.222, 0.222, -0.444) | 32.7441 | 5.7e-07 |
| 3201 | 0.1 | 27.98552 | 5.7786e-04 | 5.7786e-04 | 4.623e-03 | 9.999e-02 | (0.251, 0.249, 0.500) | 0.3750 | (0.0312, 0.0313, -0.0625) | (0.669, 0.665, -0.333) | 1.000, 1.000 | (0.222, 0.223, -0.444) | (0.222, 0.223, -0.444) | 32.7441 | 9.7e-07 |
| 3201 | 0.05 | 29.91470 | 4.6234e-03 | 4.6234e-03 | 3.699e-02 | 4.999e-02 | (0.251, 0.249, 0.500) | 0.3750 | (0.0312, 0.0313, -0.0625) | (0.669, 0.665, -0.333) | 1.000, 1.000 | (0.222, 0.223, -0.444) | (0.222, 0.223, -0.444) | 32.7440 | 1.4e-06 |
| 3201 | 0.02 | 31.32086 | 7.2221e-02 | 7.2221e-02 | 5.778e-01 | 2.000e-02 | (0.251, 0.249, 0.500) | 0.3750 | (0.0312, 0.0313, -0.0625) | (0.669, 0.665, -0.333) | 1.000, 1.000 | (0.222, 0.223, -0.444) | (0.222, 0.223, -0.444) | 32.7440 | 2.0e-06 |
| 3201 | 0.01 | 31.89784 | 5.7784e-01 | 5.7784e-01 | 4.623e+00 | 9.999e-03 | (0.251, 0.249, 0.500) | 0.3750 | (0.0312, 0.0313, -0.0625) | (0.669, 0.665, -0.333) | 1.000, 1.000 | (0.222, 0.223, -0.444) | (0.222, 0.223, -0.444) | 32.7440 | 2.8e-06 |
| 3201 | 0.005 | 32.24087 | 4.6224e+00 | 4.6224e+00 | 3.698e+01 | 5.000e-03 | (0.251, 0.249, 0.500) | 0.3750 | (0.0312, 0.0313, -0.0625) | (0.669, 0.665, -0.333) | 1.000, 1.000 | (0.222, 0.223, -0.444) | (0.222, 0.223, -0.444) | 32.7440 | 6.2e-06 |
| 3201 | 0.002 | 32.49096 | 7.2221e+01 | 7.2221e+01 | 5.778e+02 | 2.000e-03 | (0.251, 0.249, 0.500) | 0.3750 | (0.0312, 0.0313, -0.0625) | (0.669, 0.665, -0.333) | 1.000, 1.000 | (0.222, 0.223, -0.444) | (0.222, 0.223, -0.444) | 32.7440 | 3.2e-05 |

### A=0.1,opposite,fixed-domain

| N | h | initial max|C_H|, max|C_M| | stop reason | t_end | max|L(0)-XY(0)| | area law: rays arrived, max|XY_num - XY_pred| | predicted t(XY(0)=0) from ray s* | last: L(0) | XY(0) | K^2 at z=0 | max K^2 (int. region) at z | max|C_H| | rms C_H (int.) | max L |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 401 | 0.2 | 5.3e-05, 1.5e-04 | L < 1e-3 at z=0.200, t=32.817681 | 32.81768 | 5.7e+03 | 25/25, 5.805e-04 | 3.269e+01 | 5.717e+03 | 7.469e-01 | 7.974e+15 | 1.318e+24 at 0.20 | 9.92e+11 | 8.25e+10 | 5716.775 |
| 801 | 0.1 | 3.6e-06, 1.1e-05 | L < 1e-3 at z=-1.800, t=32.799669 | 32.79967 | 2.4e+06 | 25/25, 3.508e-05 | 3.276e+01 | 2.380e+06 | 2.861e+04 | 8.457e+16 | 9.700e+19 at -1.70 | 8.53e+09 | 6.00e+08 | 483757869.221 |
| 1601 | 0.05 | 2.3e-07, 6.9e-07 | L < 1e-3 at z=1.400, t=32.780080 | 32.78008 | 2.2e+04 | 25/25, 1.861e-01 | 3.277e+01 | -2.231e+04 | 7.383e-01 | 5.150e+15 | 1.323e+25 at 1.40 | 3.15e+12 | 1.43e+11 | 1784931156.369 |
| 3201 | 0.025 | 1.5e-08, 4.4e-08 | L < 1e-3 at z=-0.700, t=32.767632 | 32.76763 | 3.9e+01 | 23/25, 1.848e-07 | None | 3.869e+01 | 2.642e-06 | 4.083e+10 | 6.577e+28 at 0.98 | 2.21e+14 | 6.53e+12 | 820394.821 |

First non-positive X / Y / L among evolved points: N=401: {'X': {'t': 32.81768081750416, 'z': 0.0}, 'Y': {'t': 32.81768081750416, 'z': 0.0}, 'L': {'t': 32.81768081750416, 'z': 0.20000000000000284}}; N=801: {'X': {'t': 32.774692150175326, 'z': -0.7999999999999972}, 'Y': {'t': 32.774692150175326, 'z': 0.8000000000000043}, 'L': {'t': 32.799668958490464, 'z': -1.7999999999999972}}; N=1601: {'X': {'t': 32.767591918538464, 'z': -0.8499999999999943}, 'Y': {'t': 32.767591918538464, 'z': 0.8500000000000014}, 'L': {'t': 32.78008005096659, 'z': 1.4000000000000057}}; N=3201: {'X': {'t': 32.767632223314024, 'z': -0.9749999999999943}, 'Y': {'t': 32.767632223314024, 'z': 0.9750000000000014}, 'L': {'t': 32.767632223314024, 'z': -0.6999999999999957}}

First time the maximum of K^2 = K_x^2+K_y^2+K_z^2 over evolved points exceeds a threshold, where, and the state there:

| N | threshold | t | z | X | Y | L | (K_x,K_y,K_z) | C_H there | max|C_H| | XY(z=0) | L(z=0) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 401 | 10 | 32.41824 | 0.800 | 5.735e-02 | 5.742e-02 | 1.838e+00 | (1.63e+00, 1.63e+00, -3.27e+00) | -5.3e-03 | 5.2e-02 | 3.356e-03 | 6.7697 |
| 401 | 100 | 32.56804 | -0.800 | 4.057e-02 | 4.051e-02 | 2.186e+00 | (4.63e+00, 4.62e+00, -9.28e+00) | -1.5e-02 | 5.8e-02 | 1.696e-03 | 8.0321 |
| 401 | 1000 | 32.66790 | -0.800 | 2.704e-02 | 2.700e-02 | 2.678e+00 | (1.56e+01, 1.56e+01, -3.13e+01) | -4.7e-02 | 6.2e-02 | 7.732e-04 | 9.7780 |
| 401 | 10000 | 32.71783 | -0.800 | 1.883e-02 | 1.880e-02 | 3.207e+00 | (4.64e+01, 4.63e+01, -9.29e+01) | -8.8e-02 | 8.8e-02 | 3.902e-04 | 11.5981 |
| 401 | 1e+06 | 32.76776 | -0.800 | 8.047e-03 | 8.030e-03 | 4.796e+00 | (6.62e+02, 6.62e+02, -1.25e+03) | 3.8e+01 | 3.8e+01 | 8.885e-05 | 16.5654 |
| 801 | 10 | 32.37505 | -0.800 | 5.975e-02 | 5.968e-02 | 1.799e+00 | (1.46e+00, 1.46e+00, -2.91e+00) | -2.9e-04 | 3.9e-03 | 3.630e-03 | 6.6375 |
| 801 | 100 | 32.54990 | -0.800 | 4.023e-02 | 4.017e-02 | 2.191e+00 | (4.78e+00, 4.77e+00, -9.55e+00) | -9.3e-04 | 4.1e-03 | 1.668e-03 | 8.0631 |
| 801 | 1000 | 32.64981 | -0.800 | 2.658e-02 | 2.653e-02 | 2.695e+00 | (1.66e+01, 1.66e+01, -3.31e+01) | -3.1e-03 | 4.2e-03 | 7.479e-04 | 9.8551 |
| 801 | 10000 | 32.69976 | -0.800 | 1.825e-02 | 1.821e-02 | 3.252e+00 | (5.12e+01, 5.12e+01, -1.02e+02) | -5.0e-03 | 5.5e-03 | 3.678e-04 | 11.7679 |
| 801 | 1e+06 | 32.74972 | 0.800 | 7.059e-03 | 7.075e-03 | 5.182e+00 | (9.08e+02, 9.09e+02, -1.79e+03) | 1.5e+01 | 1.5e+01 | 7.291e-05 | 17.5716 |
| 1601 | 10 | 32.35547 | 0.850 | 6.153e-02 | 6.160e-02 | 1.734e+00 | (1.33e+00, 1.33e+00, -2.66e+00) | -1.6e-05 | 2.5e-04 | 3.855e-03 | 6.5383 |
| 1601 | 100 | 32.54280 | 0.850 | 4.088e-02 | 4.094e-02 | 2.125e+00 | (4.53e+00, 4.53e+00, -9.06e+00) | -5.6e-05 | 2.7e-04 | 1.727e-03 | 7.9941 |
| 1601 | 1000 | 32.64271 | -0.850 | 2.745e-02 | 2.740e-02 | 2.595e+00 | (1.50e+01, 1.50e+01, -3.01e+01) | -1.8e-04 | 2.7e-04 | 7.955e-04 | 9.7038 |
| 1601 | 10000 | 32.69266 | -0.850 | 1.929e-02 | 1.925e-02 | 3.095e+00 | (4.34e+01, 4.33e+01, -8.67e+01) | -3.6e-04 | 3.6e-04 | 4.079e-04 | 11.4677 |
| 1601 | 1e+06 | 32.74262 | -0.850 | 8.689e-03 | 8.670e-03 | 4.610e+00 | (4.75e+02, 4.75e+02, -9.50e+02) | 2.5e-01 | 2.5e-01 | 1.005e-04 | 16.2751 |
| 3201 | 10 | 32.35551 | -0.825 | 6.159e-02 | 6.151e-02 | 1.747e+00 | (1.33e+00, 1.33e+00, -2.66e+00) | -1.0e-06 | 1.6e-05 | 3.853e-03 | 6.5390 |
| 3201 | 100 | 32.53660 | -0.825 | 4.169e-02 | 4.163e-02 | 2.122e+00 | (4.29e+00, 4.29e+00, -8.58e+00) | -3.3e-06 | 1.7e-05 | 1.789e-03 | 7.9234 |
| 3201 | 1000 | 32.63651 | -0.825 | 2.836e-02 | 2.832e-02 | 2.572e+00 | (1.36e+01, 1.36e+01, -2.73e+01) | -1.0e-05 | 1.7e-05 | 8.471e-04 | 9.5525 |
| 3201 | 10000 | 32.69270 | -0.825 | 1.927e-02 | 1.923e-02 | 3.120e+00 | (4.35e+01, 4.35e+01, -8.70e+01) | -2.4e-05 | 2.4e-05 | 4.070e-04 | 11.4741 |
| 3201 | 1e+06 | 32.74266 | 0.825 | 8.636e-03 | 8.656e-03 | 4.655e+00 | (4.80e+02, 4.80e+02, -9.60e+02) | 1.5e-02 | 1.5e-02 | 9.985e-05 | 16.3034 |

Approach to the centre singularity, sampled when L(z=0) first drops below a level (K^2 = K_x^2+K_y^2+K_z^2 at z=0; p = Theta/theta; Kasner prediction K_i/theta^2 = p_i(1-p_i)):

| N | L(0) level | t | K^2(z=0) | Kretschmann/8 at z=0 | max|Kretschmann| (evolved) | XY(0) | p = Theta/theta | sum p^2 | K/theta^2 | Kasner q = (a_x, a_y, 1-a_z) | sum q, sum q^2 | q(1-q) | S^2 K/theta^2 | t_sing estimate | rms C_H (int.) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|

### A=0.3,aligned,fixed-domain

| N | h | initial max|C_H|, max|C_M| | stop reason | t_end | max|L(0)-XY(0)| | area law: rays arrived, max|XY_num - XY_pred| | predicted t(XY(0)=0) from ray s* | last: L(0) | XY(0) | K^2 at z=0 | max K^2 (int. region) at z | max|C_H| | rms C_H (int.) | max L |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 301 | 0.05 | 2.1e-06, 6.5e-06 | L < 1e-3 at z=-7.500, t=7.862342 | 7.86234 | 1.6e-09 | 20/25, 1.994e-05 | None | 2.502e-01 | 2.502e-01 | 3.424e-01 | 2.292e+00 at 1.95 | 9.92e+09 | 8.07e-05 | 1.543 |
| 601 | 0.025 | 1.3e-07, 4.1e-07 | L < 1e-3 at z=-7.500, t=7.837238 | 7.83724 | 9.8e-11 | 20/25, 6.211e-06 | None | 2.578e-01 | 2.578e-01 | 3.428e-01 | 2.240e+00 at -1.90 | 3.89e+10 | 4.94e-06 | 1.532 |
| 1201 | 0.0125 | 8.2e-09, 2.6e-08 | max|U| > 1e6 at t=7.83741 | 7.83741 | 6.2e-12 | 20/25, 1.575e-06 | None | 2.578e-01 | 2.578e-01 | 3.428e-01 | 2.241e+00 at 1.91 | 9.63e+10 | 3.51e-07 | 276.640 |

First non-positive X / Y / L among evolved points: N=301: {'X': {'t': 7.86234182599856, 'z': -7.5}, 'Y': {'t': 7.86234182599856, 'z': -7.5}, 'L': {'t': 7.86234182599856, 'z': -7.5}}; N=601: {'X': {'t': 7.837238257338557, 'z': -7.5}, 'Y': {'t': 7.837238257338557, 'z': -7.5}, 'L': {'t': 7.837238257338557, 'z': -7.5}}; N=1201: {'X': {'t': 7.837412952621584, 'z': 7.5}, 'Y': {'t': 7.837412952621584, 'z': 7.5}}

First time the maximum of K^2 = K_x^2+K_y^2+K_z^2 over evolved points exceeds a threshold, where, and the state there:

| N | threshold | t | z | X | Y | L | (K_x,K_y,K_z) | C_H there | max|C_H| | XY(z=0) | L(z=0) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 301 | 10 | 7.79196 | -7.500 | 4.690e-03 | 4.690e-03 | 9.975e-01 | (-3.88e-01, -3.88e-01, 3.68e+00) | 1.5e+00 | 1.5e+00 | 2.718e-01 | 0.2718 |
| 301 | 100 | 7.80547 | -7.500 | 3.250e-03 | 3.250e-03 | 9.960e-01 | (-2.71e+00, -2.71e+00, 1.19e+01) | 3.3e+00 | 3.3e+00 | 2.676e-01 | 0.2676 |
| 301 | 1000 | 7.81547 | -7.500 | 2.186e-03 | 2.186e-03 | 9.935e-01 | (-1.84e+01, -1.84e+01, 4.20e+01) | 2.6e+00 | 2.6e+00 | 2.645e-01 | 0.2645 |
| 301 | 10000 | 7.82207 | 7.500 | 1.485e-03 | 1.485e-03 | 9.895e-01 | (-1.07e+02, -1.07e+02, 1.41e+02) | -3.7e+01 | 3.7e+01 | 2.625e-01 | 0.2625 |
| 301 | 1e+06 | 7.82862 | 7.500 | 7.993e-04 | 7.993e-04 | 9.779e-01 | (-1.62e+03, -1.62e+03, 9.52e+02) | -1.1e+03 | 1.1e+03 | 2.605e-01 | 0.2605 |
| 601 | 10 | 7.81766 | -7.500 | 1.951e-03 | 1.951e-03 | 9.996e-01 | (-5.53e-01, -5.53e-01, 3.66e+00) | 1.3e+00 | 1.3e+00 | 2.638e-01 | 0.2638 |
| 601 | 100 | 7.82259 | -7.500 | 1.424e-03 | 1.424e-03 | 9.993e-01 | (-2.75e+00, -2.75e+00, 9.97e+00) | 2.2e+00 | 2.2e+00 | 2.623e-01 | 0.2623 |
| 601 | 1000 | 7.82750 | 7.500 | 9.011e-04 | 9.011e-04 | 9.989e-01 | (-2.38e+01, -2.38e+01, 4.22e+01) | -2.7e+00 | 2.7e+00 | 2.608e-01 | 0.2608 |
| 601 | 10000 | 7.82913 | 7.500 | 7.275e-04 | 7.275e-04 | 9.985e-01 | (-6.24e+01, -6.24e+01, 8.24e+01) | -2.1e+01 | 2.1e+01 | 2.603e-01 | 0.2603 |
| 601 | 1e+06 | 7.83239 | 7.500 | 3.817e-04 | 3.817e-04 | 9.968e-01 | (-1.02e+03, -1.02e+03, 6.05e+02) | -7.2e+02 | 7.2e+02 | 2.593e-01 | 0.2593 |
| 1201 | 10 | 7.82859 | 7.500 | 7.857e-04 | 7.857e-04 | 9.999e-01 | (-8.88e-01, -8.88e-01, 3.95e+00) | 1.1e+00 | 1.1e+00 | 2.605e-01 | 0.2605 |
| 1201 | 100 | 7.83103 | 7.500 | 5.256e-04 | 5.256e-04 | 9.999e-01 | (-6.20e+00, -6.20e+00, 1.41e+01) | 8.3e-01 | 8.3e-01 | 2.597e-01 | 0.2597 |
| 1201 | 1000 | 7.83184 | 7.500 | 4.390e-04 | 4.390e-04 | 9.998e-01 | (-1.42e+01, -1.42e+01, 2.47e+01) | -1.8e+00 | 1.8e+00 | 2.595e-01 | 0.2595 |
| 1201 | 10000 | 7.83346 | -7.500 | 2.662e-04 | 2.662e-04 | 9.997e-01 | (-1.30e+02, -1.30e+02, 1.17e+02) | -7.2e+01 | 7.2e+01 | 2.590e-01 | 0.2590 |
| 1201 | 1e+06 | 7.83427 | -7.500 | 1.800e-04 | 1.800e-04 | 9.995e-01 | (-6.94e+02, -6.94e+02, 3.91e+02) | -5.0e+02 | 5.0e+02 | 2.588e-01 | 0.2588 |

Approach to the centre singularity, sampled when L(z=0) first drops below a level (K^2 = K_x^2+K_y^2+K_z^2 at z=0; p = Theta/theta; Kasner prediction K_i/theta^2 = p_i(1-p_i)):

| N | L(0) level | t | K^2(z=0) | Kretschmann/8 at z=0 | max|Kretschmann| (evolved) | XY(0) | p = Theta/theta | sum p^2 | K/theta^2 | Kasner q = (a_x, a_y, 1-a_z) | sum q, sum q^2 | q(1-q) | S^2 K/theta^2 | t_sing estimate | rms C_H (int.) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 301 | 0.5 | 7.10165 | 1.1444e+00 | 1.1444e+00 | 9.155e+00 | 4.999e-01 | (0.537, -0.037, 0.500) | 0.5397 | (-0.4172, 0.3974, 0.0198) | (0.995, -0.068, 0.073) | 1.000, 1.000 | (0.005, -0.073, 0.068) | (-1.432, 1.364, 0.068) | 8.4619 | 3.9e-05 |
| 601 | 0.5 | 7.10369 | 1.1439e+00 | 1.1439e+00 | 9.151e+00 | 4.992e-01 | (0.536, -0.036, 0.500) | 0.5383 | (-0.4155, 0.3964, 0.0192) | (0.995, -0.066, 0.071) | 1.000, 1.000 | (0.005, -0.071, 0.066) | (-1.434, 1.368, 0.066) | 8.4652 | 2.5e-06 |
| 1201 | 0.5 | 7.10158 | 1.1444e+00 | 1.1444e+00 | 9.155e+00 | 4.999e-01 | (0.537, -0.037, 0.500) | 0.5397 | (-0.4172, 0.3973, 0.0198) | (0.995, -0.068, 0.074) | 1.000, 1.000 | (0.005, -0.073, 0.068) | (-1.432, 1.364, 0.068) | 8.4618 | 1.7e-07 |

### A=0.3,aligned,exact-layer tol=0.0001

| N | h | initial max|C_H|, max|C_M| | stop reason | t_end | max|L(0)-XY(0)| | area law: rays arrived, max|XY_num - XY_pred| | predicted t(XY(0)=0) from ray s* | last: L(0) | XY(0) | K^2 at z=0 | max K^2 (int. region) at z | max|C_H| | rms C_H (int.) | max L |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 301 | 0.05 | 2.1e-06, 6.5e-06 | L < 1e-3 at z=0.000, t=8.938122 | 8.93812 | 1.2e-06 | 23/25, 2.527e-05 | None | 9.995e-04 | 9.983e-04 | 3.363e+06 | 3.413e+06 at 0.05 | 4.35e+01 | 3.16e+00 | 3.438 |
| 601 | 0.025 | 1.3e-07, 4.1e-07 | L < 1e-3 at z=0.000, t=8.938258 | 8.93826 | 1.2e-06 | 23/25, 6.499e-06 | None | 9.998e-04 | 9.986e-04 | 3.427e+06 | 3.427e+06 at 0.00 | 2.09e+01 | 1.05e+00 | 3.440 |
| 1201 | 0.0125 | 8.2e-09, 2.6e-08 | L < 1e-3 at z=0.000, t=8.938265 | 8.93826 | 1.2e-06 | 23/25, 1.604e-06 | None | 9.998e-04 | 9.986e-04 | 3.392e+06 | 3.396e+06 at -0.01 | 2.50e+00 | 8.92e-02 | 3.442 |
| 2401 | 0.00625 | 5.4e-10, 1.6e-09 | L < 1e-3 at z=0.000, t=8.938260 | 8.93826 | 1.2e-06 | 23/25, 4.164e-07 | None | 9.999e-04 | 9.987e-04 | 3.393e+06 | 3.394e+06 at 0.01 | 4.41e-01 | 1.25e-02 | 3.442 |

First non-positive X / Y / L among evolved points: N=301: none; N=601: none; N=1201: none; N=2401: none

First time the maximum of K^2 = K_x^2+K_y^2+K_z^2 over evolved points exceeds a threshold, where, and the state there:

| N | threshold | t | z | X | Y | L | (K_x,K_y,K_z) | C_H there | max|C_H| | XY(z=0) | L(z=0) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 301 | 10 | 8.54561 | 0.000 | 2.339e-01 | 2.910e-01 | 6.808e-02 | (1.14e+00, 1.45e+00, -2.58e+00) | 1.3e-03 | 1.3e-03 | 6.808e-02 | 0.0681 |
| 301 | 100 | 8.72469 | 0.000 | 1.525e-01 | 2.082e-01 | 3.175e-02 | (3.60e+00, 4.56e+00, -8.15e+00) | 6.3e-03 | 6.3e-03 | 3.175e-02 | 0.0318 |
| 301 | 1000 | 8.82550 | 0.000 | 9.938e-02 | 1.490e-01 | 1.481e-02 | (1.14e+01, 1.44e+01, -2.58e+01) | 2.6e-02 | 3.0e-02 | 1.480e-02 | 0.0148 |
| 301 | 10000 | 8.88221 | 0.000 | 6.474e-02 | 1.066e-01 | 6.901e-03 | (3.60e+01, 4.56e+01, -8.14e+01) | 8.3e-02 | 1.3e-01 | 6.901e-03 | 0.0069 |
| 301 | 1e+06 | 8.93204 | -0.050 | 2.747e-02 | 5.459e-02 | 4.198e-02 | (3.58e+02, 4.59e+02, -8.14e+02) | 1.6e+00 | 1.1e+01 | 1.499e-03 | 0.0015 |
| 601 | 10 | 8.54503 | 0.000 | 2.342e-01 | 2.913e-01 | 6.821e-02 | (1.13e+00, 1.44e+00, -2.58e+00) | 5.5e-05 | 5.5e-05 | 6.821e-02 | 0.0682 |
| 601 | 100 | 8.72476 | -0.025 | 1.525e-01 | 2.082e-01 | 3.648e-02 | (3.60e+00, 4.56e+00, -8.16e+00) | 2.6e-04 | 2.7e-04 | 3.175e-02 | 0.0317 |
| 601 | 1000 | 8.82561 | 0.000 | 9.936e-02 | 1.489e-01 | 1.480e-02 | (1.13e+01, 1.44e+01, -2.58e+01) | -5.1e-04 | 2.0e-03 | 1.480e-02 | 0.0148 |
| 601 | 10000 | 8.88233 | 0.000 | 6.472e-02 | 1.066e-01 | 6.897e-03 | (3.57e+01, 4.58e+01, -8.15e+01) | 1.3e-02 | 1.3e-02 | 6.897e-03 | 0.0069 |
| 601 | 1e+06 | 8.93217 | 0.000 | 2.746e-02 | 5.458e-02 | 1.500e-03 | (3.58e+02, 4.50e+02, -8.19e+02) | -5.3e+00 | 5.3e+00 | 1.499e-03 | 0.0015 |
| 1201 | 10 | 8.54517 | 0.000 | 2.341e-01 | 2.912e-01 | 6.818e-02 | (1.13e+00, 1.45e+00, -2.58e+00) | -1.0e-05 | 1.1e-04 | 6.818e-02 | 0.0682 |
| 1201 | 100 | 8.72469 | 0.013 | 1.525e-01 | 2.082e-01 | 3.295e-02 | (3.60e+00, 4.55e+00, -8.15e+00) | 1.6e-05 | 1.9e-04 | 3.176e-02 | 0.0318 |
| 1201 | 1000 | 8.82556 | 0.000 | 9.939e-02 | 1.490e-01 | 1.481e-02 | (1.13e+01, 1.44e+01, -2.58e+01) | 8.8e-04 | 8.8e-04 | 1.480e-02 | 0.0148 |
| 1201 | 10000 | 8.88232 | 0.013 | 6.473e-02 | 1.066e-01 | 8.639e-03 | (3.57e+01, 4.57e+01, -8.15e+01) | -1.5e-03 | 5.8e-03 | 6.898e-03 | 0.0069 |
| 1201 | 1e+06 | 8.93219 | 0.013 | 2.745e-02 | 5.456e-02 | 4.036e-03 | (3.57e+02, 4.57e+02, -8.15e+02) | -2.1e-01 | 1.4e+00 | 1.498e-03 | 0.0015 |
| 2401 | 10 | 8.54503 | 0.006 | 2.342e-01 | 2.913e-01 | 6.845e-02 | (1.13e+00, 1.44e+00, -2.58e+00) | -9.7e-06 | 1.8e-04 | 6.821e-02 | 0.0682 |
| 2401 | 100 | 8.72460 | 0.000 | 1.526e-01 | 2.082e-01 | 3.178e-02 | (3.60e+00, 4.55e+00, -8.15e+00) | -5.4e-05 | 3.3e-04 | 3.178e-02 | 0.0318 |
| 2401 | 1000 | 8.82555 | 0.000 | 9.939e-02 | 1.490e-01 | 1.481e-02 | (1.13e+01, 1.44e+01, -2.58e+01) | -1.8e-04 | 5.0e-04 | 1.481e-02 | 0.0148 |
| 2401 | 10000 | 8.88231 | 0.000 | 6.473e-02 | 1.066e-01 | 6.900e-03 | (3.57e+01, 4.57e+01, -8.14e+01) | -1.6e-03 | 3.0e-03 | 6.899e-03 | 0.0069 |
| 2401 | 1e+06 | 8.93219 | -0.006 | 2.745e-02 | 5.456e-02 | 2.133e-03 | (3.57e+02, 4.57e+02, -8.15e+02) | -6.0e-02 | 8.2e-02 | 1.498e-03 | 0.0015 |

Approach to the centre singularity, sampled when L(z=0) first drops below a level (K^2 = K_x^2+K_y^2+K_z^2 at z=0; p = Theta/theta; Kasner prediction K_i/theta^2 = p_i(1-p_i)):

| N | L(0) level | t | K^2(z=0) | Kretschmann/8 at z=0 | max|Kretschmann| (evolved) | XY(0) | p = Theta/theta | sum p^2 | K/theta^2 | Kasner q = (a_x, a_y, 1-a_z) | sum q, sum q^2 | q(1-q) | S^2 K/theta^2 | t_sing estimate | rms C_H (int.) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 301 | 0.5 | 7.10168 | 1.1444e+00 | 1.1444e+00 | 9.155e+00 | 4.999e-01 | (0.537, -0.037, 0.500) | 0.5397 | (-0.4172, 0.3974, 0.0199) | (0.995, -0.069, 0.074) | 1.000, 1.000 | (0.005, -0.073, 0.068) | (-1.432, 1.364, 0.068) | 8.4618 | 1.2e-05 |
| 301 | 0.2 | 8.03448 | 4.5564e-01 | 4.5564e-01 | 3.645e+00 | 1.994e-01 | (0.289, 0.211, 0.500) | 0.3781 | (0.0076, 0.0534, -0.0609) | (0.765, 0.557, -0.322) | 1.000, 1.000 | (0.180, 0.247, -0.426) | (0.053, 0.373, -0.426) | 8.9526 | 4.9e-05 |
| 301 | 0.1 | 8.40903 | 3.1920e+00 | 3.1920e+00 | 2.554e+01 | 9.973e-02 | (0.281, 0.219, 0.500) | 0.3769 | (0.0259, 0.0356, -0.0615) | (0.745, 0.582, -0.327) | 1.000, 1.000 | (0.190, 0.243, -0.433) | (0.183, 0.251, -0.433) | 8.9552 | 1.9e-04 |
| 301 | 0.05 | 8.63114 | 2.5669e+01 | 2.5669e+01 | 2.054e+02 | 4.990e-02 | (0.280, 0.220, 0.500) | 0.3768 | (0.0272, 0.0344, -0.0615) | (0.744, 0.583, -0.327) | 1.000, 1.000 | (0.190, 0.243, -0.434) | (0.192, 0.242, -0.433) | 8.9552 | 7.3e-04 |
| 301 | 0.02 | 8.79274 | 4.0649e+02 | 4.0649e+02 | 3.252e+03 | 1.996e-02 | (0.281, 0.219, 0.500) | 0.3769 | (0.0271, 0.0345, -0.0615) | (0.745, 0.582, -0.327) | 1.000, 1.000 | (0.190, 0.243, -0.433) | (0.191, 0.243, -0.433) | 8.9552 | 4.2e-03 |
| 301 | 0.01 | 8.85877 | 3.2806e+03 | 3.2806e+03 | 2.624e+04 | 9.988e-03 | (0.281, 0.219, 0.500) | 0.3769 | (0.0270, 0.0347, -0.0615) | (0.745, 0.582, -0.327) | 1.000, 1.000 | (0.190, 0.243, -0.433) | (0.190, 0.244, -0.433) | 8.9551 | 1.5e-02 |
| 301 | 0.005 | 8.89797 | 2.6502e+04 | 2.6502e+04 | 2.121e+05 | 4.996e-03 | (0.281, 0.219, 0.500) | 0.3769 | (0.0271, 0.0347, -0.0614) | (0.745, 0.582, -0.327) | 1.000, 1.000 | (0.190, 0.243, -0.433) | (0.191, 0.244, -0.432) | 8.9551 | 5.4e-02 |
| 601 | 0.5 | 7.10373 | 1.1437e+00 | 1.1437e+00 | 9.150e+00 | 4.992e-01 | (0.536, -0.036, 0.500) | 0.5384 | (-0.4156, 0.3964, 0.0192) | (0.995, -0.067, 0.071) | 1.000, 1.000 | (0.005, -0.071, 0.066) | (-1.434, 1.367, 0.066) | 8.4652 | 3.0e-06 |
| 601 | 0.2 | 8.03347 | 4.5437e-01 | 4.5437e-01 | 3.635e+00 | 1.997e-01 | (0.289, 0.211, 0.500) | 0.3781 | (0.0075, 0.0535, -0.0609) | (0.766, 0.557, -0.322) | 1.000, 1.000 | (0.179, 0.247, -0.426) | (0.052, 0.374, -0.426) | 8.9526 | 6.0e-06 |
| 601 | 0.1 | 8.40830 | 3.1753e+00 | 3.1753e+00 | 2.540e+01 | 9.991e-02 | (0.281, 0.219, 0.500) | 0.3769 | (0.0259, 0.0356, -0.0616) | (0.745, 0.582, -0.327) | 1.000, 1.000 | (0.190, 0.243, -0.433) | (0.182, 0.251, -0.433) | 8.9552 | 1.2e-05 |
| 601 | 0.05 | 8.63067 | 2.5511e+01 | 2.5511e+01 | 2.041e+02 | 5.000e-02 | (0.280, 0.220, 0.500) | 0.3768 | (0.0273, 0.0343, -0.0616) | (0.744, 0.583, -0.327) | 1.000, 1.000 | (0.190, 0.243, -0.434) | (0.192, 0.242, -0.434) | 8.9553 | 3.1e-05 |
| 601 | 0.02 | 8.79264 | 4.0477e+02 | 4.0477e+02 | 3.238e+03 | 1.999e-02 | (0.281, 0.219, 0.500) | 0.3769 | (0.0271, 0.0344, -0.0616) | (0.745, 0.582, -0.327) | 1.000, 1.000 | (0.190, 0.243, -0.433) | (0.191, 0.243, -0.433) | 8.9553 | 1.9e-04 |
| 601 | 0.01 | 8.85880 | 3.2701e+03 | 3.2701e+03 | 2.616e+04 | 9.995e-03 | (0.281, 0.219, 0.500) | 0.3769 | (0.0270, 0.0346, -0.0616) | (0.745, 0.582, -0.327) | 1.000, 1.000 | (0.190, 0.243, -0.433) | (0.190, 0.243, -0.433) | 8.9553 | 7.4e-04 |
| 601 | 0.005 | 8.89804 | 2.6418e+04 | 2.6418e+04 | 2.114e+05 | 4.998e-03 | (0.281, 0.219, 0.500) | 0.3769 | (0.0269, 0.0347, -0.0615) | (0.745, 0.582, -0.327) | 1.000, 1.000 | (0.190, 0.243, -0.433) | (0.190, 0.244, -0.433) | 8.9553 | 5.8e-03 |
| 601 | 0.002 | 8.92660 | 4.2055e+05 | 4.2055e+05 | 3.364e+06 | 1.997e-03 | (0.281, 0.219, 0.500) | 0.3768 | (0.0269, 0.0347, -0.0616) | (0.745, 0.582, -0.326) | 1.001, 1.001 | (0.190, 0.243, -0.433) | (0.189, 0.244, -0.434) | 8.9553 | 2.0e-02 |
| 1201 | 0.5 | 7.10162 | 1.1445e+00 | 1.1445e+00 | 9.156e+00 | 4.999e-01 | (0.537, -0.037, 0.500) | 0.5398 | (-0.4173, 0.3974, 0.0199) | (0.995, -0.069, 0.074) | 1.000, 1.000 | (0.005, -0.073, 0.068) | (-1.432, 1.364, 0.068) | 8.4617 | 1.3e-06 |
| 1201 | 0.2 | 8.03234 | 4.5281e-01 | 4.5281e-01 | 3.622e+00 | 2.000e-01 | (0.290, 0.210, 0.500) | 0.3781 | (0.0074, 0.0536, -0.0609) | (0.766, 0.557, -0.322) | 1.000, 1.000 | (0.179, 0.247, -0.426) | (0.051, 0.375, -0.426) | 8.9526 | 3.3e-06 |
| 1201 | 0.1 | 8.40794 | 3.1671e+00 | 3.1671e+00 | 2.534e+01 | 9.999e-02 | (0.281, 0.219, 0.500) | 0.3769 | (0.0259, 0.0357, -0.0616) | (0.745, 0.582, -0.327) | 1.000, 1.000 | (0.190, 0.243, -0.433) | (0.182, 0.251, -0.433) | 8.9552 | 6.8e-06 |
| 1201 | 0.05 | 8.63075 | 2.5536e+01 | 2.5536e+01 | 2.043e+02 | 4.998e-02 | (0.280, 0.220, 0.500) | 0.3768 | (0.0272, 0.0343, -0.0616) | (0.744, 0.583, -0.327) | 1.000, 1.000 | (0.190, 0.243, -0.434) | (0.192, 0.242, -0.434) | 8.9553 | 1.5e-05 |
| 1201 | 0.02 | 8.79258 | 4.0417e+02 | 4.0417e+02 | 3.233e+03 | 2.000e-02 | (0.281, 0.219, 0.500) | 0.3769 | (0.0271, 0.0345, -0.0616) | (0.745, 0.582, -0.327) | 1.000, 1.000 | (0.190, 0.243, -0.433) | (0.191, 0.243, -0.433) | 8.9553 | 4.0e-05 |
| 1201 | 0.01 | 8.85879 | 3.2683e+03 | 3.2683e+03 | 2.615e+04 | 9.997e-03 | (0.281, 0.219, 0.500) | 0.3769 | (0.0270, 0.0345, -0.0616) | (0.745, 0.582, -0.327) | 1.000, 1.000 | (0.190, 0.243, -0.433) | (0.190, 0.243, -0.433) | 8.9553 | 1.1e-04 |
| 1201 | 0.005 | 8.89805 | 2.6429e+04 | 2.6429e+04 | 2.114e+05 | 4.998e-03 | (0.281, 0.219, 0.500) | 0.3769 | (0.0270, 0.0346, -0.0616) | (0.745, 0.582, -0.327) | 1.000, 1.000 | (0.190, 0.243, -0.433) | (0.190, 0.244, -0.433) | 8.9553 | 9.8e-04 |
| 1201 | 0.002 | 8.92659 | 4.1874e+05 | 4.1874e+05 | 3.352e+06 | 1.999e-03 | (0.281, 0.219, 0.500) | 0.3768 | (0.0270, 0.0347, -0.0615) | (0.745, 0.582, -0.326) | 1.001, 1.001 | (0.190, 0.243, -0.433) | (0.190, 0.244, -0.433) | 8.9553 | 1.8e-02 |
| 2401 | 0.5 | 7.10213 | 1.1438e+00 | 1.1438e+00 | 9.151e+00 | 4.998e-01 | (0.537, -0.037, 0.500) | 0.5394 | (-0.4168, 0.3971, 0.0197) | (0.995, -0.068, 0.073) | 1.000, 1.000 | (0.005, -0.073, 0.068) | (-1.432, 1.364, 0.068) | 8.4625 | 8.0e-07 |
| 2401 | 0.2 | 8.03240 | 4.5288e-01 | 4.5288e-01 | 3.623e+00 | 2.000e-01 | (0.290, 0.210, 0.500) | 0.3781 | (0.0074, 0.0536, -0.0609) | (0.766, 0.557, -0.322) | 1.000, 1.000 | (0.179, 0.247, -0.426) | (0.051, 0.375, -0.426) | 8.9526 | 1.8e-06 |
| 2401 | 0.1 | 8.40792 | 3.1668e+00 | 3.1668e+00 | 2.533e+01 | 1.000e-01 | (0.281, 0.219, 0.500) | 0.3769 | (0.0259, 0.0357, -0.0616) | (0.745, 0.582, -0.327) | 1.000, 1.000 | (0.190, 0.243, -0.433) | (0.182, 0.251, -0.433) | 8.9552 | 3.9e-06 |
| 2401 | 0.05 | 8.63071 | 2.5524e+01 | 2.5524e+01 | 2.042e+02 | 4.999e-02 | (0.280, 0.220, 0.500) | 0.3768 | (0.0272, 0.0343, -0.0616) | (0.744, 0.583, -0.327) | 1.000, 1.000 | (0.190, 0.243, -0.434) | (0.192, 0.242, -0.434) | 8.9553 | 9.1e-06 |
| 2401 | 0.02 | 8.79258 | 4.0419e+02 | 4.0419e+02 | 3.234e+03 | 1.999e-02 | (0.281, 0.219, 0.500) | 0.3769 | (0.0271, 0.0345, -0.0616) | (0.745, 0.582, -0.327) | 1.000, 1.000 | (0.190, 0.243, -0.433) | (0.191, 0.243, -0.433) | 8.9553 | 3.0e-05 |
| 2401 | 0.01 | 8.85878 | 3.2676e+03 | 3.2676e+03 | 2.614e+04 | 9.997e-03 | (0.281, 0.219, 0.500) | 0.3769 | (0.0270, 0.0345, -0.0616) | (0.745, 0.582, -0.327) | 1.000, 1.000 | (0.190, 0.243, -0.433) | (0.190, 0.243, -0.433) | 8.9553 | 7.7e-05 |
| 2401 | 0.005 | 8.89804 | 2.6421e+04 | 2.6421e+04 | 2.114e+05 | 4.999e-03 | (0.281, 0.219, 0.500) | 0.3769 | (0.0270, 0.0346, -0.0616) | (0.745, 0.582, -0.327) | 1.000, 1.000 | (0.190, 0.243, -0.433) | (0.190, 0.243, -0.433) | 8.9553 | 2.4e-04 |
| 2401 | 0.002 | 8.92658 | 4.1891e+05 | 4.1891e+05 | 3.351e+06 | 1.999e-03 | (0.281, 0.219, 0.500) | 0.3768 | (0.0270, 0.0346, -0.0616) | (0.745, 0.582, -0.326) | 1.001, 1.001 | (0.190, 0.243, -0.433) | (0.190, 0.244, -0.434) | 8.9553 | 1.5e-03 |

### A=0.3,aligned,exact-layer tol=1e-06

| N | h | initial max|C_H|, max|C_M| | stop reason | t_end | max|L(0)-XY(0)| | area law: rays arrived, max|XY_num - XY_pred| | predicted t(XY(0)=0) from ray s* | last: L(0) | XY(0) | K^2 at z=0 | max K^2 (int. region) at z | max|C_H| | rms C_H (int.) | max L |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 601 | 0.025 | 1.3e-07, 4.1e-07 | L < 1e-3 at z=6.425, t=8.926305 | 8.92631 | 5.2e-10 | 23/25, 6.522e-06 | None | 2.016e-03 | 2.016e-03 | 4.081e+05 | 4.081e+05 at 0.03 | 4.28e+12 | 1.63e-02 | 3.304 |
| 1201 | 0.0125 | 8.2e-09, 2.6e-08 | L < 1e-3 at z=-6.438, t=8.906157 | 8.90616 | 1.3e-10 | 23/25, 1.595e-06 | None | 4.071e-03 | 4.071e-03 | 4.904e+04 | 4.904e+04 at 0.00 | 6.97e+16 | 3.79e-04 | 3.123 |

First non-positive X / Y / L among evolved points: N=601: {'X': {'t': 8.89875354742946, 'z': -6.45}, 'Y': {'t': 8.89875354742946, 'z': -6.45}, 'L': {'t': 8.926305080491725, 'z': 6.425000000000001}}; N=1201: {'X': {'t': 8.898732033364995, 'z': -6.45}, 'Y': {'t': 8.898732033364995, 'z': -6.45}, 'L': {'t': 8.906157331242193, 'z': -6.4375}}

First time the maximum of K^2 = K_x^2+K_y^2+K_z^2 over evolved points exceeds a threshold, where, and the state there:

| N | threshold | t | z | X | Y | L | (K_x,K_y,K_z) | C_H there | max|C_H| | XY(z=0) | L(z=0) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 601 | 10 | 8.54494 | 0.000 | 2.342e-01 | 2.912e-01 | 6.821e-02 | (1.13e+00, 1.44e+00, -2.58e+00) | 7.9e-05 | 7.9e-05 | 6.821e-02 | 0.0682 |
| 601 | 100 | 8.72467 | 0.000 | 1.525e-01 | 2.081e-01 | 3.175e-02 | (3.60e+00, 4.55e+00, -8.16e+00) | 3.8e-04 | 3.8e-04 | 3.175e-02 | 0.0317 |
| 601 | 1000 | 8.82551 | 0.000 | 9.939e-02 | 1.489e-01 | 1.480e-02 | (1.13e+01, 1.44e+01, -2.58e+01) | 1.8e-03 | 1.8e-03 | 1.480e-02 | 0.0148 |
| 601 | 10000 | 8.88224 | 0.000 | 6.474e-02 | 1.065e-01 | 6.897e-03 | (3.58e+01, 4.57e+01, -8.15e+01) | 8.2e-03 | 1.4e-02 | 6.897e-03 | 0.0069 |
| 601 | 1e+06 | 8.90914 | 6.425 | 1.937e-04 | 1.935e-04 | 1.000e+00 | (-7.41e+02, -7.39e+02, 1.97e+01) | -7.3e+02 | 7.3e+02 | 3.745e-03 | 0.0037 |
| 1201 | 10 | 8.54508 | 0.000 | 2.342e-01 | 2.912e-01 | 6.818e-02 | (1.13e+00, 1.45e+00, -2.58e+00) | 4.5e-06 | 3.7e-05 | 6.818e-02 | 0.0682 |
| 1201 | 100 | 8.72459 | 0.000 | 1.526e-01 | 2.082e-01 | 3.176e-02 | (3.60e+00, 4.55e+00, -8.15e+00) | 2.7e-05 | 6.1e-05 | 3.176e-02 | 0.0318 |
| 1201 | 1000 | 8.82547 | 0.000 | 9.942e-02 | 1.489e-01 | 1.481e-02 | (1.13e+01, 1.44e+01, -2.58e+01) | 2.1e-05 | 2.7e-04 | 1.481e-02 | 0.0148 |
| 1201 | 10000 | 8.88225 | 0.000 | 6.474e-02 | 1.065e-01 | 6.896e-03 | (3.58e+01, 4.57e+01, -8.15e+01) | 2.7e-04 | 4.5e-03 | 6.896e-03 | 0.0069 |
| 1201 | 1e+06 | 8.89785 | 6.438 | 6.468e-05 | 6.467e-05 | 1.000e+00 | (-7.82e+02, -7.75e+02, -8.68e+00) | -7.8e+02 | 7.8e+02 | 5.011e-03 | 0.0050 |

Approach to the centre singularity, sampled when L(z=0) first drops below a level (K^2 = K_x^2+K_y^2+K_z^2 at z=0; p = Theta/theta; Kasner prediction K_i/theta^2 = p_i(1-p_i)):

| N | L(0) level | t | K^2(z=0) | Kretschmann/8 at z=0 | max|Kretschmann| (evolved) | XY(0) | p = Theta/theta | sum p^2 | K/theta^2 | Kasner q = (a_x, a_y, 1-a_z) | sum q, sum q^2 | q(1-q) | S^2 K/theta^2 | t_sing estimate | rms C_H (int.) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 601 | 0.5 | 7.10369 | 1.1439e+00 | 1.1439e+00 | 9.151e+00 | 4.992e-01 | (0.536, -0.036, 0.500) | 0.5383 | (-0.4155, 0.3964, 0.0192) | (0.995, -0.066, 0.071) | 1.000, 1.000 | (0.005, -0.071, 0.066) | (-1.434, 1.368, 0.066) | 8.4652 | 9.8e-07 |
| 601 | 0.2 | 8.03339 | 4.5437e-01 | 4.5437e-01 | 3.635e+00 | 1.997e-01 | (0.289, 0.211, 0.500) | 0.3781 | (0.0075, 0.0535, -0.0609) | (0.766, 0.557, -0.322) | 1.000, 1.000 | (0.179, 0.247, -0.426) | (0.052, 0.374, -0.426) | 8.9525 | 5.5e-06 |
| 601 | 0.1 | 8.40822 | 3.1756e+00 | 3.1756e+00 | 2.540e+01 | 9.990e-02 | (0.281, 0.219, 0.500) | 0.3769 | (0.0259, 0.0356, -0.0616) | (0.744, 0.582, -0.327) | 1.000, 1.000 | (0.190, 0.243, -0.433) | (0.183, 0.251, -0.433) | 8.9552 | 1.5e-05 |
| 601 | 0.05 | 8.63058 | 2.5511e+01 | 2.5511e+01 | 2.041e+02 | 5.000e-02 | (0.280, 0.220, 0.500) | 0.3768 | (0.0272, 0.0343, -0.0616) | (0.744, 0.583, -0.327) | 1.000, 1.000 | (0.191, 0.243, -0.434) | (0.192, 0.242, -0.434) | 8.9552 | 4.7e-05 |
| 601 | 0.02 | 8.79255 | 4.0474e+02 | 4.0474e+02 | 3.238e+03 | 1.999e-02 | (0.281, 0.219, 0.500) | 0.3769 | (0.0271, 0.0344, -0.0616) | (0.745, 0.582, -0.327) | 1.000, 1.000 | (0.190, 0.243, -0.433) | (0.191, 0.243, -0.433) | 8.9552 | 2.5e-04 |
| 601 | 0.01 | 8.85870 | 3.2690e+03 | 3.2690e+03 | 2.615e+04 | 9.996e-03 | (0.281, 0.219, 0.500) | 0.3769 | (0.0270, 0.0345, -0.0615) | (0.745, 0.582, -0.327) | 1.000, 1.000 | (0.190, 0.243, -0.433) | (0.190, 0.243, -0.433) | 8.9552 | 9.1e-04 |
| 601 | 0.005 | 8.89795 | 2.6412e+04 | 2.6412e+04 | 2.113e+05 | 4.999e-03 | (0.281, 0.219, 0.500) | 0.3769 | (0.0270, 0.0346, -0.0615) | (0.745, 0.582, -0.327) | 1.000, 1.000 | (0.190, 0.243, -0.433) | (0.190, 0.243, -0.433) | 8.9552 | 3.2e-03 |
| 1201 | 0.5 | 7.10158 | 1.1444e+00 | 1.1444e+00 | 9.155e+00 | 4.999e-01 | (0.537, -0.037, 0.500) | 0.5397 | (-0.4172, 0.3973, 0.0198) | (0.995, -0.068, 0.074) | 1.000, 1.000 | (0.005, -0.073, 0.068) | (-1.432, 1.364, 0.068) | 8.4618 | 1.1e-07 |
| 1201 | 0.2 | 8.03226 | 4.5283e-01 | 4.5283e-01 | 3.623e+00 | 2.000e-01 | (0.290, 0.210, 0.500) | 0.3781 | (0.0074, 0.0536, -0.0609) | (0.766, 0.557, -0.322) | 1.000, 1.000 | (0.179, 0.247, -0.426) | (0.051, 0.375, -0.426) | 8.9525 | 3.0e-07 |
| 1201 | 0.1 | 8.40786 | 3.1673e+00 | 3.1673e+00 | 2.534e+01 | 9.999e-02 | (0.281, 0.219, 0.500) | 0.3769 | (0.0259, 0.0356, -0.0616) | (0.744, 0.582, -0.327) | 1.000, 1.000 | (0.190, 0.243, -0.433) | (0.182, 0.251, -0.433) | 8.9552 | 7.8e-07 |
| 1201 | 0.05 | 8.63065 | 2.5535e+01 | 2.5535e+01 | 2.043e+02 | 4.998e-02 | (0.280, 0.220, 0.500) | 0.3768 | (0.0272, 0.0343, -0.0616) | (0.744, 0.583, -0.327) | 1.000, 1.000 | (0.191, 0.243, -0.434) | (0.192, 0.242, -0.434) | 8.9552 | 2.4e-06 |
| 1201 | 0.02 | 8.79249 | 4.0411e+02 | 4.0411e+02 | 3.233e+03 | 2.000e-02 | (0.281, 0.219, 0.500) | 0.3769 | (0.0271, 0.0344, -0.0616) | (0.745, 0.582, -0.327) | 1.000, 1.000 | (0.190, 0.243, -0.433) | (0.191, 0.243, -0.433) | 8.9552 | 1.4e-05 |
| 1201 | 0.01 | 8.85870 | 3.2673e+03 | 3.2673e+03 | 2.614e+04 | 9.997e-03 | (0.281, 0.219, 0.500) | 0.3769 | (0.0270, 0.0345, -0.0616) | (0.745, 0.582, -0.327) | 1.000, 1.000 | (0.190, 0.243, -0.433) | (0.190, 0.243, -0.433) | 8.9552 | 5.6e-05 |

### A=0.3,aligned,exact-layer tol=1e-09

| N | h | initial max|C_H|, max|C_M| | stop reason | t_end | max|L(0)-XY(0)| | area law: rays arrived, max|XY_num - XY_pred| | predicted t(XY(0)=0) from ray s* | last: L(0) | XY(0) | K^2 at z=0 | max K^2 (int. region) at z | max|C_H| | rms C_H (int.) | max L |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1201 | 0.0125 | 8.2e-09, 2.6e-08 | max|U| > 1e6 at t=8.47365 | 8.47365 | 9.4e-12 | 22/25, 1.593e-06 | None | 8.437e-02 | 8.437e-02 | 5.277e+00 | 5.277e+00 at 0.00 | 1.80e+12 | 9.61e-07 | 28.798 |

First non-positive X / Y / L among evolved points: N=1201: {'X': {'t': 8.461036658504364, 'z': -6.875}, 'Y': {'t': 8.461036658504364, 'z': -6.875}}

First time the maximum of K^2 = K_x^2+K_y^2+K_z^2 over evolved points exceeds a threshold, where, and the state there:

| N | threshold | t | z | X | Y | L | (K_x,K_y,K_z) | C_H there | max|C_H| | XY(z=0) | L(z=0) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1201 | 10 | 8.45967 | 6.875 | 1.370e-04 | 1.370e-04 | 1.000e+00 | (-2.70e+00, -2.70e+00, -3.75e-01) | -2.9e+00 | 2.9e+00 | 8.763e-02 | 0.0876 |
| 1201 | 100 | 8.46022 | 6.875 | 7.868e-05 | 7.868e-05 | 1.000e+00 | (-2.45e+01, -2.45e+01, -1.87e+00) | -2.5e+01 | 2.5e+01 | 8.750e-02 | 0.0875 |
| 1201 | 1000 | 8.46022 | 6.875 | 7.868e-05 | 7.868e-05 | 1.000e+00 | (-2.45e+01, -2.45e+01, -1.87e+00) | -2.5e+01 | 2.5e+01 | 8.750e-02 | 0.0875 |
| 1201 | 10000 | 8.46049 | 6.875 | 4.953e-05 | 4.953e-05 | 1.000e+00 | (-1.54e+02, -1.54e+02, -7.22e+00) | -1.6e+02 | 1.6e+02 | 8.744e-02 | 0.0874 |
| 1201 | 1e+06 | 8.46076 | 6.875 | 2.040e-05 | 2.040e-05 | 1.000e+00 | (-5.09e+03, -5.09e+03, -9.59e+01) | -5.1e+03 | 5.1e+03 | 8.737e-02 | 0.0874 |

Approach to the centre singularity, sampled when L(z=0) first drops below a level (K^2 = K_x^2+K_y^2+K_z^2 at z=0; p = Theta/theta; Kasner prediction K_i/theta^2 = p_i(1-p_i)):

| N | L(0) level | t | K^2(z=0) | Kretschmann/8 at z=0 | max|Kretschmann| (evolved) | XY(0) | p = Theta/theta | sum p^2 | K/theta^2 | Kasner q = (a_x, a_y, 1-a_z) | sum q, sum q^2 | q(1-q) | S^2 K/theta^2 | t_sing estimate | rms C_H (int.) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1201 | 0.5 | 7.10158 | 1.1444e+00 | 1.1444e+00 | 9.155e+00 | 4.999e-01 | (0.537, -0.037, 0.500) | 0.5397 | (-0.4172, 0.3973, 0.0198) | (0.995, -0.068, 0.074) | 1.000, 1.000 | (0.005, -0.073, 0.068) | (-1.432, 1.364, 0.068) | 8.4618 | 1.0e-07 |
| 1201 | 0.2 | 8.03226 | 4.5283e-01 | 4.5283e-01 | 3.623e+00 | 2.000e-01 | (0.290, 0.210, 0.500) | 0.3781 | (0.0074, 0.0536, -0.0609) | (0.766, 0.557, -0.322) | 1.000, 1.000 | (0.179, 0.247, -0.426) | (0.051, 0.375, -0.426) | 8.9525 | 2.8e-07 |
| 1201 | 0.1 | 8.40785 | 3.1673e+00 | 3.1673e+00 | 2.534e+01 | 9.999e-02 | (0.281, 0.219, 0.500) | 0.3769 | (0.0259, 0.0356, -0.0616) | (0.744, 0.582, -0.327) | 1.000, 1.000 | (0.190, 0.243, -0.433) | (0.182, 0.251, -0.433) | 8.9552 | 7.3e-07 |

### A=0.3,opposite,exact-layer tol=0.0001

| N | h | initial max|C_H|, max|C_M| | stop reason | t_end | max|L(0)-XY(0)| | area law: rays arrived, max|XY_num - XY_pred| | predicted t(XY(0)=0) from ray s* | last: L(0) | XY(0) | K^2 at z=0 | max K^2 (int. region) at z | max|C_H| | rms C_H (int.) | max L |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 301 | 0.05 | 2.1e-06, 6.5e-06 | L < 1e-3 at z=1.000, t=9.143022 | 9.14302 | 6.9e+00 | 23/25, 5.590e-05 | None | 6.881e+00 | 5.443e-03 | 1.882e+04 | 2.571e+23 at 1.00 | 4.34e+11 | 4.30e+10 | 1804.248 |
| 601 | 0.025 | 1.3e-07, 4.1e-07 | L < 1e-3 at z=0.700, t=9.142819 | 9.14282 | 6.9e+00 | 23/25, 1.292e-05 | None | 6.874e+00 | 5.468e-03 | 1.856e+04 | 1.007e+25 at -1.02 | 2.74e+12 | 2.63e+11 | 50660333935.192 |
| 1201 | 0.0125 | 8.2e-09, 2.6e-08 | L < 1e-3 at z=0.888, t=9.136849 | 9.13685 | 6.7e+00 | 23/25, 3.157e-06 | None | 6.669e+00 | 6.167e-03 | 1.293e+04 | 4.367e+23 at 0.84 | 5.68e+11 | 2.86e+10 | 7074.707 |
| 2401 | 0.00625 | 5.4e-10, 1.6e-09 | max|U| > 1e6 at t=9.13534 | 9.13534 | 6.6e+00 | 23/25, 7.986e-07 | None | 6.621e+00 | 6.348e-03 | 1.186e+04 | 8.409e+22 at -0.87 | 3.10e+10 | 1.49e+09 | 8.095 |

First non-positive X / Y / L among evolved points: N=301: {'X': {'t': 9.143022493314445, 'z': -0.6999999999999993}, 'Y': {'t': 9.143022493314445, 'z': 0.7000000000000011}, 'L': {'t': 9.143022493314445, 'z': 1.0}}; N=601: {'X': {'t': 9.13699072709263, 'z': -0.875}, 'Y': {'t': 9.13699072709263, 'z': 0.875}, 'L': {'t': 9.142819197338085, 'z': 0.7000000000000011}}; N=1201: {'X': {'t': 9.136849298770592, 'z': -0.8374999999999995}, 'Y': {'t': 9.136849298770592, 'z': 0.8375000000000004}, 'L': {'t': 9.136849298770592, 'z': 0.8875000000000011}}; N=2401: none

First time the maximum of K^2 = K_x^2+K_y^2+K_z^2 over evolved points exceeds a threshold, where, and the state there:

| N | threshold | t | z | X | Y | L | (K_x,K_y,K_z) | C_H there | max|C_H| | XY(z=0) | L(z=0) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 301 | 10 | 8.69833 | -2.800 | 1.231e-01 | 7.018e-01 | 9.774e-01 | (-1.75e+00, 2.52e+00, -7.72e-01) | -3.8e-05 | 3.9e-04 | 8.793e-02 | 3.3405 |
| 301 | 100 | 8.90966 | -0.850 | 1.864e-01 | 1.625e-01 | 7.764e-01 | (5.09e+00, 3.22e+00, -8.31e+00) | 7.3e-04 | 1.0e-03 | 4.290e-02 | 4.0638 |
| 301 | 1000 | 9.01369 | -0.850 | 1.329e-01 | 1.008e-01 | 9.300e-01 | (1.69e+01, 1.18e+01, -2.86e+01) | 1.7e-03 | 2.4e-03 | 2.411e-02 | 4.7211 |
| 301 | 10000 | 9.07264 | -0.850 | 9.230e-02 | 6.041e-02 | 1.143e+00 | (6.31e+01, 4.48e+01, -1.08e+02) | 7.9e-03 | 8.8e-03 | 1.480e-02 | 5.3473 |
| 301 | 1e+06 | 9.11966 | 0.850 | 2.073e-02 | 4.304e-02 | 1.776e+00 | (7.23e+02, 1.01e+03, -1.73e+03) | 1.3e+00 | 1.3e+00 | 8.289e-03 | 6.1904 |
| 601 | 10 | 8.69833 | 2.825 | 7.031e-01 | 1.235e-01 | 9.760e-01 | (2.51e+00, -1.81e+00, -6.93e-01) | -5.4e-06 | 8.5e-05 | 8.793e-02 | 3.3407 |
| 601 | 100 | 8.90938 | -0.850 | 1.865e-01 | 1.626e-01 | 7.762e-01 | (5.07e+00, 3.21e+00, -8.29e+00) | 1.4e-04 | 2.2e-04 | 4.296e-02 | 4.0627 |
| 601 | 1000 | 9.00779 | 0.850 | 1.045e-01 | 1.364e-01 | 9.167e-01 | (1.07e+01, 1.54e+01, -2.61e+01) | 4.1e-04 | 4.5e-04 | 2.510e-02 | 4.6728 |
| 601 | 10000 | 9.06658 | 0.850 | 6.488e-02 | 9.711e-02 | 1.110e+00 | (3.72e+01, 5.25e+01, -8.97e+01) | 1.4e-03 | 1.5e-03 | 1.570e-02 | 5.2677 |
| 601 | 1e+06 | 9.11361 | 0.875 | 2.664e-02 | 5.161e-02 | 1.595e+00 | (3.74e+02, 5.26e+02, -8.99e+02) | 2.4e-02 | 2.4e-02 | 9.073e-03 | 6.0517 |
| 1201 | 10 | 8.69788 | 2.812 | 7.027e-01 | 1.234e-01 | 9.766e-01 | (2.51e+00, -1.78e+00, -7.30e-01) | -2.4e-06 | 1.8e-04 | 8.803e-02 | 3.3396 |
| 1201 | 100 | 8.90904 | 0.838 | 1.627e-01 | 1.868e-01 | 7.792e-01 | (3.21e+00, 5.05e+00, -8.26e+00) | 6.8e-05 | 4.6e-04 | 4.302e-02 | 4.0611 |
| 1201 | 1000 | 9.00761 | 0.850 | 1.046e-01 | 1.365e-01 | 9.164e-01 | (1.06e+01, 1.53e+01, -2.60e+01) | 2.1e-04 | 8.8e-04 | 2.513e-02 | 4.6715 |
| 1201 | 10000 | 9.06351 | 0.863 | 6.710e-02 | 9.948e-02 | 1.092e+00 | (3.40e+01, 4.81e+01, -8.22e+01) | 6.8e-04 | 1.5e-03 | 1.617e-02 | 5.2290 |
| 1201 | 1e+06 | 9.11348 | -0.862 | 5.174e-02 | 2.678e-02 | 1.594e+00 | (5.19e+02, 3.69e+02, -8.89e+02) | 7.7e-03 | 7.9e-03 | 9.091e-03 | 6.0487 |
| 2401 | 10 | 8.69663 | 2.819 | 7.033e-01 | 1.238e-01 | 9.763e-01 | (2.50e+00, -1.80e+00, -7.04e-01) | -1.5e-06 | 3.0e-04 | 8.832e-02 | 3.3365 |
| 2401 | 100 | 8.90768 | -0.837 | 1.874e-01 | 1.635e-01 | 7.780e-01 | (4.99e+00, 3.17e+00, -8.17e+00) | 4.3e-05 | 7.6e-04 | 4.329e-02 | 4.0546 |
| 2401 | 1000 | 9.00755 | -0.850 | 1.365e-01 | 1.047e-01 | 9.162e-01 | (1.53e+01, 1.06e+01, -2.60e+01) | 1.3e-04 | 1.5e-03 | 2.514e-02 | 4.6709 |
| 2401 | 10000 | 9.06346 | 0.856 | 6.713e-02 | 9.951e-02 | 1.093e+00 | (3.40e+01, 4.81e+01, -8.21e+01) | 4.3e-04 | 2.5e-03 | 1.617e-02 | 5.2284 |
| 2401 | 1e+06 | 9.11343 | -0.862 | 5.181e-02 | 2.683e-02 | 1.592e+00 | (5.17e+02, 3.68e+02, -8.84e+02) | 4.5e-03 | 4.6e-03 | 9.098e-03 | 6.0476 |

Approach to the centre singularity, sampled when L(z=0) first drops below a level (K^2 = K_x^2+K_y^2+K_z^2 at z=0; p = Theta/theta; Kasner prediction K_i/theta^2 = p_i(1-p_i)):

| N | L(0) level | t | K^2(z=0) | Kretschmann/8 at z=0 | max|Kretschmann| (evolved) | XY(0) | p = Theta/theta | sum p^2 | K/theta^2 | Kasner q = (a_x, a_y, 1-a_z) | sum q, sum q^2 | q(1-q) | S^2 K/theta^2 | t_sing estimate | rms C_H (int.) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|

Runtime: 897.1 s.

---

## Interpretation (written by hand after the final run; the script regenerates everything above this line)

**Step 0.** In geodesic, synchronous, comoving gauge the vacuum equations close on (X, Y, L): three evolution
equations plus two constraints, and no other structure enters. K_i = -X_tt/X etc. equal the frame components R^i_{tit}, and
trace K = R_tt = 0. L_tt has no L_zz term: the longitudinal stretch is a zero-speed mode driven only by
X_zz/(LX) + Y_zz/(LY). This is the weakly hyperbolic structure.

**Step 1.** The exact Rosen wave satisfies all five equations symbolically. Caustic positions:
u_c = 319.65 (A=0.05), 80.28 (0.1), 20.43 (0.2), 9.336 (0.3), 3.617 (0.5). Behind the pulse spacetime is exactly flat
but X = Y = F -> 0.

**Step 2.** The scheme converges at clean 4th order (orders 3.95 to 4.00 for A = 0.05 and 0.2 up to t = 8; the constraints also converge at
4th order). Exception: A = 0.5 on the small domain [-2, 2] needed to stay clear of its caustic. There the pulse
straddles the boundary, and the exact Dirichlet data injected at the intermediate RK stages cause the known
boundary order reduction, so convergence drops to about 1st/2nd order at an absolute error level of 1e-8 to 1e-9.
This is a boundary-treatment artefact, not an instability.

*Noise test.* No exponential high-frequency instability was found up to t = 8 at any resolution (no dissipation
used). Weak hyperbolicity is clearly visible and quantified:
* Noise only in L_t on a flat background: the L-infinity change of L stays at delta*t (8e-10, the same for every N). The energy-type norm
  (which contains L_z) grows exactly linearly in t (fitted exponent 1.00), with growth factor 107, 219, 456, 878 for
  N = 201, 401, 801, 1601. That is ~k*t, the Jordan-block signature, doubling with every doubling of resolution.
  This perturbation is constraint-satisfying (dC_H = 0). It is the exact flat solution L = 1 + c(z) t: lattice
  particles with random longitudinal velocities. So the "weakly hyperbolic mode" is physical relative motion of the
  particles (it ends in shell crossing), not a numerical artefact.
* On the A=0.2 wave the same mode grows by 137, 246, 599, 1426. Away from the left edge (z > -3) the growth is 117, 192, 405, 865 (still
  ~k t). Near the left edge the lattice approaches its caustic (F ~ 0.1 at t = 8), and the growth is amplified there.
* With noise in all fields, the energy norm grows by a factor of 17 to 18 on the flat background (linear in t, N-independent) and by 90 to 140
  on the wave background, with no systematic N trend. The exponential-fit "rates" are N-independent (0.2 to 0.45), i.e.
  polynomial growth plus geometric focusing, not an ill-posed exponential mode.

**Step 3.** The run is 4th-order accurate right up to the caustic (max error 4.5e-5 at t_pred - 0.1 with N = 1601, where the
first particle has X = 4.9e-3). At that point the lattice's tidal field is ~0: |K| at the smallest-X point is 0.36, 1.8e-2, 1.1e-3 for
N = 401, 801, 1601, converging to 0, while X -> 0. The code cannot go through the caustic. It blows up (|U| > 1e6) at
t = 10.449 / 10.437 / 10.441, i.e. 0.006 to 0.02 after the predicted 10.4307, as soon as the first grid point reaches
X ~ 1e-4. The same happens when the first particle to focus is 2 units inside the domain next to an exact
Dirichlet layer (blow-up at 12.436 to 12.448 vs predicted 12.4307), and for A=0.5. Mechanism: the equations contain
terms like X_t Y_t / Y and X_z Y_z / (L^2 Y) whose 1/F singularities cancel only for the exact solution. Any perturbation
that depends on v = t + z obeys d_u(d_v dY) = -(F'/2F) d_v dY, which gives d_v dY ~ F^(-1/2) at the focal plane. So the
blow-up in comoving gauge is generic, which echoes Khan-Penrose: a counter-moving perturbation turns the
focal plane into a singularity. The comoving description simply ends at the caustic.

**Step 4.** The silent (local) rule fails completely. Started at t = 1.5 it predicts max|E| = 0.012 against a true peak of 0.40 (relative
error 1.0). Started at t = 2.5 it develops a spurious finite-time collapse at t = 6.04. Started at t = 3.5 the error is 0.36 within the
pulse, then diverges. The silent E-equation residual along the true solution is 0.82, as large as dE/dt itself (0.80),
so the dropped curl-H term is the whole wave. The theta and sigma equations with the TRUE E reproduce the lattice to 7e-7
(they are geodesic deviation). The relative acceleration of neighbours (theta, sigma) is fixed by E, but E itself is
not fixed locally: its evolution needs the neighbours (spatial derivatives / magnetic Weyl).

**Step 5.** For every run, the initial constraints are at truncation level (max|C_H| 5e-5 to 5e-10, converging at 4th order). Constraints
stay small and converge until the very end. The Szekeres area law XY = F(s_R)^2 + F(s_L)^2 - 1 along null rays traced
through the numerical L is reproduced to 4.5e-4, 2.5e-5, 8.8e-7, 1.5e-7 (A=0.1, h = 0.2 to 0.025) and 2.5e-5 to 4.2e-7 (A=0.3):
an independent, exact check of the interaction region.
* *Longitudinal dynamics switch on.* L stays 1 for single waves but departs from 1 as soon as the pulses overlap. For the
  aligned case L(t,0) = X(t,0) Y(t,0) exactly (identity verified to 1e-10). L(0) collapses with the area, and L grows
  to ~6 on either side (A=0.1) and ~3.4 (A=0.3).
* *Aligned polarisation: physical curvature singularity at the centre.* A=0.1: L(0) = XY(0) -> 1e-3 at t = 32.5936 (h = 0.05, 0.025), and
  K^2 at z=0 = Kretschmann/8 (an invariant there) grows as L^-3. The values are converged to 3 to 4 digits (e.g. 72.2 at L(0) = 0.002, for h = 0.1 to 0.025).
  The approach is exactly self-similar: p = (0.251, 0.249, 0.500). The tidal tensor at z=0 matches vacuum Kasner
  q = (0.669, 0.665, -0.333) with sum q = sum q^2 = 1.000 and S^2 K/theta^2 = q(1-q) to 3 digits. The estimated singular time is t_s ~ 32.744. A=0.3 gives
  the same picture with q = (0.745, 0.582, -0.327), t_s ~ 8.955, and K^2 up to 4.2e5 converged to 3 digits between h = 0.025 and 0.00625.
  The lattice reaches it with XYL ~ tau^(8/3) -> 0: the transverse directions follow the Kasner
  roots, while the longitudinal separation follows the *other* root (tau^(4/3) instead of tau^(-1/3)), forced by L = XY.
  So at the centre the lattice caustic (L -> 0) and the physical Kasner curvature singularity coincide. Confidence:
  high (convergence, invariant, exact area law, exact Kasner relations).
* *Opposite polarisation: the singularity appears first off-centre*, at z ~ +-0.83 (A=0.1, K^2 = 1e4 at t = 32.693 and
  1e6 at t = 32.743 for N = 1601 and 3201) and at z ~ +-0.85 (A=0.3, K^2 = 1e4 at t = 9.0635, 1e6 at t = 9.1134, converged between N = 1201 and 2401).
  There Kretschmann/8 = E^2 to 0.1% (checked at N = 601 and 1201), so the invariant blows up. Constraints stay small there (|C_H| ~ 5e-3 at K^2 = 1e6). X and Y both
  -> 0 while L grows (~1.6 to 5), and L(0) grows to ~6 instead of collapsing. Physical curvature singularity, high
  confidence up to K^2 ~ 1e6; beyond that, runs stop or blow up (unresolved).
* *Where the lattice merely hits a caustic first.* A=0.3 on the fixed domain: the single-wave caustic behind each incoming
  pulse reaches the boundary at t = 7.84 (predicted 6 + u_c - 7.5 = 7.836), with K ~ 0 there apart from numerical
  1/X pollution, before the centre collapses (XY(0) = 0.26 then). This is the inherent caustic of the Rosen lattice.
  A finite lattice with F = 1 ahead of each pulse always has particles behind each pulse that focus by t ~ 6 + u_c - |z|.
  With the exact-layer runs, tol = 1e-4 lets the centre be followed to the curvature singularity. With tol = 1e-6 and 1e-9 the evolved
  region contains near-focal particles of the incoming waves, which are hit by a 1e-6 / 1e-9 tail of the other pulse.
  Those runs stop there first, at z = +-6.44 (t = 8.898 to 8.926) and z = 6.875 (t = 8.46), with K_x = K_y ~ -800 to -5000 at X ~ 1e-4, i.e. a
  Khan-Penrose-like fold triggered by an exponentially small counter-moving wave; or the step-3 numerical blow-up; I cannot
  distinguish the two (low confidence). The centre quantities agree between tol = 1e-4 and 1e-6 to 3 to 4 digits, and
  |L(0) - XY(0)| = 1.2e-6 measures the tol = 1e-4 modelling error.
* *Artefact noted:* with tol = 1e-4, K near the moving edge of the exact layer (where X is small) grows ~1/h with
  resolution (e.g. K_x = 0.17 / 0.34 / 0.65 at t = 9.1 for the opposite case, N = 601 / 1201 / 2401). This is a non-convergent kink from the
  layer imposition. It is far from the singular points and does not affect the quantities quoted above.

**Caveats.** The scipy installation is broken here, so all ODEs were integrated with hand-written RK4 (F with du = 2.5e-4, error < 1e-12).
Step 4 uses z = 4 instead of z = 0, because the pulse sits at z = 0 at t = 0. No artificial dissipation was used anywhere. Noise growth was tested only up to t = 8.
The collision singularity analysis is restricted to the symmetry plane and the max-curvature point. The "Kretschmann/8 = K^2"
equality holds at z = 0 by symmetry (and was found numerically at the off-centre points). Elsewhere K^2 is only the electric part.
