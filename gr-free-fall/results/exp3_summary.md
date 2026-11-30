# Experiment 3 - Jacobi curve, matrix Schwarzian, curvature from free-fall neighbours

Script: `experiments/exp3_jacobi_curve_schwarzian.py`. Full numbers: `results/exp3_results.json`. Signature (-,+,+,+), G=c=1, M=1. Neighbour data = ACTUAL neighbouring geodesics (12 per base geodesic), integrated in difference variables with the exact geodesic RHS; DOP853, rtol=1e-12.

## A. Schwarzschild, generic bound orbit (r0=10, theta0=1.2, local v=(0.08,0.15,0.36), E=0.9750)

- eps convergence (vs linearised Jacobi, B): eps=0.001: 2.1e-04, eps=0.0001: 2.1e-06, eps=1e-05: 2.1e-08, eps=1e-06: 2.6e-10  -> eps=1e-05 used.
- first conjugate point along this orbit: tau_c = 270.7431. Window tested: tau in [10, 260.7], FD step h=0.5, 13-point stencils.
- **A1**: S symmetric to 7.1e-08 (rel); dS/dtau vs (B^T B)^-1: max rel dev 1.5e-07; min eigenvalue of dS/dtau = 9.10e-07 > 0 (positive definite throughout).
- **A2**: spec Sch(S) vs spec K: max error 3.9e-06, median 8.1e-07 (relative to max|eig K| = 1.90e-03); |tr Sch| max 4.6e-06, median 8.3e-07. Matrix identity Sch(S) = B^T K B^-T holds to 3.2e-04 (rel. to |K|); the alternative B^-1 K B fails (6.6). Eigenvalues of Sch are real (imag parts 0e+00).
  - h=1.0: eig err max 3.8e-03, median 2.5e-07; trace max 1.1e-02.
  - h=0.25: eig err max 2.4e-05, median 4.3e-06; trace max 2.9e-05.
  - Bonus: tidal matrix from data alone, -A'' A^-1, vs exact K: 3.9e-06.
- **A3** (5 random symplectic M=exp(J H), |H|=0.6): spec Sch(S~) = spec Sch(S) to max 6.2e-05; Sch itself changes by O(1) (max rel 0.69). Conjugation identified: **Sch(S~) = N Sch(S) N^-1 with N = cS+d**, error <= 3.6e-04; other candidates (N^-1, N^T, N^-T) fail at O(0.1-1).
- **A4** circular orbits, first conjugate event (det B = 0):
  - r=7: tau_c = 43.982297  (pi/omega_phi = 43.982297, ratio 1.0000000006); null direction = out-of-plane (theta) velocity variation; phi advanced by 3.14159266; first zero of in-plane 2x2 block: tau = 232.7324 = 1.000000004 x (2 pi/omega_r).
  - r=10: tau_c = 83.118729  (pi/omega_phi = 83.118729, ratio 1.0000000011); null direction = out-of-plane (theta) velocity variation; phi advanced by 3.14159266; first zero of in-plane 2x2 block: tau = 262.8445 = 1.000000002 x (2 pi/omega_r).
  - r=20: tau_c = 259.062368  (pi/omega_phi = 259.062367, ratio 1.0000000027); null direction = out-of-plane (theta) velocity variation; phi advanced by 3.14159266; first zero of in-plane 2x2 block: tau = 619.2775 = 1.000000003 x (2 pi/omega_r).

## B. Perihelion precession from neighbour data (circular equatorial orbits)

Method: in-plane 2x2 blocks of A and B (8 time series over 6 radial periods) fitted by variable projection to J = Rot(Omega tau)[c0 + c1 tau + c cos(omega_r tau) + d sin(omega_r tau)] (generic form for a stationary orbit seen in a parallel-transported frame); omega_theta from B_33. eps_x = 1e-6 r, eps_v = 1e-6 sqrt(M/r). Delta phi = 2 pi (omega_phi/omega_r - 1).

| r/M | mode | omega_r/omega_phi (fit) | exact | Delta phi | exact | rel err | rel err using omega_theta (neighbour-only) | geodetic 2pi(1-Omega/omega_phi) rel err |
|---|---|---|---|---|---|---|---|---|
| 10 | nonlinear | 0.6324555320323 | 0.6324555320337 | 3.651402959 | 3.651402959 | 5.8e-12 | 1.0e-10 | 2.5e-12 |
| 20 | nonlinear | 0.8366600265070 | 0.8366600265341 | 1.22665753 | 1.22665753 | 2.0e-10 | 3.4e-10 | 9.4e-12 |
| 100 | nonlinear | 0.9695359713926 | 0.9695359714833 | 0.1974255134 | 0.1974255128 | 3.1e-09 | 4.3e-09 | 1.8e-11 |
| 1000 | nonlinear | 0.9969954864992 | 0.9969954864492 | 0.01893480496 | 0.01893480528 | -1.7e-08 | -1.9e-08 | 4.5e-10 |
| 3.75589e+07 | nonlinear | 0.9999999201486 | 0.9999999201254 | 5.017212014e-07 | 5.018667767e-07 | -2.9e-04 | -2.8e-04 | 1.7e-05 |
| 3.75589e+07 | jacobi | 0.9999999201245 | 0.9999999201254 | 5.018724284e-07 | 5.018667767e-07 | 1.1e-05 | 1.1e-05 | 8.7e-07 |

- Mercury (nonlinear): 42.9683 arcsec/century (neighbour-only via omega_theta: 42.9687); formula 2pi[(1-6M/p)^-1/2 - 1]: 42.9808.

- Mercury (jacobi): 42.9812 arcsec/century (neighbour-only via omega_theta: 42.9812); formula 2pi[(1-6M/p)^-1/2 - 1]: 42.9808.
- Floquet cross-check (monodromy of in-plane data over 3 periods of K): omega_r agrees with the fit to 1e-10, -1e-10, 2e-10, 1e-11, -2e-11, -1e-12.

## C. FLRW dust a=t^(2/3): trace Sch(S) vs R_ab u^a u^b

- comoving (initial peculiar 3-velocity [0.0, 0.0, 0.0]): tau in [1,5] from t0=1. h=0.05: trace rel err max 5.0e-06, median 6.1e-08; eigenvalues max 5.0e-06. h=0.02: trace max 1.4e-06, median 7.9e-07. (sympy R_uu vs 4 pi rho (2 gamma^2-1): 4e-16)
- peculiar_v0.3 (initial peculiar 3-velocity [0.3, 0.1, 0.0]): tau in [1,5] from t0=1. h=0.05: trace rel err max 4.8e-06, median 4.8e-08; eigenvalues max 4.7e-06. h=0.02: trace max 1.8e-06, median 7.6e-07. (sympy R_uu vs 4 pi rho (2 gamma^2-1): 4e-15)
- peculiar_v0.6 (initial peculiar 3-velocity [0.0, 0.5, 0.33]): tau in [1,5] from t0=1. h=0.05: trace rel err max 4.1e-06, median 3.2e-08; eigenvalues max 3.7e-06. h=0.02: trace max 1.8e-06, median 5.2e-07. (sympy R_uu vs 4 pi rho (2 gamma^2-1): 1e-14)

## D. Full Riemann tensor from tidal data at one event (r=8, theta=1.1)

- 10 observers (static + 9 boosted, speeds up to 0.57); K(u_k) = -A''(0) by a 13-point FD stencil on neighbour data (forward+backward in tau), error vs exact K <= 9.0e-10.
- Least squares for the 20 algebraic-curvature components: rel. residual 3.2e-10; Riemann vs exact 4.0e-09.
- |Ricci| / |Riemann| = 2.5e-09 (vacuum Einstein equations recovered from free-fall data).
- Kretschmann 1.8310546903e-04 vs 48M^2/r^6 = 1.8310546875e-04 (rel 1.6e-09).
- **Rank sequence** for n = 1,2,...: [6, 11, 15, 18, 20, 20, 20, 20, 20, 20] (same for 5 random orderings: [6, 11, 15, 18, 20, 20, 20, 20, 20, 20]). Matches min(6n - n(n-1)/2, 20): each pair of observers shares one datum, the sectional curvature of the timelike 2-plane span(u_i,u_j), K(u_i)(u_j,u_j) = K(u_j)(u_i,u_i). Minimum number of observers: **5** (solve with 5: Riemann rel err 4.3e-09, cond 213).

## Runtime

sympy_setup: 0.7 s, A: 9.5 s, B: 15.8 s, C: 0.5 s, D: 0.1 s, total: 27.5 s

## Plots
- exp3_A2_schwarzian_eigs.png, exp3_B_precession.png, exp3_D_rank_sequence.png

