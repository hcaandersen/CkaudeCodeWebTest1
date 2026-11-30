# Experiment 2: projective degree of mobility (jet method)

Script runtime: 360 s. Fixed float rank threshold: s < 1e-08 * s_max (never adjusted per case). Exact cross-check: Gaussian elimination over GF(536870909) in rational coordinates (cos theta etc.), at a nearby rational point where the user point is irrational.

r_N = rank of the projection of the solution space K_N (polynomial sigma of degree <= N, E = 0 through order N-1) onto 2-jets (150 coefficients). m = stabilised value.

| case | expected | r_N float (N=2..) | r_N GF(p) (N=2..) | m | worst gap s_nz/s_zero (float) | min s_nz/s_max | max s_zero/s_max |
|---|---|---|---|---|---|---|---|
| (i) Minkowski, Cartesian | 15 | [15, 15, 15, 15, 15, 15] | [15, 15, 15, 15, 15, 15] | 15 (exact 15) | 2.6e+14 | 1.3e-01 | 6.3e-16 |
| (ii) de Sitter, flat slicing, H=0.7 | 15 | [15, 15, 15, 15, 15, 15] | [15, 15, 15, 15, 15, 15] | 15 (exact 15) | 3.0e+13 | 1.5e-02 | 6.1e-16 |
| (iii) Schwarzschild M=1, (r,theta)=(5,1.1) | 1 | [7, 2, 1, 1, 1, 1] | [7, 2, 1, 1, 1, 1] | 1 (exact 1) | 3.1e+12 | 9.6e-04 | 4.5e-16 |
| (iv) Schwarzschild-de Sitter M=1, Lambda=0.02, (r,theta)=(5,1.1) | (1 presumably) | [7, 2, 1, 1, 1, 1] | [7, 2, 1, 1, 1, 1] | 1 (exact 1) | 4.1e+12 | 1.8e-03 | 4.4e-16 |
| (v-a) FLRW k=0, a=t^(2/3), t=1.3 | 2 | [7, 3, 2, 2, 2, 2] | [7, 3, 2, 2, 2, 2] | 2 (exact 2) | 4.0e+13 | 1.8e-02 | 4.7e-16 |
| (v-b) FLRW k=+1, a=t^(2/3), (t,chi,theta)=(1.3,0.9,1.1) | 2 | [7, 3, 2, 2, 2, 2] | [7, 3, 2, 2, 2, 2] | 2 (exact 2) | 6.3e+12 | 8.3e-03 | 1.3e-15 |
| (vi) vacuum pp-wave H=(x^2-y^2)(1+u/2) | >=2 | [7, 3, 2, 2, 2, 2] | [7, 3, 2, 2, 2, 2] | 2 (exact 2) | 6.7e+13 | 2.6e-02 | 4.4e-16 |
| (vii) Kerr M=1, a=0.6, BL, (r,theta)=(5,1.1) | (1 presumably) | [6, 2, 1, 1, 1, 1] | [6, 2, 1, 1, 1, 1] | 1 (exact 1) | 6.9e+12 | 1.1e-03 | 4.4e-16 |

Projection step (K_N -> 2-jets): singular values of the projected orthonormal kernel basis at N_max:

- (i) Minkowski, Cartesian: dim K = 15, projection singular values 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1
- (ii) de Sitter, flat slicing, H=0.7: dim K = 15, projection singular values 1, 0.803, 0.613, 0.613, 0.613, 0.471, 0.391, 0.391, 0.358, 0.358, 0.358, 0.331, 0.316, 0.316, 0.316
- (iii) Schwarzschild M=1, (r,theta)=(5,1.1): dim K = 1, projection singular values 0.995
- (iv) Schwarzschild-de Sitter M=1, Lambda=0.02, (r,theta)=(5,1.1): dim K = 1, projection singular values 0.996
- (v-a) FLRW k=0, a=t^(2/3), t=1.3: dim K = 2, projection singular values 1, 0.985
- (v-b) FLRW k=+1, a=t^(2/3), (t,chi,theta)=(1.3,0.9,1.1): dim K = 2, projection singular values 0.908, 0.269
- (vi) vacuum pp-wave H=(x^2-y^2)(1+u/2): dim K = 2, projection singular values 1, 0.975
- (vii) Kerr M=1, a=0.6, BL, (r,theta)=(5,1.1): dim K = 1, projection singular values 0.995

Taylor coefficients of Pi (max abs, by degree) used to judge scaling (L = 1 in all cases):

- (i) Minkowski, Cartesian: 0, 0, 0, 0, 0, 0, 0
- (ii) de Sitter, flat slicing, H=0.7: 1.2, 1.6, 1.2, 0.54, 0.19, 0.053, 0.012
- (iii) Schwarzschild M=1, (r,theta)=(5,1.1): 3, 2.4, 1.8, 1.6, 0.59, 0.46, 0.41
- (iv) Schwarzschild-de Sitter M=1, Lambda=0.02, (r,theta)=(5,1.1): 2.2, 1.8, 1.3, 1.2, 0.47, 0.46, 0.41
- (v-a) FLRW k=0, a=t^(2/3), t=1.3: 0.73, 0.47, 0.36, 0.28, 0.22, 0.17, 0.13
- (v-b) FLRW k=+1, a=t^(2/3), (t,chi,theta)=(1.3,0.9,1.1): 0.73, 1.3, 1, 1.3, 1.3, 1.5, 1.7
- (vi) vacuum pp-wave H=(x^2-y^2)(1+u/2): 0.8, 1.1, 0.5, 0, 0, 0, 0
- (vii) Kerr M=1, a=0.6, BL, (r,theta)=(5,1.1): 3.1, 2.5, 1.8, 1.7, 0.59, 0.46, 0.4

## m = 1 metric reconstruction (g^{bc} = sigma^{bc} |det sigma|, one constant fitted)

- (iii) Schwarzschild M=1, (r,theta)=(5,1.1): max relative deviation of nonzero components = 1.83e-14; largest spurious component / max|g^ab| = 7.35e-16
- (iv) Schwarzschild-de Sitter M=1, Lambda=0.02, (r,theta)=(5,1.1): max relative deviation of nonzero components = 3.86e-15; largest spurious component / max|g^ab| = 2.02e-16
- (vii) Kerr M=1, a=0.6, BL, (r,theta)=(5,1.1): max relative deviation of nonzero components = 1.94e-14; largest spurious component / max|g^ab| = 2.57e-16
  (Kerr Pi(x0) from series code vs independent sympy: max diff 4.4e-16)

## FLRW: is the jet solution space spanned by sigma_g = g^-1 |g|^(1/5) and sigma_A = |g|^(1/5) a^2 u u?

- (v-a) FLRW k=0, a=t^(2/3), t=1.3: |E s_g|/|s_g| = 6.1e-14, |E s_A|/|s_A| = 1.8e-14; principal angles between 2-jet projection of K and span = 3.7e-15, 1.7e-15
- (v-b) FLRW k=+1, a=t^(2/3), (t,chi,theta)=(1.3,0.9,1.1): |E s_g|/|s_g| = 1.3e-12, |E s_A|/|s_A| = 3.5e-12; principal angles between 2-jet projection of K and span = 5.4e-15, 4.2e-15

## Symbolic FLRW (general a(t), k; sympy)

- A^bc = a^2 u^b u^c satisfies nabla_a A^bc = delta_a^b mu^c + delta_a^c mu^b with mu = a adot u: **True**
- gbar = -dt^2/(1+kappa a^2)^2 + a^2/(1+kappa a^2) gamma_k is projectively equivalent to g: **True**, with psi = ['-kappa*a(t)*Derivative(a(t), t)/(kappa*a(t)**2 + 1)', '0', '0', '0']
- pressure of gbar isotropic: True
- gbar is again FLRW: proper time dtbar = dt/(1+kappa a^2), scale factor abar = a/sqrt(1+kappa a^2), same Hubble rate (dabar/dtbar)/abar = adot/a.

### g = dust + Lambda

- 8 pi rho_bar(abar) = `3*C*(-abar**2*kappa + 1)**(3/2)/abar**3 + Lambda + 3*k*kappa`
- 8 pi p_bar(abar) = `3*C*kappa*sqrt(-abar**2*kappa + 1)/abar - Lambda - 3*k*kappa`
- effective cosmological constant: Lambda_bar = Lambda + 3 k kappa
- matter part: 8 pi rho_m = `3*C*(-abar**2*kappa + 1)**(3/2)/abar**3`, 8 pi p_m = `3*C*kappa*sqrt(-abar**2*kappa + 1)/abar`
- w_m(abar) = `-abar**2*kappa/(abar**2*kappa - 1)`  (= `A_**2*kappa` in terms of a)
- matches predicted rho form: True

### g = radiation + Lambda

- 8 pi rho_bar(abar) = `3*C*(abar**2*kappa - 1)**2/abar**4 + Lambda + 3*k*kappa`
- 8 pi p_bar(abar) = `-3*C*kappa**2 + 2*C*kappa/abar**2 + C/abar**4 - Lambda - 3*k*kappa`
- effective cosmological constant: Lambda_bar = Lambda + 3 k kappa
- matter part: 8 pi rho_m = `3*C*(abar**2*kappa - 1)**2/abar**4`, 8 pi p_m = `-3*C*kappa**2 + 2*C*kappa/abar**2 + C/abar**4`
- w_m(abar) = `(-abar**2*kappa - 1/3)/(abar**2*kappa - 1)`  (= `4*A_**2*kappa/3 + 1/3` in terms of a)
- matches predicted rho form: True

