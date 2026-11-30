"""Experiment 4: a lattice of freely falling particles in a plane gravitational wave.

Metric (comoving labels, proper time t of the geodesic, irrotational, synchronised lattice):
    ds^2 = -dt^2 + X(t,z)^2 dx^2 + Y(t,z)^2 dy^2 + L(t,z)^2 dz^2

Steps (see results/exp4_summary.md):
 0  symbolic vacuum equations (exp4_symbolic.py)
 1  exact Rosen plane wave, caustic position u_c
 2  method-of-lines evolution (4th-order FD, RK4), convergence, constraints, noise-growth test
 3  run into the lattice caustic
 4  'silent' local ODE truncation vs true tidal field
 5  head-on collision of two pulses

Only numpy / sympy / matplotlib are used (the scipy install in this environment is broken).
"""
import json
import os
import sys
import time

import numpy as np
import sympy as sp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, '..', 'results')
os.makedirs(RES, exist_ok=True)
sys.path.insert(0, HERE)
import exp4_symbolic as S  # noqa: E402

T0 = time.time()
OUT = {}
MD = []


def md(s=''):
    MD.append(s)
    print(s, flush=True)


# ----------------------------------------------------------------------------------------
# Step 0: symbolic equations -> numpy functions
# ----------------------------------------------------------------------------------------
sym = S.derive()
names = ['X', 'Y', 'L', 'Xt', 'Yt', 'Lt', 'Xz', 'Yz', 'Lz', 'Xzz', 'Yzz', 'Lzz', 'Xtz', 'Ytz', 'Ltz']
SY = {nm: sp.Symbol(nm) for nm in names + ['Xtt', 'Ytt', 'Ltt']}


def to_syms(expr):
    t, z = S.t, S.z
    rep = {}
    for f, nm in [(S.X, 'X'), (S.Y, 'Y'), (S.L, 'L')]:
        rep[sp.diff(f, t, 2)] = SY[nm + 'tt']
        rep[sp.diff(f, t, z)] = SY[nm + 'tz']
        rep[sp.diff(f, z, 2)] = SY[nm + 'zz']
        rep[sp.diff(f, t)] = SY[nm + 't']
        rep[sp.diff(f, z)] = SY[nm + 'z']
    e = expr.subs(rep)
    e = e.subs({S.X: SY['X'], S.Y: SY['Y'], S.L: SY['L']})
    assert not e.atoms(sp.Function), e
    return e


ev_X = to_syms(sym['evol'][sym['Xtt']])
ev_Y = to_syms(sym['evol'][sym['Ytt']])
ev_L = to_syms(sym['evol'][sym['Ltt']])
CH_e = to_syms(sym['CH'])
CM_e = to_syms(sym['CM'])
args = [SY[n] for n in names]
f_Xtt = sp.lambdify(args, ev_X, 'numpy')
f_Ytt = sp.lambdify(args, ev_Y, 'numpy')
f_Ltt = sp.lambdify(args, ev_L, 'numpy')
f_CH = sp.lambdify(args, CH_e, 'numpy')
f_CM = sp.lambdify(args, CM_e, 'numpy')
KRE_e = to_syms(sym['kretschmann'])
f_KRE = sp.lambdify(args + [SY['Xtt'], SY['Ytt'], SY['Ltt']], KRE_e, 'numpy')

md('# Experiment 4 - freely falling particle lattice in plane gravitational waves')
md()
md('Metric: ds^2 = -dt^2 + X(t,z)^2 dx^2 + Y(t,z)^2 dy^2 + L(t,z)^2 dz^2 '
   '(t = proper time of the particles, (x,y,z) = comoving labels).')
md()
md('Script: `experiments/exp4_trajectory_lattice_gw.py` (symbolic part: `experiments/exp4_symbolic.py`). '
   'Only numpy/sympy/matplotlib are used: the scipy installation in this environment is broken '
   '(`scipy.special` missing), sympy had to be pip-installed.')
md()
md('## Step 0 - vacuum Einstein equations (sympy)')
md()
md('Evolution equations (R_xx = R_yy = R_zz = 0 solved for second time derivatives):')
md()
md('```')
md('X_tt = ' + str(ev_X))
md('Y_tt = ' + str(ev_Y))
md('L_tt = ' + str(ev_L))
md('```')
md()
md('Constraints:')
md()
md('```')
md('C_H = G_tt = ' + str(sp.simplify(CH_e)))
md('C_M = G_tz = ' + str(sp.simplify(CM_e)))
md('```')
md()
md('Tidal frame components (computed from the Riemann tensor, R^i_{tit}, no sum): '
   + ', '.join('K_%s = %s' % (k, S.plain(v)) for k, v in sym['tidal'].items()))
md()
md('Symbolic checks (all must be 0): ' + ', '.join('%s: %s' % (k, v) for k, v in sym['checks'].items()))
md()
md('Hence K_x + K_y + K_z = R_tt, which vanishes in vacuum: the tidal tensor is trace-free. '
   'Structural remark: X_tt and Y_tt have wave principal parts X_zz/L^2, Y_zz/L^2, whereas L_tt '
   'contains no L_zz at all, only X_zz/(L X) + Y_zz/(L Y). The principal symbol of the second-order '
   'system u_tt = A u_zz has A = [[1/L^2,0,0],[0,1/L^2,0],[1/(LX),1/(LY),0]]: eigenvalues 1/L^2,1/L^2,0. '
   'The zero eigenvalue (zero-speed longitudinal mode) is what makes geodesic-slicing ADM only weakly '
   'hyperbolic in the first-order sense (L ~ c1 + c2 t mode, i.e. growth ~ k t in an H^1-type norm).')
md()
OUT['step0'] = dict(Xtt=str(ev_X), Ytt=str(ev_Y), Ltt=str(ev_L), CH=str(CH_e), CM=str(CM_e),
                    checks={k: str(v) for k, v in sym['checks'].items()})

# Kasner check of the silent E-equation (H = 0 exactly there, so it must hold)
tt = sp.symbols('t', positive=True)
p = sp.symbols('p1:4', real=True)
th_k = sum(pi for pi in p)/tt
sig_k = [(pi - sum(p)/3)/tt for pi in p]
E_k = [pi*(1 - pi)/tt**2 for pi in p]
sE = [sig_k[i]*E_k[i] for i in range(3)]
TF_sE = [sE[i] - sum(sE)/3 for i in range(3)]
res_k = [sp.diff(E_k[i], tt) - (-th_k*E_k[i] + 3*TF_sE[i]) for i in range(3)]
# impose Kasner relations p3 = 1-p1-p2, p1^2+p2^2+p3^2 = 1 numerically at a few points
kas_res = []
for p1v in [-0.2, -1/3, 0.1]:
    # solve p2 from sum p = 1, sum p^2 = 1
    s2 = sp.solve([sp.Symbol('a') + sp.Symbol('b') - (1 - p1v), p1v**2 + sp.Symbol('a')**2 + sp.Symbol('b')**2 - 1],
                  [sp.Symbol('a'), sp.Symbol('b')])[0]
    sub = {p[0]: p1v, p[1]: s2[0], p[2]: s2[1], tt: 1.7}
    kas_res.append(max(abs(float(r.subs(sub))) for r in res_k))
md('Sanity check of the silent E-equation on Kasner (exact vacuum solution with H_ab = 0): max residual '
   + ', '.join('%.1e' % r for r in kas_res) + ' (so the sign conventions of the silent system are right).')
md()
OUT['step0']['kasner_silent_E_residual'] = kas_res

# ----------------------------------------------------------------------------------------
# Step 1: exact plane wave in Rosen form
# ----------------------------------------------------------------------------------------
W = 1.0


class RosenWave:
    """X = F e^{s beta}, Y = F e^{-s beta}, L = 1 with beta(u) = A exp(-(u/w)^2), F''+beta'^2 F = 0."""

    def __init__(self, A, umin=-9.0, umax=60.0, du=2.5e-4):
        self.A = A
        n = int(round((umax - umin)/du))
        self.u0, self.du = umin, (umax - umin)/n
        ug = umin + self.du*np.arange(n + 1)
        F = np.empty(n + 1)
        G = np.empty(n + 1)
        y = np.array([1.0, 0.0])
        F[0], G[0] = y
        h = self.du

        def f(u, y):
            b = self.bp(u)
            return np.array([y[1], -b*b*y[0]])
        for i in range(n):
            u = ug[i]
            k1 = f(u, y); k2 = f(u + h/2, y + h/2*k1); k3 = f(u + h/2, y + h/2*k2); k4 = f(u + h, y + h*k3)
            y = y + h/6*(k1 + 2*k2 + 2*k3 + k4)
            F[i + 1], G[i + 1] = y
        self.ug, self.F, self.Fp = ug, F, G
        # caustic: first zero of F
        idx = np.where(F <= 0)[0]
        if len(idx):
            i = idx[0]
            self.uc = ug[i - 1] - F[i - 1]/G[i - 1]
        else:
            self.uc = umax - F[-1]/G[-1]
        self.Fp_behind = G[-1]

    def beta(self, u):
        return self.A*np.exp(-(u/W)**2)

    def bp(self, u):
        return -2*u/W**2*self.A*np.exp(-(u/W)**2)

    def bpp(self, u):
        return (4*u**2/W**4 - 2/W**2)*self.A*np.exp(-(u/W)**2)

    def FF(self, u):
        """F, F' by cubic Hermite interpolation; F=1 before umin, linear after umax."""
        u = np.asarray(u, float)
        F = np.ones_like(u)
        Fp = np.zeros_like(u)
        hi = u >= self.ug[-1]
        F[hi] = self.F[-1] + self.Fp[-1]*(u[hi] - self.ug[-1])
        Fp[hi] = self.Fp[-1]
        m = (u > self.u0) & ~hi
        s = (u[m] - self.u0)/self.du
        i = np.minimum(np.floor(s).astype(int), len(self.ug) - 2)
        x = s - i
        h = self.du
        f0, f1 = self.F[i], self.F[i + 1]
        d0, d1 = self.Fp[i]*h, self.Fp[i + 1]*h
        h00 = 2*x**3 - 3*x**2 + 1; h10 = x**3 - 2*x**2 + x; h01 = -2*x**3 + 3*x**2; h11 = x**3 - x**2
        F[m] = h00*f0 + h10*d0 + h01*f1 + h11*d1
        dh00 = 6*x**2 - 6*x; dh10 = 3*x**2 - 4*x + 1; dh01 = -6*x**2 + 6*x; dh11 = 3*x**2 - 2*x
        Fp[m] = (dh00*f0 + dh10*d0 + dh01*f1 + dh11*d1)/h
        return F, Fp

    def profile(self, u, s=1.0):
        """X-type factor F e^{s beta} and its u-derivatives (0,1,2)."""
        F, Fp = self.FF(u)
        b, b1, b2 = s*self.beta(u), s*self.bp(u), s*self.bpp(u)
        Fpp = -b1**2*F
        e = np.exp(b)
        P0 = F*e
        P1 = (Fp + F*b1)*e
        P2 = (Fpp + 2*Fp*b1 + F*b2 + F*b1**2)*e
        return P0, P1, P2


def exact_state(waves, t, z):
    """Product of exact single-wave factors.  waves: list of (wave, direction, shift, sign).
    direction +1: right-moving, argument u = t - z - shift; -1: left-moving, v = t + z - shift.
    Returns dict with X,Y,L,Xt,Yt,Lt,Xz,Yz,Lz,Xzz,... and Xtt etc (exact for a single wave or
    non-overlapping waves)."""
    z = np.asarray(z, float)
    out = {}
    for comp, sx in [('X', 1.0), ('Y', -1.0)]:
        P = np.ones_like(z); Pt = np.zeros_like(z); Pz = np.zeros_like(z)
        Ptt = np.zeros_like(z); Pzz = np.zeros_like(z); Ptz = np.zeros_like(z)
        for (wv, d, shift, sg) in waves:
            arg = t - d*z - shift
            q0, q1, q2 = wv.profile(arg, sx*sg)
            # product rule
            nP = P*q0
            nPt = Pt*q0 + P*q1
            nPz = Pz*q0 + P*(-d*q1)
            nPtt = Ptt*q0 + 2*Pt*q1 + P*q2
            nPzz = Pzz*q0 + 2*Pz*(-d*q1) + P*q2
            nPtz = Ptz*q0 + Pt*(-d*q1) + Pz*q1 + P*(-d*q2)
            P, Pt, Pz, Ptt, Pzz, Ptz = nP, nPt, nPz, nPtt, nPzz, nPtz
        out[comp], out[comp + 't'], out[comp + 'z'] = P, Pt, Pz
        out[comp + 'tt'], out[comp + 'zz'], out[comp + 'tz'] = Ptt, Pzz, Ptz
    one, zero = np.ones_like(z), np.zeros_like(z)
    out.update(L=one, Lt=zero, Lz=zero, Ltt=zero, Lzz=zero, Ltz=zero)
    return out


md('## Step 1 - exact Rosen plane wave and its lattice caustic')
md()
# symbolic verification
u_ = sp.Symbol('u')
Ff, bf = sp.Function('F')(u_), sp.Function('beta')(u_)
tt_, zz_ = S.t, S.z
Xex = (Ff*sp.exp(bf)).subs(u_, tt_ - zz_)
Yex = (Ff*sp.exp(-bf)).subs(u_, tt_ - zz_)
sub = {S.X: Xex, S.Y: Yex, S.L: sp.Integer(1)}
resid = []
for key in ['Xtt', 'Ytt', 'Ltt']:
    lhs = sym[key]
    e = (lhs - sym['evol'][lhs]).subs(sub).doit()
    resid.append(e)
resid += [sym['CH'].subs(sub).doit(), sym['CM'].subs(sub).doit()]
Fu = Ff.subs(u_, tt_ - zz_)
bu = bf.subs(u_, tt_ - zz_)
Fpp_u = sp.diff(Fu, tt_, 2)          # same canonical Subs object as appears in the residuals
Fpp_rule_u = -sp.diff(bu, tt_)**2*Fu  # F'' = -beta'^2 F
chk = []
for e in resid:
    e2 = sp.simplify(sp.expand(sp.simplify(e)).subs(Fpp_u, Fpp_rule_u))
    chk.append(str(e2))
md('Symbolic check with X = F(u)e^beta(u), Y = F(u)e^-beta(u), L = 1, u = t - z, after using '
   "F'' = -beta'^2 F: residuals of (X_tt eq, Y_tt eq, L_tt eq, C_H, C_M) = " + ', '.join(chk))
md()
waves = {}
rows = []
for A in [0.05, 0.1, 0.2, 0.3, 0.5]:
    wv = RosenWave(A, umax=60.0 if A > 0.08 else 40.0)
    waves[A] = wv
    rows.append((A, wv.uc, wv.Fp_behind, -np.sqrt(np.pi/2)*A**2))
md('| A | u_c (F(u_c)=0) | F\' behind pulse | weak-field estimate -sqrt(pi/2)A^2 |')
md('|---|---|---|---|')
for r in rows:
    md('| %.2f | %.6f | %.6e | %.6e |' % r)
md()
md('Behind the pulse beta = 0 and F is linear, so X = Y = F and the metric -dt^2 + F^2(dx^2+dy^2) + dz^2 '
   'is flat (all Riemann components vanish), yet the transverse separations of the particles shrink '
   'to zero at u = u_c: a caustic of the congruence (focusing of the lattice), not of spacetime.')
md()
OUT['step1'] = dict(symbolic_residuals=chk, uc={str(r[0]): r[1] for r in rows},
                    Fp_behind={str(r[0]): r[2] for r in rows})
# numerical check of the exact profile in the discrete equations at a few points
wv = waves[0.2]
zz = np.linspace(-15, 15, 3001)
ex = exact_state([(wv, 1, 0.0, 1.0)], 0.0, zz)
argsv = [ex[n] for n in names]
r1 = np.max(np.abs(ex['Xtt'] - f_Xtt(*argsv)))
r2 = np.max(np.abs(ex['Ytt'] - f_Ytt(*argsv)))
r3 = np.max(np.abs(ex['Ltt'] - f_Ltt(*argsv)))
r4 = np.max(np.abs(f_CH(*argsv)))
r5 = np.max(np.abs(f_CM(*argsv)))
md('Numerical check of the interpolated exact solution (A=0.2, z in [-15,15], t=0): max residuals '
   'X_tt %.1e, Y_tt %.1e, L_tt %.1e, C_H %.1e, C_M %.1e.' % (r1, r2, r3, r4, r5))
md()
OUT['step1']['numeric_residuals_A0.2'] = [r1, r2, r3, r4, r5]

# ----------------------------------------------------------------------------------------
# Evolution code
# ----------------------------------------------------------------------------------------
NG = 2


def fmt(x):
    return '%.3e' % x if isinstance(x, float) else str(x)


def D1(f, h):
    return (f[:-4] - 8*f[1:-3] + 8*f[3:-1] - f[4:])/(12*h)


def D2(f, h):
    return (-f[:-4] + 16*f[1:-3] - 30*f[2:-2] + 16*f[3:-1] - f[4:])/(12*h*h)


class Lattice:
    """Method of lines on z_i = -Zmax + i h (i=0..N-1); two ghost points per side filled with
    exact data (Dirichlet from the exact solution `bc_waves`) at every RK stage."""

    def __init__(self, N, Zmax, bc_waves, mask_fn=None):
        """mask_fn(t, z) -> bool array: interior points where the exact data are imposed (a
        'Dirichlet layer'; used to excise regions whose solution is known exactly)."""
        self.mask_fn = mask_fn
        self._gcache = {}
        self.N, self.Zmax = N, Zmax
        self.h = 2*Zmax/(N - 1)
        self.z = -Zmax + self.h*np.arange(N)
        self.zg = -Zmax + self.h*np.arange(-NG, N + NG)
        self.bc_waves = bc_waves
        self.gl = self.zg[:NG]
        self.gr = self.zg[-NG:]

    def initial(self, t=0.0):
        ex = exact_state(self.bc_waves, t, self.z)
        return np.array([ex['X'], ex['Y'], ex['L'], ex['Xt'], ex['Yt'], ex['Lt']])

    def _exact_ghost(self, t):
        if t not in self._gcache:
            if len(self._gcache) > 8:
                self._gcache.clear()
            ex = exact_state(self.bc_waves, t, np.concatenate([self.gl, self.gr]))
            self._gcache[t] = np.array([ex['X'], ex['Y'], ex['L'], ex['Xt'], ex['Yt'], ex['Lt']])
        return self._gcache[t]

    def masked(self, t):
        if self.mask_fn is None:
            return None
        m = self.mask_fn(t, self.z)
        return m if m.any() else None

    def exact_at(self, t, m):
        ex = exact_state(self.bc_waves, t, self.z[m])
        return ex

    def impose(self, U, t):
        m = self.masked(t)
        if m is not None:
            ex = self.exact_at(t, m)
            U = U.copy()
            U[:, m] = np.array([ex['X'], ex['Y'], ex['L'], ex['Xt'], ex['Yt'], ex['Lt']])
        return U

    def ghost(self, U, t):
        G = np.empty((6, self.N + 2*NG))
        G[:, NG:-NG] = U
        eg = self._exact_ghost(t)
        G[:, :NG] = eg[:, :NG]
        G[:, -NG:] = eg[:, NG:]
        return G

    def derivs(self, U, t):
        G = self.ghost(U, t)
        h = self.h
        d = dict(X=U[0], Y=U[1], L=U[2], Xt=U[3], Yt=U[4], Lt=U[5],
                 Xz=D1(G[0], h), Yz=D1(G[1], h), Lz=D1(G[2], h),
                 Xzz=D2(G[0], h), Yzz=D2(G[1], h), Lzz=D2(G[2], h),
                 Xtz=D1(G[3], h), Ytz=D1(G[4], h), Ltz=D1(G[5], h))
        return d

    def rhs(self, U, t):
        m = self.masked(t)
        if m is not None:
            ex = self.exact_at(t, m)
            U = U.copy()
            U[:, m] = np.array([ex['X'], ex['Y'], ex['L'], ex['Xt'], ex['Yt'], ex['Lt']])
        d = self.derivs(U, t)
        a = [d[n] for n in names]
        with np.errstate(all='ignore'):
            R = np.array([U[3], U[4], U[5], f_Xtt(*a), f_Ytt(*a), f_Ltt(*a)])
        if m is not None:
            R[:, m] = np.array([ex['Xt'], ex['Yt'], ex['Lt'], ex['Xtt'], ex['Ytt'], ex['Ltt']])
        return R, d

    def diagnostics(self, U, t):
        d = self.derivs(U, t)
        a = [d[n] for n in names]
        Xtt, Ytt, Ltt = f_Xtt(*a), f_Ytt(*a), f_Ltt(*a)
        return dict(CH=f_CH(*a), CM=f_CM(*a), Kx=-Xtt/U[0], Ky=-Ytt/U[1], Kz=-Ltt/U[2],
                    KRE=f_KRE(*a, Xtt, Ytt, Ltt))


def rk4_step(lat, U, t, dt):
    k1, _ = lat.rhs(U, t)
    k2, _ = lat.rhs(U + dt/2*k1, t + dt/2)
    k3, _ = lat.rhs(U + dt/2*k2, t + dt/2)
    k4, _ = lat.rhs(U + dt*k3, t + dt)
    return U + dt/6*(k1 + 2*k2 + 2*k3 + k4)


def evolve(lat, U, t0, t1, cfl=0.25, every=None, callback=None, adapt=True, stop=None):
    """Evolve with RK4. dt = cfl*h*min(L) (adaptive in L only). callback(t, U, step) called every
    `every` steps. Stops on non-finite values or when stop(t,U) returns a reason."""
    t = t0
    step = 0
    status = 'completed'
    while t < t1 - 1e-12:
        dt = cfl*lat.h*(min(1.0, np.min(np.abs(U[2]))) if adapt else 1.0)
        dt = min(dt, t1 - t)
        with np.errstate(all='ignore'):
            Un = lat.impose(rk4_step(lat, U, t, dt), t + dt)
        if not np.all(np.isfinite(Un)):
            status = 'non-finite at t=%.6f' % (t + dt)
            break
        U, t = Un, t + dt
        step += 1
        if callback is not None and (every is None or step % every == 0):
            callback(t, U, step)
        if stop is not None:
            r = stop(t, U)
            if r:
                status = r
                break
    return U, t, status


def errnorm(lat, U, t, skip=0):
    ex = exact_state(lat.bc_waves, t, lat.z)
    E = np.array([ex['X'], ex['Y'], ex['L'], ex['Xt'], ex['Yt'], ex['Lt']])
    D = np.abs(U - E)
    if skip:
        D = D[:, skip:-skip]
    return np.max(D, axis=1)


# ----------------------------------------------------------------------------------------
# Step 2: single wave, convergence and constraints
# ----------------------------------------------------------------------------------------
md('## Step 2 - evolution of the lattice (single wave), convergence, constraints, noise')
md()
ZMAX = 10.0
TEND2 = 8.0
md('Setup: z in [-%g, %g], 4th-order centred finite differences (D1, D2 stencils), RK4, dt = 0.25 h min(L), '
   'no artificial dissipation. Boundaries: exact Dirichlet data in two ghost points per side, refreshed at every '
   'RK stage (the exact solution is known everywhere). Pulse centred at z=0 at t=0, moving to +z. '
   'With Zmax = %g and A = 0.2 the caustic u = u_c reaches the left boundary at t = u_c - Zmax = %.3f, so the '
   'convergence study stops at t = %g.' % (ZMAX, ZMAX, ZMAX, waves[0.2].uc - ZMAX, TEND2))
md()
step2 = {}
conv_fig_data = {}
for A in [0.05, 0.2, 0.5]:
    wv = waves[A]
    # A=0.5: u_c = 3.6, so the domain must be small (left boundary must stay away from the caustic)
    zmax = ZMAX if A < 0.4 else 2.0
    tend = TEND2 if A < 0.4 else 1.0
    resA = {}
    for N in [201, 401, 801, 1601]:
        lat = Lattice(N, zmax, [(wv, 1, 0.0, 1.0)])
        U = lat.initial()
        ts, errs, chs, cms, erri = [], [], [], [], []

        def cb(t, U, step):
            ts.append(t)
            errs.append(errnorm(lat, U, t).max())
            erri.append(errnorm(lat, U, t, skip=(N - 1)//20).max())
            dg = lat.diagnostics(U, t)
            chs.append(np.sqrt(np.mean(dg['CH']**2)))
            cms.append(np.sqrt(np.mean(dg['CM']**2)))
        cb(0.0, U, 0)
        nev = max(1, (N - 1)//200)
        U, t, status = evolve(lat, U, 0.0, tend, every=nev, callback=cb)
        resA[N] = dict(h=lat.h, t=np.array(ts), err=np.array(errs), CH=np.array(chs), CM=np.array(cms),
                       erri=np.array(erri),
                       status=status, err_final=errnorm(lat, U, t).tolist())
    Ns = sorted(resA)
    orders = []
    for a, b in zip(Ns[:-1], Ns[1:]):
        orders.append(np.log2(resA[a]['err'][-1]/resA[b]['err'][-1]))
    ch_orders = [np.log2(resA[a]['CH'][-1]/resA[b]['CH'][-1]) for a, b in zip(Ns[:-1], Ns[1:])]
    int_orders = [np.log2(resA[a]['erri'][-1]/resA[b]['erri'][-1]) for a, b in zip(Ns[:-1], Ns[1:])]
    step2[A] = dict(zmax=zmax, tend=tend,
                    err_final={N: float(resA[N]['err'][-1]) for N in Ns},
                    CH_rms_final={N: float(resA[N]['CH'][-1]) for N in Ns},
                    CM_rms_final={N: float(resA[N]['CM'][-1]) for N in Ns},
                    CH_rms_max={N: float(resA[N]['CH'].max()) for N in Ns},
                    order_err=[float(o) for o in orders], order_CH=[float(o) for o in ch_orders],
                    err_interior_final={N: float(resA[N]['erri'][-1]) for N in Ns},
                    order_err_interior=[float(o) for o in int_orders],
                    status={N: resA[N]['status'] for N in Ns})
    conv_fig_data[A] = resA
    md('A = %.2f (z in [-%.3g, %.3g], t_end = %.3g):' % (A, zmax, zmax, tend))
    md()
    md('| N | h | max error (all 6 fields) at t_end | same, excluding 5% of points at each boundary | rms C_H at t_end | rms C_M at t_end |')
    md('|---|---|---|---|---|---|')
    for N in Ns:
        md('| %d | %.4g | %.3e | %.3e | %.3e | %.3e |' % (N, resA[N]['h'], resA[N]['err'][-1], resA[N]['erri'][-1],
                                                      resA[N]['CH'][-1], resA[N]['CM'][-1]))
    md()
    md('Observed convergence orders (error, whole grid): ' + ', '.join('%.2f' % o for o in orders)
       + '; (error, interior): ' + ', '.join('%.2f' % o for o in int_orders)
       + '; (C_H): ' + ', '.join('%.2f' % o for o in ch_orders))
    md()
OUT['step2'] = {str(k): v for k, v in step2.items()}

# --- Noise growth test ---
md('### Noise-growth (weak hyperbolicity) test')
md()
md('Uniform random noise of amplitude 1e-10 is added at t=0 either to all six fields (variant "all") or only to '
   'L_t (variant "Lt": excites the zero-speed longitudinal mode). The same run without noise is subtracted. '
   'Measured: dU = max|U_noisy - U_clean| over the six fields, the energy-type norm '
   'Ed = max(|dX_t|,|dY_t|,|dL_t|,|D1 dX|,|D1 dY|,|D1 dL|) (the natural norm for a 2nd-order system), and d(C_H). '
   'Strong hyperbolicity + stable scheme => Ed(t)/Ed(0) bounded independently of h. Weak hyperbolicity (Jordan block '
   'of the zero-speed mode) => polynomial growth ~ k t, i.e. Ed(8)/Ed(0) roughly doubling with each doubling of N in '
   'variant "Lt". Ill-posed/unstable => exponential growth with rate increasing with N. Backgrounds: flat (A=0) and the '
   'A=0.2 wave, t in [0,8]. "far" = restricted to z > -3 (away from the left edge, where the lattice is approaching '
   'its caustic and perturbations are geometrically amplified by 1/F).')
md()
noise = {}
rng = np.random.default_rng(12345)
for A in [0.0, 0.2]:
    wv = waves[0.2]
    wlist = [(wv, 1, 0.0, 1.0)] if A > 0 else [(wv, 1, 1e6, 1.0)]  # shifted far away = flat
    for variant in ['all', 'Lt']:
        key = (A, variant)
        noise[key] = {}
        for N in [201, 401, 801, 1601]:
            lat = Lattice(N, ZMAX, wlist)
            U0 = lat.initial()
            Un0 = U0.copy()
            if variant == 'all':
                Un0 += 1e-10*rng.uniform(-1, 1, U0.shape)
            else:
                Un0[5] += 1e-10*rng.uniform(-1, 1, N)
            far = lat.z > -3.0
            rec = dict(t=[], d=[], Ed=[], Ed_far=[], dCH=[], dCH_far=[], dL=[], zEd=[], f=[])
            dt = 0.25*lat.h
            nsteps = int(round(8.0/dt))
            dt = 8.0/nsteps
            t = 0.0
            Uc, Unz = U0.copy(), Un0.copy()

            def record(t, Uc, Unz):
                dU = Unz - Uc
                Gc, Gn = lat.ghost(Uc, t), lat.ghost(Unz, t)
                dz = np.array([D1(Gn[k], lat.h) - D1(Gc[k], lat.h) for k in range(3)])
                e = np.max(np.abs(np.concatenate([dU[3:], dz])), axis=0)
                dc, dn = lat.diagnostics(Uc, t), lat.diagnostics(Unz, t)
                dch = np.abs(dn['CH'] - dc['CH'])
                rec['t'].append(t); rec['d'].append(np.abs(dU).max()); rec['dL'].append(np.abs(dU[2]).max())
                rec['Ed'].append(e.max()); rec['Ed_far'].append(e[far].max()); rec['zEd'].append(lat.z[np.argmax(e)])
                rec['dCH'].append(dch.max()); rec['dCH_far'].append(dch[far].max())
                rec['f'].append(np.abs(dU).max(axis=1))
            record(0.0, Uc, Unz)
            every = max(1, nsteps//160)
            for s in range(nsteps):
                Uc = rk4_step(lat, Uc, t, dt)
                Unz = rk4_step(lat, Unz, t, dt)
                t += dt
                if (s + 1) % every == 0:
                    record(t, Uc, Unz)
            rec = {k: np.array(v) for k, v in rec.items()}
            m = rec['t'] > 1.0
            rates = {k: float(np.polyfit(rec['t'][m], np.log(rec[k][m] + 1e-300), 1)[0]) for k in
                     ['d', 'Ed', 'Ed_far', 'dCH', 'dCH_far']}
            # power-law exponent of Ed between t=2 and t=8
            j2 = np.searchsorted(rec['t'], 2.0)
            pexp = float(np.log(rec['Ed'][-1]/rec['Ed'][j2])/np.log(rec['t'][-1]/rec['t'][j2]))
            pexp_far = float(np.log(rec['Ed_far'][-1]/rec['Ed_far'][j2])/np.log(rec['t'][-1]/rec['t'][j2]))
            noise[key][N] = dict(h=lat.h, rec=rec, rates=rates, power_exponent_Ed_t2_8=pexp,
                                 power_exponent_Edfar_t2_8=pexp_far,
                                 final={k: float(rec[k][-1]) for k in ['d', 'dL', 'Ed', 'Ed_far', 'dCH', 'dCH_far', 'zEd']},
                                 initial={k: float(rec[k][0]) for k in ['d', 'dL', 'Ed', 'Ed_far', 'dCH', 'dCH_far']},
                                 per_field_final=rec['f'][-1].tolist(),
                                 Ed_growth=float(rec['Ed'][-1]/rec['Ed'][0]),
                                 Ed_far_growth=float(rec['Ed_far'][-1]/rec['Ed_far'][0]),
                                 Ed_max_growth=float(rec['Ed'].max()/rec['Ed'][0]))
        md('Background A = %.1f, noise variant "%s":' % (A, variant))
        md()
        md('| N | dU t=0 -> 8 | dL t=8 | per-field |dU| t=8 (X,Y,L,Xt,Yt,Lt) | Ed t=0 -> 8 (growth) [z of max] | Ed far: growth | d(C_H) t=0 -> 8 | exp-fit rate (t>1) Ed, Ed_far | power-law exponent of Ed, Ed_far (t=2..8) |')
        md('|---|---|---|---|---|---|---|---|---|')
        for N in sorted(noise[key]):
            r = noise[key][N]
            md('| %d | %.2e -> %.2e | %.2e | %s | %.2e -> %.2e (x%.1f) [%.2f] | x%.1f | %.2e -> %.2e | %.3f, %.3f | %.2f, %.2f |' % (
                N, r['initial']['d'], r['final']['d'], r['final']['dL'],
                ', '.join('%.1e' % v for v in r['per_field_final']),
                r['initial']['Ed'], r['final']['Ed'], r['Ed_growth'], r['final']['zEd'], r['Ed_far_growth'],
                r['initial']['dCH'], r['final']['dCH'], r['rates']['Ed'], r['rates']['Ed_far'],
                r['power_exponent_Ed_t2_8'], r['power_exponent_Edfar_t2_8']))
        md()
OUT['noise'] = {'A=%g,%s' % k: {str(N): {kk: vv for kk, vv in v.items() if kk != 'rec'} for N, v in d.items()}
                for k, d in noise.items()}

# ----------------------------------------------------------------------------------------
# Step 3: run into the caustic; also K_x spacetime diagram
# ----------------------------------------------------------------------------------------
md('## Step 3 - running into the lattice caustic')
md()
step3 = {}
kx_store = None
for A in [0.2, 0.5]:
    wv = waves[A]
    zmax = ZMAX if A < 0.4 else 2.0
    step3[A] = {}
    for variant in ['plain', 'layer']:
      step3[A][variant] = {}
      # 'layer': exact data imposed for z < max(-zmax+2, z_caustic(t) - dz), dz = 0.05/|F'| (points whose exact F < -0.05);
      # the first evolved point crossing F = 0 is then 2 units inside the domain, away from the ghost zone
      dzl = 0.05/abs(wv.Fp_behind)
      mfn = None if variant == 'plain' else (lambda t, z, wv=wv, zmax=zmax, dzl=dzl: z < max(-zmax + 2.0, t - wv.uc - dzl))
      for N in [401, 801, 1601]:
        lat = Lattice(N, zmax, [(wv, 1, 0.0, 1.0)], mask_fn=mfn)
        U = lat.initial()
        tl = dict(t=[], Xmin=[], zXmin=[], Kabs=[], Kabs_exact_region=[], err=[], CH=[], track=[])
        snaps = []
        # watch interior points at fixed z (left part of the grid)
        zwatch = np.array([-zmax + 0.5, -zmax + 1.0, -zmax + 2.0]) if variant == 'plain' else \
            np.array([-zmax + 2.0, -zmax + 2.5, -zmax + 3.0])
        iw = [int(round((zw + zmax)/lat.h)) for zw in zwatch]
        watch = {i: dict(z=float(lat.z[i]), t=[], X=[], Kx=[], Ky=[], Kz=[], CH=[], errX=[]) for i in iw}

        def cb(t, U, step):
            dg = lat.diagnostics(U, t)
            K = np.sqrt(dg['Kx']**2 + dg['Ky']**2 + dg['Kz']**2)
            mk = lat.masked(t)
            Xf = U[0] if mk is None else np.where(mk, np.inf, U[0])
            i = int(np.argmin(Xf))  # smallest X among evolved points
            tl['t'].append(t); tl['Xmin'].append(U[0, i]); tl['zXmin'].append(lat.z[i])
            tl['Kabs'].append(K[i])  # |K| at the point of smallest X
            tl['err'].append(errnorm(lat, U, t).max())
            tl['CH'].append(np.nanmax(np.abs(dg['CH'])))
            for j in iw:
                w = watch[j]
                w['t'].append(t); w['X'].append(U[0, j]); w['Kx'].append(dg['Kx'][j]); w['Ky'].append(dg['Ky'][j])
                w['Kz'].append(dg['Kz'][j]); w['CH'].append(dg['CH'][j])
                w['errX'].append(U[0, j] - exact_state(lat.bc_waves, t, lat.z[j:j+1])['X'][0])
            if A == 0.2 and N == 801 and variant == 'plain' and step % 8 == 0:
                snaps.append((t, dg['Kx'].copy(), U[0].copy()))

        first_cross = {}

        def stop(t, U):
            # do NOT stop when X crosses zero: let the code try to go through the caustic
            free = np.ones(N, bool) if lat.masked(t) is None else ~lat.masked(t)
            if np.min(U[0][free]) <= 0 and 'X' not in first_cross:
                first_cross['X'] = (float(t), float(lat.z[free][np.argmin(U[0][free])]))
            if np.max(np.abs(U)) > 1e6:
                return 'max|U| > 1e6 at t=%.6f' % t
            return None
        cb(0.0, U, 0)
        U, t, status = evolve(lat, U, 0.0, wv.uc - zmax + 5.0, every=1, callback=cb, stop=stop)
        tl = {k: np.array(v) for k, v in tl.items() if len(v)}
        first_pred = wv.uc - zmax + (0.0 if variant == 'plain' else 2.0)  # caustic reaches first evolved point
        res = dict(h=lat.h, zmax=zmax, status=status, t_stop=float(t), t_caustic_at_first_point=float(first_pred),
                   first_X_le_0=first_cross.get('X'),
                   t_caustic_at_watch=[float(wv.uc + w['z']) for w in watch.values()])
        # error and K at times just before the caustic hits the first grid point
        for dtb in [1.0, 0.1]:
            j = np.searchsorted(tl['t'], first_pred - dtb)
            if j < len(tl['t']):
                res['before_%g' % dtb] = dict(t=float(tl['t'][j]), Xmin=float(tl['Xmin'][j]),
                                              maxK=float(tl['Kabs'][j]), err=float(tl['err'][j]))
        wsum = []
        for j, w in watch.items():
            w = {k: np.array(v) if k != 'z' else v for k, v in w.items()}
            tc = wv.uc + w['z']
            entry = dict(z=w['z'], t_pred=float(tc))
            for frac in [0.5, 0.1, 0.02, 0.005, 0.001]:
                # time when exact F at this z equals frac
                tt_ = tc - frac/abs(wv.Fp_behind)
                k = np.searchsorted(w['t'], tt_)
                if k < len(w['t']):
                    entry['F=%g' % frac] = dict(t=float(w['t'][k]), X=float(w['X'][k]), Kx=float(w['Kx'][k]),
                                                Ky=float(w['Ky'][k]), Kz=float(w['Kz'][k]), CH=float(w['CH'][k]))
            entry['X_last'] = float(w['X'][-1]) if len(w['X']) else None
            entry['t_last'] = float(w['t'][-1])
            entry['errX_last'] = float(w['errX'][-1])
            entry['max_abs_errX_before_tc'] = float(np.max(np.abs(w['errX'][w['t'] < tc]))) if np.any(w['t'] < tc) else None
            entry['crossed'] = bool(np.any(w['X'] < 0))
            ic = np.where(w['X'] < 0)[0]
            entry['t_cross_num'] = float(w['t'][ic[0]]) if len(ic) else None
            # error a little after the crossing
            k2 = np.searchsorted(w['t'], tc + 0.5)
            entry['errX_tc+0.5'] = float(w['errX'][k2]) if k2 < len(w['t']) else None
            entry['maxK_after_tc'] = float(np.nanmax(np.abs(np.concatenate([w['Kx'][w['t'] > tc], w['Ky'][w['t'] > tc],
                                                                         w['Kz'][w['t'] > tc]])))) if np.any(w['t'] > tc) else None
            wsum.append(entry)
        res['watch'] = wsum
        step3[A][variant][N] = res
        if A == 0.2 and N == 801 and variant == 'plain':
            kx_store = (snaps, lat.z.copy(), tl)
    for variant in ['plain', 'layer']:
        md('A = %.2f, u_c = %.4f, domain z in [-%.3g, %.3g], variant "%s". The caustic is a null plane u = t - z = u_c moving to +z; '
           'the first evolved particles to reach it do so at t_pred = %.4f. %s'
           % (A, wv.uc, zmax, zmax, variant, wv.uc - zmax + (0.0 if variant == 'plain' else 2.0),
              'Plain: exact Dirichlet data only in the ghost points.' if variant == 'plain' else
              'Layer: exact data imposed for z < max(-Zmax+2, z_caustic(t) - 0.05/|F\'|), so the first evolved point to '
              'reach the caustic is 2 units inside the domain (t_pred = u_c - Zmax + 2), not next to the ghost zone.'))
        md()
        md('| N | stop reason | t_stop | at t_pred-1: Xmin (evolved pts), |K| at that point, max err | same at t_pred-0.1 |')
        md('|---|---|---|---|---|')
        for N, r in step3[A][variant].items():
            b1 = r.get('before_1', {}); b2 = r.get('before_0.1', {})
            md('| %d | %s | %.4f | %.3e, %.2e, %.2e | %.3e, %.2e, %.2e |' % (
                N, r['status'], r['t_stop'], b1.get('Xmin', np.nan), b1.get('maxK', np.nan), b1.get('err', np.nan),
                b2.get('Xmin', np.nan), b2.get('maxK', np.nan), b2.get('err', np.nan)))
        md()
        md('First time any grid value X <= 0: ' + ', '.join('N=%d: %s' % (N, r['first_X_le_0']) for N, r in step3[A][variant].items()))
        md()
        md('Passing through the caustic (watch points; the code was NOT stopped at X=0):')
        md()
        md('| N | z | predicted t_c | X changed sign? at t | max|X-X_exact| before t_c | X-X_exact at t_c+0.5 | max|K| after t_c | t_last, X_last |')
        md('|---|---|---|---|---|---|---|---|')
        for N, r in step3[A][variant].items():
            for e in r['watch']:
                md('| %d | %.3f | %.4f | %s %s | %s | %s | %s | %.4f, %.3e |' % (
                    N, e['z'], e['t_pred'], e['crossed'], fmt(e['t_cross_num']), fmt(e['max_abs_errX_before_tc']),
                    fmt(e['errX_tc+0.5']), fmt(e['maxK_after_tc']), e['t_last'], e['X_last']))
        md()
        md('Tidal eigenvalues measured by the lattice at interior watch points as their exact F -> 0 '
           '(highest resolution N=1601):')
        md()
        md('| z | predicted caustic time | F | t | X (numerical) | K_x | K_y | K_z |')
        md('|---|---|---|---|---|---|---|---|')
        for e in step3[A][variant][1601]['watch']:
            for frac in [0.5, 0.1, 0.02, 0.005, 0.001]:
                k = e.get('F=%g' % frac)
                if k:
                    md('| %.3f | %.4f | %g | %.4f | %.3e | %.2e | %.2e | %.2e |' % (
                        e['z'], e['t_pred'], frac, k['t'], k['X'], k['Kx'], k['Ky'], k['Kz']))
        md()
OUT['step3'] = {str(A): {v: {str(N): r for N, r in dd.items()} for v, dd in d.items()} for A, d in step3.items()}

# ----------------------------------------------------------------------------------------
# Step 4: silent truncation along a worldline
# ----------------------------------------------------------------------------------------
md('## Step 4 - purely local ("silent") rule along one worldline')
md()
Z0 = 4.0
md('The pulse is centred at z=0 at t=0, so z=0 is already inside the pulse at t=0; the test is therefore done on '
   'the worldline z = %g, which the pulse crosses at t = %g (the physics is identical, translated). Lattice run: A=0.2, N=1601, '
   'Zmax=10, time series recorded at every RK4 step.' % (Z0, Z0))
md()
wv = waves[0.2]
lat = Lattice(1601, ZMAX, [(wv, 1, 0.0, 1.0)])
iz = int(round((Z0 + ZMAX)/lat.h))
U = lat.initial()
ser = dict(t=[], Th=[], E=[])


def cb4(t, U, step):
    dg = lat.diagnostics(U, t)
    ser['t'].append(t)
    ser['Th'].append([U[3, iz]/U[0, iz], U[4, iz]/U[1, iz], U[5, iz]/U[2, iz]])
    ser['E'].append([dg['Kx'][iz], dg['Ky'][iz], dg['Kz'][iz]])


cb4(0.0, U, 0)
U, t, st = evolve(lat, U, 0.0, 8.0, every=1, callback=cb4, adapt=False)
ts = np.array(ser['t']); Th = np.array(ser['Th']); Et = np.array(ser['E'])
# exact for comparison
exz = exact_state(lat.bc_waves, ts, np.full_like(ts, lat.z[iz]))
Th_ex = np.stack([exz['Xt']/exz['X'], exz['Yt']/exz['Y'], 0*ts], 1)
E_ex = np.stack([-exz['Xtt']/exz['X'], -exz['Ytt']/exz['Y'], 0*ts], 1)
err_E_lattice = float(np.max(np.abs(Et - E_ex)))
err_Th_lattice = float(np.max(np.abs(Th - Th_ex)))


def TF(a):
    return a - a.sum()/3


def silent_rhs(y, Efun=None, t=None):
    th = y[0]; sg = y[1:4]; E = y[4:7] if Efun is None else Efun(t)
    dth = -th**2/3 - np.sum(sg**2)
    dsg = -(2/3)*th*sg - TF(sg**2) - E
    dE = -th*E + 3*TF(sg*E) if Efun is None else np.zeros(3)
    return np.concatenate([[dth], dsg, dE])


def rk4_ode(f, y0, tgrid):
    ys = [y0]
    y = y0.copy()
    for a, b in zip(tgrid[:-1], tgrid[1:]):
        h = b - a
        k1 = f(y, a); k2 = f(y + h/2*k1, a + h/2); k3 = f(y + h/2*k2, a + h/2); k4 = f(y + h*k3, b)
        y = y + h/6*(k1 + 2*k2 + 2*k3 + k4)
        if not np.all(np.isfinite(y)) or np.max(np.abs(y)) > 1e6:
            break  # finite-time blow-up of the ODE
        ys.append(y)
    return np.array(ys)


th_t = Th.sum(1); sg_t = Th - th_t[:, None]/3
step4 = {'err_lattice_vs_exact': dict(E=err_E_lattice, Theta=err_Th_lattice)}
silent_runs = {}
Emax = float(np.max(np.abs(Et)))
for tstart in [Z0 - 2.5, Z0 - 1.5, Z0 - 0.5]:
    j0 = int(np.searchsorted(ts, tstart))
    tg = ts[j0:]
    y0 = np.concatenate([[th_t[j0]], sg_t[j0], Et[j0]])
    with np.errstate(all='ignore'):
        ys = rk4_ode(lambda y, t: silent_rhs(y), y0, tg)
    nv = len(ys)
    blow = float(tg[nv]) if nv < len(tg) else None
    win = tg[:nv] <= Z0 + 2.0   # window covering the pulse passage
    errE = np.max(np.abs(ys[:, 4:7] - Et[j0:j0 + nv]), axis=1)
    errS = np.max(np.abs(ys[:, 1:4] - sg_t[j0:j0 + nv]), axis=1)
    silent_runs[tstart] = (tg[:nv], ys)
    jw = np.searchsorted(tg, Z0 + 2.0)
    step4['silent_from_t=%.2f' % ts[j0]] = dict(
        silent_blowup_time=blow, max_err_E_pulse_window=float(errE[win].max()),
        rel_err_E_pulse_window=float(errE[win].max()/np.max(np.abs(Et[j0:j0 + jw]))),
        E_true_at_start=Et[j0].tolist(), maxE_true_after=float(np.max(np.abs(Et[j0:]))),
        maxE_silent_after=float(np.max(np.abs(ys[:, 4:7]))), max_err_E=float(errE.max()),
        rel_err_E=float(errE.max()/np.max(np.abs(Et[j0:j0 + nv]))), max_err_sigma=float(errS.max()),
        maxsigma_true=float(np.max(np.abs(sg_t[j0:]))))
# with true E supplied
j0 = int(np.searchsorted(ts, Z0 - 2.5))
tg = ts[j0:]


def Efun(t):
    return np.array([np.interp(t, ts, Et[:, k]) for k in range(3)])


# use RK4 on the native time grid with E at midpoints by linear interpolation (2nd order in dt)
ys_true = rk4_ode(lambda y, t: silent_rhs(y, Efun=Efun, t=t), np.concatenate([[th_t[j0]], sg_t[j0], Et[j0]]), tg)
errS_true = float(np.max(np.abs(ys_true[:, 1:4] - sg_t[j0:])))
errth_true = float(np.max(np.abs(ys_true[:, 0] - th_t[j0:])))
# pointwise residual of the first two equations via finite differences of the lattice series
dth_num = np.gradient(th_t, ts)
dsg_num = np.gradient(sg_t, ts, axis=0)
res_th = dth_num - (-th_t**2/3 - np.sum(sg_t**2, 1))
res_sg = dsg_num - (-(2/3)*th_t[:, None]*sg_t - (sg_t**2 - np.sum(sg_t**2, 1)[:, None]/3) - Et)
dE_num = np.gradient(Et, ts, axis=0)
res_E = dE_num - (-th_t[:, None]*Et + 3*(sg_t*Et - np.sum(sg_t*Et, 1)[:, None]/3))
inner = slice(5, -5)
step4['true_E_supplied'] = dict(max_err_sigma=errS_true, max_err_theta=errth_true,
                                pointwise_residual_theta_eq=float(np.max(np.abs(res_th[inner]))),
                                pointwise_residual_sigma_eq=float(np.max(np.abs(res_sg[inner]))),
                                pointwise_residual_E_eq=float(np.max(np.abs(res_E[inner]))),
                                max_dE_dt=float(np.max(np.abs(dE_num[inner]))))
OUT['step4'] = step4
md('Lattice vs exact on this worldline: max|E_lattice - E_exact| = %.2e, max|Theta_lattice - Theta_exact| = %.2e '
   '(max|E| = %.3f).' % (err_E_lattice, err_Th_lattice, Emax))
md()
md('Silent ODE integrated (RK4 on the lattice time grid) from t_start to t = 8 or until it blows up (|y| > 1e6). '
   'Errors are over the interval where the ODE solution exists; "pulse window" = t_start..%g.' % (Z0 + 2))
md()
md('| t_start | true E at start (K_x,K_y,K_z) | silent ODE blow-up time | max|E| true | max|E| silent | max|E_silent - E_true| (relative), pulse window | same, whole interval | max|sigma_silent - sigma_true| (max|sigma_true|) |')
md('|---|---|---|---|---|---|---|---|')
for k, v in step4.items():
    if k.startswith('silent_from'):
        md('| %s | (%.2e, %.2e, %.2e) | %s | %.3e | %.3e | %.3e (%.2f) | %.3e (%.2f) | %.2e (%.2e) |' % (
            k.split('=')[1], *v['E_true_at_start'], fmt(v['silent_blowup_time']), v['maxE_true_after'],
            v['maxE_silent_after'], v['max_err_E_pulse_window'], v['rel_err_E_pulse_window'], v['max_err_E'],
            v['rel_err_E'], v['max_err_sigma'], v['maxsigma_true']))
md()
md('With the TRUE E(t) inserted, the theta and sigma equations (geodesic deviation / Raychaudhuri) reproduce the '
   'lattice: max|sigma_ODE - sigma_lattice| = %.2e, max|theta_ODE - theta_lattice| = %.2e; pointwise residuals '
   '(centred differences of the lattice time series) theta-eq %.2e, sigma-eq %.2e. The silent E-equation residual is '
   '%.2e, i.e. as large as dE/dt itself (max %.2e): the missing term (curl H) is the whole wave.' % (
       errS_true, errth_true, step4['true_E_supplied']['pointwise_residual_theta_eq'],
       step4['true_E_supplied']['pointwise_residual_sigma_eq'], step4['true_E_supplied']['pointwise_residual_E_eq'],
       step4['true_E_supplied']['max_dE_dt']))
md()

# ----------------------------------------------------------------------------------------
# Step 5: colliding pulses
# ----------------------------------------------------------------------------------------
md('## Step 5 - head-on collision of two pulses')
md()
md('Initial data: right-mover factor F(u)e^{+-beta(u)} with u = t - z - 6 (pulse centred at z=-6), left-mover '
   'F(v)e^{+-s beta(v)} with v = t + z - 6 (centred at z=+6); X = X_R X_L, Y = Y_R Y_L, L = 1; s = +1 aligned, '
   's = -1 opposite sign of beta in the second pulse (both collinear, so the metric stays diagonal). The product '
   'is an exact solution wherever one of the two factors is trivial, i.e. outside the future of the region where '
   'both pulses are non-zero. Ghost points carry this exact product data; they stay exact (to 1e-8) until the '
   'tail of the other pulse reaches the boundary.')
md()
md('Exact relations used as independent checks:')
md()
md('* Area law (Szekeres): R_xx/X^2 + R_yy/Y^2 = 0 implies that the transverse area XY obeys the flat 2D wave '
   'equation of the (t,z) metric, hence XY = F(s_R)^2 + F(s_L)^2 - 1, where s_R, s_L are the null labels of the '
   'two null rays through the event. In the code rays dz/dt = +1/L are launched from z = -6 - s at t = 0 and '
   'integrated through the numerical L; when a ray reaches z = 0 the prediction XY(t,0) = 2F(s)^2 - 1 is compared '
   'with the simulation (symmetric collision, s_L = s_R). XY(z=0) -> 0 is predicted where F(s*) = 1/sqrt(2), i.e. '
   'BEFORE either single-wave focal point (F = 0).')
md('* On the symmetry plane z = 0 all z-gradients of X, Y, L vanish, and the evolution equations give '
   '(XY)_tt/(XY) = L_tt/L with identical initial data, hence L(t,0) = X(t,0)Y(t,0) exactly. So the longitudinal '
   'stretch at the centre must collapse together with the transverse area.')
md('* Singularity diagnostics at z=0 (where B_ab = 0 by the reflection symmetry in the aligned case, so '
   'K^2 = K_x^2+K_y^2+K_z^2 = Kretschmann/8 is an invariant; the code also evaluates the Kretschmann scalar '
   'directly from the sympy Riemann tensor as a check). If X, Y, L ~ tau^(a_x,a_y,a_z) (tau = proper time to the '
   'singularity), Raychaudhuri fixes sum a = sum a^2 =: S, and p = Theta/theta = a/S. Because L = XY at z=0, L follows '
   'the second root a_z = 1 - q_z of its geodesic-deviation equation L_tt = -K_z L; the spacetime (Kasner) exponents '
   'are then q = (a_x, a_y, 1 - a_z), and a vacuum Kasner singularity requires sum q = sum q^2 = 1 and '
   'S^2 K/theta^2 = q(1-q). K ~ 1/tau^2 -> infinity means a curvature singularity; a mere caustic of the lattice '
   'has K bounded (as in Step 3).')
md('* Domains: "fixed-domain" = all points evolved, ghost points exact. "exact-layer tol=..." = in addition the exact '
   'product data are imposed on all points where one pulse factor is below tol (|v| or |u| beyond sqrt(ln(A/tol)) from '
   'the pulse centre), i.e. only the interaction region is evolved. Needed for A=0.3 because the single-wave caustic '
   'behind each incoming pulse reaches the boundary (t = 6 + u_c - Zmax = 7.84) before the centre collapses. The '
   'neglected tail (tol) is a modelling error, checked by varying tol.')
md()


def run_collision(A, sgn, N, zmax, tmax, tol=None, nray=24):
    wv = waves[A]
    wl = [(wv, 1, 6.0, 1.0), (wv, -1, 6.0, sgn)]
    mfn = None
    if tol is not None:
        wt = np.sqrt(np.log(A/tol))*W

        def mfn(t, z, wt=wt):
            return ((t + z - 6.0) < -wt) | ((t - z - 6.0) < -wt)
    lat = Lattice(N, zmax, wl, mask_fn=mfn)
    U = lat.initial()
    d0 = lat.diagnostics(U, 0.0)
    i0 = int(np.argmin(np.abs(lat.z)))
    assert abs(lat.z[i0]) < 1e-9
    # null rays for the area law
    Fs = lambda s: wv.FF(np.atleast_1d(np.asarray(s, float)))[0]
    # s* with F(s*) = 1/sqrt(2)  (bisection on the precomputed F)
    lo, hi = 0.0, wv.uc
    for _ in range(80):
        mid = 0.5*(lo + hi)
        lo, hi = (mid, hi) if Fs(mid)[0] > 2**-0.5 else (lo, mid)
    s_star = 0.5*(lo + hi)
    s_list = np.concatenate([np.linspace(-2.0, s_star, nray), [s_star]])
    zr = -6.0 - s_list
    ray = dict(z=zr.copy(), done=np.zeros(len(s_list), bool), t=np.full(len(s_list), np.nan),
               XYnum=np.full(len(s_list), np.nan))
    rec = {k: [] for k in ['t', 'K2max_int', 'zK2', 'K2max_all', 'XYLmin', 'X0', 'Y0', 'L0', 'Xt0', 'Yt0', 'Lt0',
                           'Kx0', 'Ky0', 'Kz0', 'Ldev', 'Lmax', 'CHmax', 'CMmax', 'CHrms_int', 'Xmin', 'zXmin',
                           'KRE0', 'KREmax']}
    snaps = []
    prev = {'t': 0.0, 'L': U[2].copy(), 'XY0': 1.0}
    events = {}
    thr_hits = {}

    def cb(t, U, step):
        dg = lat.diagnostics(U, t)
        K2 = dg['Kx']**2 + dg['Ky']**2 + dg['Kz']**2
        mk = lat.masked(t)
        free = np.ones(N, bool) if (mk is None or mk.all()) else ~mk
        inter = (np.abs(lat.z) <= max(t - 6.0, 0.0) + 2.0) & free
        rec['t'].append(t)
        K2i = np.where(inter, K2, -1.0)
        j = int(np.argmax(K2i))
        rec['K2max_int'].append(K2i[j] if inter.any() else 0.0); rec['zK2'].append(lat.z[j])
        rec['K2max_all'].append(np.max(K2[free]))
        rec['XYLmin'].append(np.min((U[0]*U[1]*U[2])[free]))
        for nm, k in [('X0', 0), ('Y0', 1), ('L0', 2), ('Xt0', 3), ('Yt0', 4), ('Lt0', 5)]:
            rec[nm].append(U[k, i0])
        rec['Kx0'].append(dg['Kx'][i0]); rec['Ky0'].append(dg['Ky'][i0]); rec['Kz0'].append(dg['Kz'][i0])
        rec['KRE0'].append(dg['KRE'][i0]); rec['KREmax'].append(np.max(np.abs(dg['KRE'][free])))
        rec['Ldev'].append(np.max(np.abs(U[2] - 1))); rec['Lmax'].append(np.max(U[2]))
        rec['CHmax'].append(np.max(np.abs(dg['CH'][free]))); rec['CMmax'].append(np.max(np.abs(dg['CM'][free])))
        rec['CHrms_int'].append(np.sqrt(np.mean(dg['CH'][inter]**2)) if inter.any() else 0.0)
        jx = int(np.argmin(np.where(free, U[0], np.inf)))
        rec['Xmin'].append(U[0, jx]); rec['zXmin'].append(lat.z[jx])
        jk = int(np.argmax(np.where(free, K2, -1.0)))
        for thr in [1e1, 1e2, 1e3, 1e4, 1e6]:
            if K2[jk] >= thr and thr not in thr_hits:
                thr_hits[thr] = dict(t=float(t), z=float(lat.z[jk]), X=float(U[0, jk]), Y=float(U[1, jk]),
                                     L=float(U[2, jk]), K=[float(dg['Kx'][jk]), float(dg['Ky'][jk]), float(dg['Kz'][jk])],
                                     CH_at=float(dg['CH'][jk]), CHmax=float(np.max(np.abs(dg['CH'][free]))),
                                     XY0=float(U[0, i0]*U[1, i0]), L0=float(U[2, i0]))
        # advance rays (Heun with L at old/new time)
        dtt = t - prev['t']
        act = ~ray['done']
        if act.any():
            z0 = ray['z'][act]
            L1 = np.interp(z0, lat.z, prev['L'])
            zp = z0 + dtt/L1
            L2 = np.interp(zp, lat.z, U[2])
            zn = z0 + 0.5*dtt*(1/L1 + 1/L2)
            XY0 = U[0, i0]*U[1, i0]
            idx = np.where(act)[0]
            for q, (za, zb) in zip(idx, zip(z0, zn)):
                if za < 0 <= zb:
                    f = -za/(zb - za)
                    ray['t'][q] = prev['t'] + f*dtt
                    ray['XYnum'][q] = prev['XY0'] + f*(XY0 - prev['XY0'])
                    ray['done'][q] = True
            ray['z'][act] = zn
        prev['t'], prev['L'], prev['XY0'] = t, U[2].copy(), U[0, i0]*U[1, i0]
        if step % max(1, (N - 1)//200) == 0:
            snaps.append((t, U[2].copy(), K2.copy()))

    def stop(t, U):
        mk = lat.masked(t)
        free = np.ones(N, bool) if (mk is None or mk.all()) else ~mk
        for k, nm in enumerate('XYL'):
            if np.min(U[k][free]) <= 0 and nm not in events:
                i = int(np.argmin(np.where(free, U[k], np.inf)))
                events[nm] = dict(t=float(t), z=float(lat.z[i]))
        if np.min(U[2][free]) < 1e-3:
            return 'L < 1e-3 at z=%.3f, t=%.6f' % (lat.z[np.argmin(np.where(free, U[2], np.inf))], t)
        if np.max(np.abs(U[:, free])) > 1e6:
            return 'max|U| > 1e6 at t=%.5f' % t
        return None
    cb(0.0, U, 0)
    U, t, status = evolve(lat, U, 0.0, tmax, every=1, callback=cb, stop=stop)
    rec = {k: np.array(v) for k, v in rec.items()}
    return dict(lat=lat, rec=rec, snaps=snaps, status=status, t_end=t, events=events, s_star=s_star, thr_hits=thr_hits,
                ray=dict(s=s_list, t=ray['t'], XYnum=ray['XYnum'], XYpred=2*Fs(s_list)**2 - 1),
                CH0=float(np.max(np.abs(d0['CH']))), CM0=float(np.max(np.abs(d0['CM']))))


def kasner_analysis(rec):
    th = np.stack([rec['Xt0']/rec['X0'], rec['Yt0']/rec['Y0'], rec['Lt0']/rec['L0']], 1)
    tht = th.sum(1)
    p = th/tht[:, None]
    K = np.stack([rec['Kx0'], rec['Ky0'], rec['Kz0']], 1)
    return p, (p**2).sum(1), K/tht[:, None]**2, tht


step5 = {}
coll_plot = {}
configs = [  # (A, sign, zmax, tol, list of h)
    (0.1, 1.0, 40.0, None, [0.2, 0.1, 0.05, 0.025]),
    (0.1, -1.0, 40.0, None, [0.2, 0.1, 0.05, 0.025]),
    (0.3, 1.0, 7.5, None, [0.05, 0.025, 0.0125]),
    (0.3, 1.0, 7.5, 1e-4, [0.05, 0.025, 0.0125, 0.00625]),
    (0.3, 1.0, 7.5, 1e-6, [0.025, 0.0125]),
    (0.3, 1.0, 7.5, 1e-9, [0.0125]),
    (0.3, -1.0, 7.5, 1e-4, [0.05, 0.025, 0.0125, 0.00625]),
]
for A, sgn, zmax, tol, hs in configs:
    wv = waves[A]
    key = 'A=%.1f,%s,%s' % (A, 'aligned' if sgn > 0 else 'opposite',
                            'fixed-domain' if tol is None else 'exact-layer tol=%g' % tol)
    step5[key] = {}
    runs = {}
    tmax = 6.0 + zmax
    for h in hs:
        N = int(round(2*zmax/h)) + 1
        tt0 = time.time()
        r = run_collision(A, sgn, N, zmax, tmax, tol=tol)
        runs[N] = r
        rec = r['rec']
        p, sp2, Kn, tht = kasner_analysis(rec)
        res = dict(h=r['lat'].h, N=N, zmax=zmax, tol=tol, status=r['status'], t_end=float(r['t_end']),
                   events=r['events'], CH0=r['CH0'], CM0=r['CM0'], s_star=r['s_star'],
                   K2_threshold_hits={'%g' % k: v for k, v in r['thr_hits'].items()},
                   max_abs_L0_minus_XY0=float(np.max(np.abs(rec['L0'] - rec['X0']*rec['Y0']))),
                   runtime_s=time.time() - tt0)
        for tq in [6.0, 8.0, 10.0, 15.0, 20.0, 25.0, 30.0, 32.0]:
            j = np.searchsorted(rec['t'], tq)
            if j < len(rec['t']) and rec['t'][j] - tq < 0.05:
                res['t=%g' % tq] = dict(K2max_int=float(rec['K2max_int'][j]), XY0=float(rec['X0'][j]*rec['Y0'][j]),
                                        L0=float(rec['L0'][j]), Ldev=float(rec['Ldev'][j]), Lmax=float(rec['Lmax'][j]),
                                        CHmax=float(rec['CHmax'][j]), CHrms_int=float(rec['CHrms_int'][j]),
                                        K2_0=float(rec['Kx0'][j]**2 + rec['Ky0'][j]**2 + rec['Kz0'][j]**2))
        # samples by the value of L(z=0) on the way to the singularity
        bylevel = {}
        for lev in [0.5, 0.2, 0.1, 0.05, 0.02, 0.01, 0.005, 0.002]:
            j = np.where((rec['L0'] <= lev) & (rec['L0'] > 0) & (rec['CHmax'] < 1.0))[0]
            if len(j):
                j = j[0]
                # Kasner reinterpretation: lattice exponents a = S p (S = 1/sum p^2, so that Raychaudhuri holds for
                # power laws); spacetime Kasner exponents q = (a_x, a_y, 1 - a_z) (L follows the other root of the
                # z geodesic-deviation equation, forced by L = XY at z=0); vacuum Kasner needs sum q = sum q^2 = 1
                S_ = 1.0/sp2[j]
                a_ = S_*p[j]
                q_ = np.array([a_[0], a_[1], 1 - a_[2]])
                bylevel['L0=%g' % lev] = dict(t=float(rec['t'][j]), K2_0=float(rec['Kx0'][j]**2 + rec['Ky0'][j]**2 + rec['Kz0'][j]**2),
                                              KRE0=float(rec['KRE0'][j]), KREmax=float(rec['KREmax'][j]),
                                              K2max_int=float(rec['K2max_int'][j]), XY0=float(rec['X0'][j]*rec['Y0'][j]),
                                              p=p[j].tolist(), sum_p2=float(sp2[j]), K_over_theta2=Kn[j].tolist(),
                                              p1mp=(p[j]*(1 - p[j])).tolist(), CHmax=float(rec['CHmax'][j]),
                                              S=float(S_), q=q_.tolist(), sum_q=float(q_.sum()), sum_q2=float((q_**2).sum()),
                                              q1mq=(q_*(1 - q_)).tolist(), S2_K_over_theta2=(S_**2*Kn[j]).tolist(),
                                              t_sing_est=float(rec['t'][j] + S_/abs(tht[j])),
                                              CHrms_int=float(rec['CHrms_int'][j]))
        res['by_L0'] = bylevel
        l_ = len(rec['t']) - 1
        res['last'] = dict(t=float(rec['t'][l_]), K2max_int=float(rec['K2max_int'][l_]), zK2=float(rec['zK2'][l_]),
                           K2max_all=float(rec['K2max_all'][l_]), XYLmin=float(rec['XYLmin'][l_]),
                           XY0=float(rec['X0'][l_]*rec['Y0'][l_]), L0=float(rec['L0'][l_]), Ldev=float(rec['Ldev'][l_]),
                           Lmax=float(rec['Lmax'][l_]), CHmax=float(rec['CHmax'][l_]), CHrms_int=float(rec['CHrms_int'][l_]),
                           Xmin=float(rec['Xmin'][l_]), zXmin=float(rec['zXmin'][l_]),
                           K_at_0=[float(rec['Kx0'][l_]), float(rec['Ky0'][l_]), float(rec['Kz0'][l_])],
                           p=p[l_].tolist(), sum_p2=float(sp2[l_]))
        ry = r['ray']
        ok = np.isfinite(ry['t'])
        res['area_law'] = dict(n_rays_arrived=int(ok.sum()), n_rays=int(len(ok)),
                               max_abs_diff=float(np.max(np.abs(ry['XYnum'][ok] - ry['XYpred'][ok]))) if ok.any() else None,
                               t_pred_XY0_zero=float(ry['t'][-1]) if ok[-1] else None)
        step5[key][N] = res
        print(key, N, res['status'], 'L0-XY0', res['max_abs_L0_minus_XY0'], res['area_law'], res['runtime_s'], flush=True)
    coll_plot[key] = runs
OUT['step5'] = {k: {str(N): v for N, v in d.items()} for k, d in step5.items()}

for key, d in step5.items():
    md('### %s' % key)
    md()
    md('| N | h | initial max|C_H|, max|C_M| | stop reason | t_end | max|L(0)-XY(0)| | area law: rays arrived, max|XY_num - XY_pred| | predicted t(XY(0)=0) from ray s* | last: L(0) | XY(0) | K^2 at z=0 | max K^2 (int. region) at z | max|C_H| | rms C_H (int.) | max L |')
    md('|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|')
    for N, r in d.items():
        l_ = r['last']; al = r['area_law']
        md('| %d | %.4g | %.1e, %.1e | %s | %.5f | %.1e | %d/%d, %s | %s | %.3e | %.3e | %.3e | %.3e at %.2f | %.2e | %.2e | %.3f |' % (
            N, r['h'], r['CH0'], r['CM0'], r['status'], r['t_end'], r['max_abs_L0_minus_XY0'], al['n_rays_arrived'],
            al['n_rays'], fmt(al['max_abs_diff']), fmt(al['t_pred_XY0_zero']), l_['L0'], l_['XY0'],
            sum(k*k for k in l_['K_at_0']), l_['K2max_int'], l_['zK2'], l_['CHmax'], l_['CHrms_int'], l_['Lmax']))
    md()
    md('First non-positive X / Y / L among evolved points: ' + '; '.join('N=%d: %s' % (N, r['events'] or 'none') for N, r in d.items()))
    md()
    md('First time the maximum of K^2 = K_x^2+K_y^2+K_z^2 over evolved points exceeds a threshold, where, and the state there:')
    md()
    md('| N | threshold | t | z | X | Y | L | (K_x,K_y,K_z) | C_H there | max|C_H| | XY(z=0) | L(z=0) |')
    md('|---|---|---|---|---|---|---|---|---|---|---|---|')
    for N, r in d.items():
        for thr, v in r['K2_threshold_hits'].items():
            md('| %d | %s | %.5f | %.3f | %.3e | %.3e | %.3e | (%.2e, %.2e, %.2e) | %.1e | %.1e | %.3e | %.4f |' % (
                N, thr, v['t'], v['z'], v['X'], v['Y'], v['L'], *v['K'], v['CH_at'], v['CHmax'], v['XY0'], v['L0']))
    md()
    md('Approach to the centre singularity, sampled when L(z=0) first drops below a level (K^2 = K_x^2+K_y^2+K_z^2 at z=0; '
       'p = Theta/theta; Kasner prediction K_i/theta^2 = p_i(1-p_i)):')
    md()
    md('| N | L(0) level | t | K^2(z=0) | Kretschmann/8 at z=0 | max|Kretschmann| (evolved) | XY(0) | p = Theta/theta | sum p^2 | K/theta^2 | Kasner q = (a_x, a_y, 1-a_z) | sum q, sum q^2 | q(1-q) | S^2 K/theta^2 | t_sing estimate | rms C_H (int.) |')
    md('|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|')
    for N, r in d.items():
        for lev, v in r['by_L0'].items():
            md('| %d | %s | %.5f | %.4e | %.4e | %.3e | %.3e | (%.3f, %.3f, %.3f) | %.4f | (%.4f, %.4f, %.4f) | (%.3f, %.3f, %.3f) | %.3f, %.3f | (%.3f, %.3f, %.3f) | (%.3f, %.3f, %.3f) | %.4f | %.1e |' % (
                N, lev.split('=')[1], v['t'], v['K2_0'], v['KRE0']/8, v['KREmax'], v['XY0'], *v['p'], v['sum_p2'],
                *v['K_over_theta2'], *v['q'], v['sum_q'], v['sum_q2'], *v['q1mq'], *v['S2_K_over_theta2'],
                v['t_sing_est'], v['CHrms_int']))
    md()

# ----------------------------------------------------------------------------------------
# Plots
# ----------------------------------------------------------------------------------------
# (1) K_x spacetime diagram
snaps, zgrid, tl3 = kx_store
tsn = np.array([s[0] for s in snaps])
KX = np.array([s[1] for s in snaps])
fig, ax = plt.subplots(1, 2, figsize=(12, 5))
vm = np.nanpercentile(np.abs(KX[np.isfinite(KX)]), 99.5)
im = ax[0].pcolormesh(zgrid, tsn, np.clip(KX, -vm, vm), cmap='RdBu_r', vmin=-vm, vmax=vm, shading='auto')
ax[0].plot(zgrid, zgrid + waves[0.2].uc, 'k--', lw=1, label='u = u_c (caustic; reaches z=-10 at t=10.43)')
ax[0].set_ylim(tsn[0], tsn[-1]); ax[0].set_xlabel('z (comoving label)'); ax[0].set_ylabel('t (proper time)')
ax[0].set_title('K_x(t,z) = -X_tt/X, single wave A=0.2, N=801')
ax[0].legend(loc='upper left')
plt.colorbar(im, ax=ax[0])
XS = np.array([s[2] for s in snaps])
im2 = ax[1].pcolormesh(zgrid, tsn, XS, cmap='viridis', shading='auto')
ax[1].plot(zgrid, zgrid + waves[0.2].uc, 'w--', lw=1)
ax[1].set_ylim(tsn[0], tsn[-1]); ax[1].set_xlabel('z'); ax[1].set_title('X(t,z) (transverse stretch)')
plt.colorbar(im2, ax=ax[1])
plt.tight_layout(); plt.savefig(os.path.join(RES, 'exp4_kx_spacetime.png'), dpi=120); plt.close()

# (2) convergence / constraints / noise
fig, ax = plt.subplots(2, 2, figsize=(12, 9))
for N, r in conv_fig_data[0.2].items():
    ax[0, 0].semilogy(r['t'], r['err'], label='N=%d' % N)
    ax[0, 1].semilogy(r['t'], r['CH'], label='C_H N=%d' % N)
    ax[0, 1].semilogy(r['t'], r['CM'], ':', label='C_M N=%d' % N)
ax[0, 0].set_title('A=0.2: max error vs exact (6 fields)'); ax[0, 0].set_xlabel('t'); ax[0, 0].legend()
ax[0, 1].set_title('A=0.2: rms constraints'); ax[0, 1].set_xlabel('t'); ax[0, 1].legend(fontsize=7)
for N, r in noise[(0.2, 'all')].items():
    ax[1, 0].semilogy(r['rec']['t'], r['rec']['Ed'], label='Ed, noise all, N=%d' % N)
    ax[1, 0].semilogy(r['rec']['t'], r['rec']['Ed_far'], ':', color=ax[1, 0].lines[-1].get_color(), label='Ed far (z>-3)')
for N, r in noise[(0.0, 'Lt')].items():
    ax[1, 1].semilogy(r['rec']['t'], r['rec']['Ed'], label='flat, L_t noise, N=%d' % N)
for N, r in noise[(0.2, 'Lt')].items():
    ax[1, 1].semilogy(r['rec']['t'], r['rec']['Ed'], ':', label='A=0.2, L_t noise, N=%d' % N)
ax[1, 0].set_title('noise 1e-10 (all fields), A=0.2: energy-norm of difference'); ax[1, 0].legend(fontsize=7); ax[1, 0].set_xlabel('t')
ax[1, 1].set_title('noise only in L_t: energy-norm of difference'); ax[1, 1].legend(fontsize=7); ax[1, 1].set_xlabel('t')
plt.tight_layout(); plt.savefig(os.path.join(RES, 'exp4_convergence_constraints.png'), dpi=120); plt.close()

# (3) silent vs true
fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
for k, lab in enumerate(['K_x', 'K_y', 'K_z']):
    ax[0].plot(ts, Et[:, k], label='true %s (lattice)' % lab)
cols = ['C3', 'C4', 'C5']
for (ts0, (tg_, ys_)), c in zip(silent_runs.items(), cols):
    ax[0].plot(tg_, ys_[:, 4], '--', color=c, label='silent K_x from t=%.1f' % ts0)
ax[0].set_xlim(Z0 - 3, Z0 + 3); ax[0].set_ylim(-0.6, 0.6); ax[0].set_xlabel('t')
ax[0].set_title('tidal tensor at z=%g: true vs silent ODE (y clipped; silent run from t=2.5 blows up at t~6)' % Z0, fontsize=9)
ax[0].legend(fontsize=7)
for k in range(2):
    ax[1].plot(ts, sg_t[:, k], label='true sigma_%s' % 'xy'[k])
tg_, ys_ = silent_runs[Z0 - 2.5]
ax[1].plot(tg_, ys_[:, 1], '--', label='silent sigma_x (from t=%.1f)' % (Z0 - 2.5))
ax[1].plot(tg_, ys_[:, 2], '--', label='silent sigma_y (from t=%.1f)' % (Z0 - 2.5))
ax[1].set_ylim(-0.4, 0.4)
ax[1].plot(tg, ys_true[:, 1], ':', lw=2, label='theta/sigma eqs with TRUE E: sigma_x')
ax[1].set_xlim(Z0 - 3, 8); ax[1].set_xlabel('t'); ax[1].set_title('shear'); ax[1].legend(fontsize=7)
plt.tight_layout(); plt.savefig(os.path.join(RES, 'exp4_silent_vs_true.png'), dpi=120); plt.close()

# (4) collision
fig, ax = plt.subplots(2, 3, figsize=(18, 10))
for col, key in enumerate(['A=0.1,aligned,fixed-domain', 'A=0.3,aligned,exact-layer tol=0.0001']):
    runs = coll_plot[key]
    Nf = sorted(runs)[-2] if len(runs) > 2 else max(runs)
    r = runs[Nf]
    tsn = np.array([s[0] for s in r['snaps']]); Ls = np.array([s[1] for s in r['snaps']])
    zz_ = r['lat'].z
    sel = np.abs(zz_) <= (12 if col == 0 else 7.5)
    im = ax[0, col].pcolormesh(zz_[sel], tsn, np.clip(Ls[:, sel], 0, 3), cmap='magma', shading='auto')
    plt.colorbar(im, ax=ax[0, col]); ax[0, col].set_title('L(t,z), %s, N=%d' % (key, Nf), fontsize=9)
    ax[0, col].set_xlabel('z'); ax[0, col].set_ylabel('t')
    for N, rr in sorted(runs.items()):
        q = rr['rec']
        l, = ax[1, col].semilogy(q['t'], q['Kx0']**2 + q['Ky0']**2 + q['Kz0']**2, label='K^2 at z=0, N=%d' % N)
        ax[1, col].semilogy(q['t'], q['K2max_all'], ':', color=l.get_color(), lw=0.8)
    q = runs[max(runs)]['rec']
    ax[1, col].semilogy(q['t'], q['X0']*q['Y0']*q['L0'], 'k--', label='XYL at z=0 (finest)')
    ax[1, col].semilogy(q['t'], q['CHmax'] + 1e-16, 'g-.', label='max|C_H| (finest)')
    ax[1, col].set_xlabel('t'); ax[1, col].set_title('%s: K^2 (solid z=0, dotted max over grid)' % key, fontsize=9)
    ax[1, col].legend(fontsize=7); ax[1, col].set_ylim(1e-12, 1e12)
    ax[1, col].set_xlim(4 if col == 0 else 4, q['t'][-1] + 0.2)
for key, mk_ in [('A=0.1,aligned,fixed-domain', 'o'), ('A=0.3,aligned,exact-layer tol=0.0001', 's')]:
    r = coll_plot[key][max(coll_plot[key])]
    ry = r['ray']
    ax[0, 2].plot(ry['t'], ry['XYpred'], mk_, mfc='none', label='%s: 2F(s)^2-1 (ray arrival)' % key)
    ax[0, 2].plot(r['rec']['t'], r['rec']['X0']*r['rec']['Y0'], '-', lw=1, label='%s: XY(t,0) numerical' % key)
    for N, rr in sorted(coll_plot[key].items()):
        q = rr['rec']
        ax[1, 2].loglog(q['L0'], q['Kx0']**2 + q['Ky0']**2 + q['Kz0']**2, label='%s N=%d' % (key.split(',')[0], N))
ax[0, 2].set_xlabel('t'); ax[0, 2].set_ylabel('XY at z=0'); ax[0, 2].set_title('area law check at z=0', fontsize=9)
ax[0, 2].legend(fontsize=6)
ax[1, 2].invert_xaxis(); ax[1, 2].set_xlabel('L(t, z=0) (= XY there)'); ax[1, 2].set_ylabel('K^2 at z=0')
ax[1, 2].set_title('curvature vs collapse at the centre (K^2 ~ L^-3 expected for Kasner q_z=-1/3)', fontsize=9)
ax[1, 2].set_ylim(1e-8, 1e10); ax[1, 2].legend(fontsize=6)
plt.tight_layout(); plt.savefig(os.path.join(RES, 'exp4_collision.png'), dpi=110); plt.close()

OUT['runtime_s'] = time.time() - T0
md('Runtime: %.1f s.' % OUT['runtime_s'])


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, float)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.ndarray):
        return clean(o.tolist())
    return o


with open(os.path.join(RES, 'exp4_results.json'), 'w') as f:
    json.dump(clean(OUT), f, indent=1)
with open(os.path.join(RES, 'exp4_summary.md'), 'w') as f:
    f.write('\n'.join(MD) + '\n')
print('done', OUT['runtime_s'])
