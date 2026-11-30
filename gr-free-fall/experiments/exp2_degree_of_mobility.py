#!/usr/bin/env python3
"""
Experiment 2: projective degree of mobility from the projective structure alone.

For each spacetime we compute the Taylor jets at a generic point x0 of the Thomas
projective symbols Pi^a_bc (from the metric, via truncated multivariate power-series
arithmetic; the metric is only used to *produce* Pi), and then solve the
Eastwood-Matveev linear system

  E_a^{bc} = D_a s^{bc} - 1/5 (delta_a^b D_d s^{dc} + delta_a^c D_d s^{db}) = 0,
  D_a s^{bc} = d_a s^{bc} + Pi^b_ad s^{dc} + Pi^c_ad s^{bd}

for polynomial s^{bc} of degree <= N, imposing E = 0 through order N-1. The rank
r_N of the projection of the solution space K_N onto 2-jets (150 lowest coefficients)
is computed (a) in floating point (dense SVD, user coordinates) and (b) exactly over
GF(p) (rational coordinates/points, Gaussian elimination), for N = 2..7.

Also: m=1 metric reconstruction, FLRW span check, and the symbolic FLRW analysis
(second Sinjukov solution, projectively equivalent metric, its effective fluid).

Outputs: results/exp2_results.json, results/exp2_summary.md
"""
import os
# multithreaded BLAS was found to oversubscribe badly on this machine (SVD 15x slower)
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import itertools
import json
import sys
import time
from fractions import Fraction as Fr
from math import comb, factorial

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sps
import sympy as sp

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
os.makedirs(RES, exist_ok=True)

NV = 4
NMAX = int(os.environ.get("EXP2_NMAX", 7))         # max polynomial degree of sigma
NEXACT = int(os.environ.get("EXP2_NEXACT", 7))     # max N for the GF(p) cross-check
PRIME = 536870909                                   # prevprime(2**29): keeps int64 sums safe
REL_TOL = 1e-8                                      # fixed rank threshold (relative to s_max)


def log(*a):
    print(*a, flush=True)


# =========================================================== monomial tables
MONS = [m for d in range(NMAX + 1) for m in sorted(
    (c for c in itertools.product(range(d + 1), repeat=NV) if sum(c) == d), reverse=True)]
MIDX = {m: i for i, m in enumerate(MONS)}
MDEG = np.array([sum(m) for m in MONS])
NMON = len(MONS)


def nmon(d):                       # number of monomials of degree <= d
    return comb(d + NV, NV)


# pair table for products (deg sum <= NMAX)
_I, _J, _K = [], [], []
for i, mi in enumerate(MONS):
    for j, mj in enumerate(MONS):
        if MDEG[i] + MDEG[j] <= NMAX:
            _I.append(i); _J.append(j); _K.append(MIDX[tuple(a + b for a, b in zip(mi, mj))])
PI_, PJ_, PK_ = map(np.array, (_I, _J, _K))
SUMMAT = sps.csr_matrix((np.ones(len(PK_), dtype=np.int64), (np.arange(len(PK_)), PK_)),
                        shape=(len(PK_), NMON))
# derivative tables: (d_a f)[k] = (k_a+1) f[k+e_a]
DSRC = np.zeros((NV, NMON), dtype=np.int64)
DFAC = np.zeros((NV, NMON), dtype=np.int64)
for a in range(NV):
    for k, m in enumerate(MONS):
        if MDEG[k] < NMAX:
            mm = list(m); mm[a] += 1
            DSRC[a, k] = MIDX[tuple(mm)]; DFAC[a, k] = m[a] + 1


# =========================================================== fields
class FloatField:
    name = "float"
    dtype = np.float64

    def const(self, c):
        return float(c)

    def norm(self, x):
        return x

    def inv(self, c):
        return 1.0 / c

    def matinv(self, A):
        return np.linalg.inv(A)


class ModField:
    name = "modp"
    dtype = np.int64

    def __init__(self, p):
        self.p = p

    def const(self, c):
        c = Fr(c)
        return (c.numerator % self.p) * pow(c.denominator % self.p, -1, self.p) % self.p

    def norm(self, x):
        return np.mod(x, self.p)

    def inv(self, c):
        return pow(int(c) % self.p, -1, self.p)

    def matinv(self, A):
        p = self.p
        n = A.shape[0]
        Mx = [[int(A[i, j]) % p for j in range(n)] + [int(i == j) for j in range(n)] for i in range(n)]
        for c in range(n):
            piv = next(r for r in range(c, n) if Mx[r][c] % p)
            Mx[c], Mx[piv] = Mx[piv], Mx[c]
            iv = pow(Mx[c][c], -1, p)
            Mx[c] = [x * iv % p for x in Mx[c]]
            for r in range(n):
                if r != c and Mx[r][c]:
                    fct = Mx[r][c]
                    Mx[r] = [(x - fct * y) % p for x, y in zip(Mx[r], Mx[c])]
        return np.array([row[n:] for row in Mx], dtype=np.int64)


# =========================================================== series algebra
def smul(F, a, b):
    """Product of series arrays a(...,NMON), b(...,NMON) (broadcast leading dims)."""
    prod = F.norm(a[..., PI_] * b[..., PJ_])
    sh = prod.shape
    flat = prod.reshape(-1, sh[-1])
    out = np.asarray(SUMMAT.T @ flat.T).T
    return F.norm(out.reshape(sh[:-1] + (NMON,)))


def matmul_series(F, A, B):
    """(4x4 of series) @ (4x4 of series)."""
    n = A.shape[0]
    out = np.zeros((n, B.shape[1], NMON), dtype=F.dtype)
    for k in range(n):
        out = F.norm(out + smul(F, A[:, k, None, :], B[None, k, :, :]))
    return out


def sderiv(F, f, a):
    out = F.norm(f[..., DSRC[a]] * DFAC[a])
    out[..., MDEG >= NMAX] = 0
    return out


class S:
    """Truncated multivariate power series with overloaded arithmetic."""

    def __init__(self, F, c):
        self.F, self.c = F, c

    @staticmethod
    def const(F, v):
        c = np.zeros(NMON, dtype=F.dtype); c[0] = F.const(v); return S(F, c)

    def _co(self, o):
        return o if isinstance(o, S) else S.const(self.F, o)

    def __add__(self, o):
        return S(self.F, self.F.norm(self.c + self._co(o).c))
    __radd__ = __add__

    def __neg__(self):
        return S(self.F, self.F.norm(-self.c))

    def __sub__(self, o):
        return self + (-self._co(o))

    def __rsub__(self, o):
        return self._co(o) - self

    def __mul__(self, o):
        if not isinstance(o, S):
            return S(self.F, self.F.norm(self.c * self.F.const(o)))
        return S(self.F, smul(self.F, self.c, o.c))
    __rmul__ = __mul__

    def inverse(self):
        F = self.F
        c0 = self.c[0]
        ic0 = F.inv(c0)
        h = S(F, F.norm(self.c * ic0)); h.c[0] = 0          # self = c0 (1 + h)
        res = S.const(F, 1); term = S.const(F, 1)
        for _ in range(NMAX):
            term = -(term * h); res = res + term
        return S(F, F.norm(res.c * ic0))

    def __truediv__(self, o):
        return self * self._co(o).inverse()

    def __rtruediv__(self, o):
        return self._co(o) * self.inverse()

    def __pow__(self, q):
        F = self.F
        if isinstance(q, int):
            if q < 0:
                return (self ** (-q)).inverse()
            res = S.const(F, 1)
            for _ in range(q):
                res = res * self
            return res
        q = Fr(q) if not isinstance(q, float) else q
        c0 = self.c[0]
        if F.name == "modp":
            assert c0 == 1, "non-integer power needs unit constant term mod p"
            pref = 1
        else:
            pref = float(c0) ** float(q)
        h = S(F, F.norm(self.c * F.inv(c0))); h.c[0] = 0
        res = S.const(F, 1); hk = S.const(F, 1); binom = Fr(1) if not isinstance(q, float) else 1.0
        for k in range(1, NMAX + 1):
            binom = binom * (q - (k - 1)) / k
            hk = hk * h
            res = res + hk * binom
        return res * pref if F.name == "float" else res


def s_exp(x):
    F = x.F
    c0 = x.c[0]
    if F.name == "modp":
        assert c0 == 0
        pref = 1
    else:
        pref = np.exp(c0)
    h = S(F, x.c.copy()); h.c[0] = 0
    res = S.const(F, 1); hk = S.const(F, 1)
    for k in range(1, NMAX + 1):
        hk = hk * h
        res = res + hk * Fr(1, factorial(k))
    return res * pref if F.name == "float" else res


def s_sincos(x):
    F = x.F
    assert F.name == "float"
    c0 = x.c[0]
    h = S(F, x.c.copy()); h.c[0] = 0
    sh = S.const(F, 0); ch = S.const(F, 1); hk = S.const(F, 1)
    for k in range(1, NMAX + 1):
        hk = hk * h
        coef = 1.0 / factorial(k)
        if k % 2 == 1:
            sh = sh + hk * (coef * (-1) ** ((k - 1) // 2))
        else:
            ch = ch + hk * (coef * (-1) ** (k // 2))
    return sh * np.cos(c0) + ch * np.sin(c0), ch * np.cos(c0) - sh * np.sin(c0)


def s_sin(x):
    return s_sincos(x)[0]


def s_cos(x):
    return s_sincos(x)[1]


def coord_series(F, x0, L):
    xs = []
    for i in range(NV):
        c = np.zeros(NMON, dtype=F.dtype)
        c[0] = F.const(x0[i])
        e = [0] * NV; e[i] = 1
        c[MIDX[tuple(e)]] = F.const(L[i])
        xs.append(S(F, c))
    return xs


# =========================================================== geometry from series
def metric_series(F, case, exact):
    x0 = case["x0_exact"] if exact else case["x0"]
    L = case["L"]
    xs = coord_series(F, x0, L)
    gfun = case["g_exact"] if exact else case["g"]
    gx = gfun(F, xs)                                      # 4x4 of S or numbers (in x coords)
    G = np.zeros((NV, NV, NMON), dtype=F.dtype)
    for i in range(NV):
        for j in range(NV):
            e = gx[i][j]
            e = e if isinstance(e, S) else S.const(F, e)
            G[i, j] = F.norm(e.c * F.const(Fr(L[i]) * Fr(L[j])))  # y-coordinates
    return G


def christoffel_pi(F, G):
    g0inv = F.matinv(G[:, :, 0])
    H = G.copy(); H[:, :, 0] = 0
    g0i = np.zeros((NV, NV, NMON), dtype=F.dtype); g0i[:, :, 0] = g0inv
    X = F.norm(-matmul_series(F, g0i, H))
    Ginv = g0i.copy(); term = g0i.copy()
    for _ in range(NMAX):
        term = matmul_series(F, X, term)
        Ginv = F.norm(Ginv + term)
    dG = np.stack([sderiv(F, G, a) for a in range(NV)])           # dG[c, a, b] = d_c g_ab
    # Gamma_{d bc} lower = 1/2 (d_b g_dc + d_c g_db - d_d g_bc)
    low = np.zeros((NV, NV, NV, NMON), dtype=F.dtype)
    for d in range(NV):
        for b in range(NV):
            for c in range(NV):
                low[d, b, c] = F.norm(dG[b, d, c] + dG[c, d, b] - dG[d, b, c])
    half = F.const(Fr(1, 2))
    Gam = np.zeros((NV, NV, NV, NMON), dtype=F.dtype)
    for a in range(NV):
        for d in range(NV):
            Gam[a] = F.norm(Gam[a] + smul(F, Ginv[a, d][None, None, :], low[d]))
    Gam = F.norm(Gam * half)
    tr = F.norm(np.einsum("ddc...->c...", Gam) if F.name == "float" else
                sum(Gam[d, d] for d in range(NV)))
    fifth = F.const(Fr(1, 5))
    Pi = Gam.copy()
    for a in range(NV):
        Pi[a, a, :] = F.norm(Pi[a, a, :] - tr * fifth)
        Pi[a, :, a] = F.norm(Pi[a, :, a] - tr * fifth)
    return Pi, Ginv


# =========================================================== linear system
PAIRS = [(b, c) for b in range(NV) for c in range(b, NV)]
PIDX = {}
for k, (b, c) in enumerate(PAIRS):
    PIDX[(b, c)] = PIDX[(c, b)] = k


def assemble(F, Pi, N):
    """Return E as sparse matrix (rows: (a,pair,gamma) gamma deg<=N-1; cols: (pair, alpha) deg<=N)."""
    nu = nmon(N); ne = nmon(N - 1)
    ncol = 10 * nu
    rows, cols, vals = [], [], []

    def trow(a, b, c, gam):            # row index of T_a^{bc} at gamma
        return ((a * NV + b) * NV + c) * ne + gam
    gam = np.arange(ne)
    for a in range(NV):
        for b in range(NV):
            for c in range(NV):
                # derivative term
                rows.append(trow(a, b, c, gam)); cols.append(PIDX[(b, c)] * nu + DSRC[a, :ne])
                vals.append(DFAC[a, :ne].astype(F.dtype) if F.name == "modp" else DFAC[a, :ne].astype(float))
    sel = MDEG[PK_] <= N - 1
    pi_i, s_j, g_k = PI_[sel], PJ_[sel], PK_[sel]
    for a in range(NV):
        for b in range(NV):
            for c in range(NV):
                for d in range(NV):
                    # Pi^b_ad s^{dc}
                    v = Pi[b, a, d][pi_i]
                    nz = v != 0
                    rows.append(trow(a, b, c, g_k[nz])); cols.append(PIDX[(d, c)] * nu + s_j[nz]); vals.append(v[nz])
                    v = Pi[c, a, d][pi_i]
                    nz = v != 0
                    rows.append(trow(a, b, c, g_k[nz])); cols.append(PIDX[(b, d)] * nu + s_j[nz]); vals.append(v[nz])
    rows = np.concatenate(rows); cols = np.concatenate(cols); vals = np.concatenate(vals)
    T = sps.csr_matrix((vals, (rows, cols)), shape=(64 * ne, ncol))
    if F.name == "modp":
        T.data = np.mod(T.data, F.p)
    # projector to E_a^{(bc)}
    fifth = F.const(Fr(-1, 5)) if F.name == "modp" else -0.2
    pr, pc, pv = [], [], []
    erow = 0
    for a in range(NV):
        for (b, c) in PAIRS:
            for gi in range(ne):
                r = (a * 10 + PIDX[(b, c)]) * ne + gi
                pr.append(r); pc.append(trow(a, b, c, gi)); pv.append(1)
                for d in range(NV):
                    if a == b:
                        pr.append(r); pc.append(trow(d, d, c, gi)); pv.append(fifth)
                    if a == c:
                        pr.append(r); pc.append(trow(d, d, b, gi)); pv.append(fifth)
    P = sps.csr_matrix((np.array(pv, dtype=F.dtype), (pr, pc)), shape=(40 * ne, 64 * ne))
    E = (P @ T).tocsr()
    if F.name == "modp":
        E.data = np.mod(E.data, F.p)
    return E


def low_cols(N):
    """Column indices of coefficients of degree <= 2 (the 150 'lowest')."""
    nu = nmon(N)
    return np.array([p * nu + k for p in range(10) for k in range(nmon(2))])


def gf_rank_split(A, p, split):
    """Row-echelon over GF(p); columns [0,split) processed first. Returns (rank, rank of first block)."""
    A = A.copy()
    m, n = A.shape
    r = 0
    rank_high = None
    for j in range(n):
        if j == split:
            rank_high = r
        if r == m:
            break
        nz = np.flatnonzero(A[r:, j])
        if nz.size == 0:
            continue
        piv = r + nz[0]
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        iv = pow(int(A[r, j]), -1, p)
        A[r, j:] = A[r, j:] * iv % p
        below = r + 1 + np.flatnonzero(A[r + 1:, j])
        if below.size:
            fcol = A[below, j][:, None]
            A[below, j:] = (A[below, j:] - fcol * A[r, j:]) % p
        r += 1
    if rank_high is None:
        rank_high = r
    return r, rank_high


def float_analysis(E, N):
    A = E.toarray()
    t = time.time()
    U, s, Vt = sla.svd(A, full_matrices=False, lapack_driver="gesdd")
    smax = s[0]
    thr = REL_TOL * smax
    null = s < thr
    dimK = int(null.sum())
    s_zero_max = float(s[null].max() / smax) if dimK else None
    s_nz_min = float(s[~null].min() / smax)
    K = Vt[null].T                           # orthonormal kernel basis
    lc = low_cols(N)
    if dimK:
        sp_ = sla.svdvals(K[lc, :])
        rN = int((sp_ > REL_TOL * max(sp_.max(), 1e-300)).sum()) if sp_.max() > 1e-12 else 0
        proj_sv = sp_.tolist()
    else:
        rN, proj_sv = 0, []
    return dict(N=N, shape=list(A.shape), dimK=dimK, r_N=rN,
                s_rel_largest_zero=s_zero_max, s_rel_smallest_nonzero=s_nz_min,
                gap=(s_nz_min / s_zero_max) if dimK and s_zero_max > 0 else None,
                bottom_singular_values_rel=[float(x) for x in (s[::-1][:dimK + 4] / smax)],
                proj_singular_values=[float(x) for x in proj_sv],
                svd_seconds=time.time() - t), K


# =========================================================== cases
def schw_g(Mass=1, Lam=0):
    def g(F, x):
        t, r, th, ph = x
        f = 1 - 2 * Mass / r - (Lam / 3) * r * r if Lam else 1 - 2 * Mass / r
        s2 = s_sin(th) ** 2
        return [[-f, 0, 0, 0], [0, 1 / f, 0, 0], [0, 0, r * r, 0], [0, 0, 0, r * r * s2]]
    return g


def schw_g_exact(Mass=1, Lam=Fr(0)):
    def g(F, x):           # coordinates (t, r, X=cos theta, phi)
        t, r, X, ph = x
        f = 1 - 2 * Mass / r - (r * r) * (Fr(Lam) / 3) if Lam else 1 - 2 * Mass / r
        s2 = 1 - X * X
        return [[-f, 0, 0, 0], [0, 1 / f, 0, 0], [0, 0, r * r / s2, 0], [0, 0, 0, r * r * s2]]
    return g


def kerr_metric(F, r, X, s2, Mass, a):
    Sig = r * r + X * X * (a * a)
    Del = r * r - 2 * Mass * r + a * a
    gtt = -(1 - 2 * Mass * r / Sig)
    gtp = -(2 * Mass * a) * r * s2 / Sig
    grr = Sig / Del
    gpp = (r * r + a * a + (2 * Mass * a * a) * r * s2 / Sig) * s2
    return gtt, gtp, grr, Sig, gpp


def kerr_g(Mass=1.0, a=0.6):
    def g(F, x):
        t, r, th, ph = x
        X = s_cos(th); s2 = s_sin(th) ** 2
        gtt, gtp, grr, Sig, gpp = kerr_metric(F, r, X, s2, Mass, a)
        return [[gtt, 0, 0, gtp], [0, grr, 0, 0], [0, 0, Sig, 0], [gtp, 0, 0, gpp]]
    return g


def kerr_g_exact(Mass=1, a=Fr(3, 5)):
    def g(F, x):           # (t, r, X=cos theta, phi)
        t, r, X, ph = x
        s2 = 1 - X * X
        gtt, gtp, grr, Sig, gpp = kerr_metric(F, r, X, s2, Mass, a)
        return [[gtt, 0, 0, gtp], [0, grr, 0, 0], [0, 0, Sig / s2, 0], [gtp, 0, 0, gpp]]
    return g


def mink_g(F, x):
    return [[-1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]


H_DS = Fr(7, 10)


def ds_g(F, x):
    e = s_exp(x[0] * (2 * float(H_DS)))
    return [[-1, 0, 0, 0], [0, e, 0, 0], [0, 0, e, 0], [0, 0, 0, e]]


def ds_g_exact(t0):
    def g(F, x):           # e^{2H(t-t0)}: x rescaled by e^{H t0} (linear change of coords)
        e = s_exp((x[0] - t0) * (2 * H_DS))
        return [[-1, 0, 0, 0], [0, e, 0, 0], [0, 0, e, 0], [0, 0, 0, e]]
    return g


def flrw0_g(F, x):
    a2 = x[0] ** (4.0 / 3.0)
    return [[-1, 0, 0, 0], [0, a2, 0, 0], [0, 0, a2, 0], [0, 0, 0, a2]]


def flrw0_g_exact(t0):
    def g(F, x):           # a^2 normalised by a(t0)^2 (linear rescaling of x)
        a2 = (x[0] / t0) ** Fr(4, 3)
        return [[-1, 0, 0, 0], [0, a2, 0, 0], [0, 0, a2, 0], [0, 0, 0, a2]]
    return g


def flrw1_g(F, x):
    t, chi, th, ph = x
    a2 = t ** (4.0 / 3.0)
    s2c = s_sin(chi) ** 2
    s2t = s_sin(th) ** 2
    return [[-1, 0, 0, 0], [0, a2, 0, 0], [0, 0, a2 * s2c, 0], [0, 0, 0, a2 * s2c * s2t]]


def flrw1_g_exact(t0):
    def g(F, x):           # (t, X=cos chi, Y=cos theta, phi), a normalised at t0
        t, X, Y, ph = x
        a2 = (t / t0) ** Fr(4, 3)
        sx = 1 - X * X; sy = 1 - Y * Y
        return [[-1, 0, 0, 0], [0, a2 / sx, 0, 0], [0, 0, a2 * sx / sy, 0], [0, 0, 0, a2 * sx * sy]]
    return g


def pp_g(F, x):            # coordinates (u, v, x, y)
    u, v, X, Y = x
    H = (X * X - Y * Y) * (1 + u * Fr(1, 2))
    return [[H, -1, 0, 0], [-1, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]


CASES = [
    dict(key="i_minkowski", label="(i) Minkowski, Cartesian", expected="15",
         x0=[0.3, 0.2, -0.4, 0.5], g=mink_g,
         x0_exact=[Fr(3, 10), Fr(1, 5), Fr(-2, 5), Fr(1, 2)], g_exact=mink_g,
         exact_coords="same"),
    dict(key="ii_desitter", label="(ii) de Sitter, flat slicing, H=0.7", expected="15",
         x0=[0.37, 0.2, -0.4, 0.5], g=ds_g,
         x0_exact=[Fr(37, 100), Fr(1, 5), Fr(-2, 5), Fr(1, 2)], g_exact=ds_g_exact(Fr(37, 100)),
         exact_coords="same, x^i rescaled by e^{H t0}"),
    dict(key="iii_schwarzschild", label="(iii) Schwarzschild M=1, (r,theta)=(5,1.1)", expected="1",
         x0=[0.3, 5.0, 1.1, 0.7], g=schw_g(1.0),
         x0_exact=[Fr(3, 10), Fr(5), Fr(9, 20), Fr(7, 10)], g_exact=schw_g_exact(1),
         exact_coords="(t,r,cos theta,phi), cos theta=9/20 (theta=1.104)", m1=True),
    dict(key="iv_sds", label="(iv) Schwarzschild-de Sitter M=1, Lambda=0.02, (r,theta)=(5,1.1)",
         expected="(1 presumably)",
         x0=[0.3, 5.0, 1.1, 0.7], g=schw_g(1.0, 0.02),
         x0_exact=[Fr(3, 10), Fr(5), Fr(9, 20), Fr(7, 10)], g_exact=schw_g_exact(1, Fr(1, 50)),
         exact_coords="(t,r,cos theta,phi), cos theta=9/20", m1=True),
    dict(key="v_flrw_k0", label="(v-a) FLRW k=0, a=t^(2/3), t=1.3", expected="2",
         x0=[1.3, 0.4, -0.3, 0.7], g=flrw0_g,
         x0_exact=[Fr(13, 10), Fr(2, 5), Fr(-3, 10), Fr(7, 10)], g_exact=flrw0_g_exact(Fr(13, 10)),
         exact_coords="same, x^i rescaled by a(t0)", flrw=0),
    dict(key="v_flrw_k1", label="(v-b) FLRW k=+1, a=t^(2/3), (t,chi,theta)=(1.3,0.9,1.1)",
         expected="2",
         x0=[1.3, 0.9, 1.1, 0.4], g=flrw1_g,
         x0_exact=[Fr(13, 10), Fr(3, 5), Fr(9, 20), Fr(2, 5)], g_exact=flrw1_g_exact(Fr(13, 10)),
         exact_coords="(t,cos chi,cos theta,phi), cos chi=3/5, cos theta=9/20", flrw=1),
    dict(key="vi_ppwave", label="(vi) vacuum pp-wave H=(x^2-y^2)(1+u/2)", expected=">=2",
         x0=[0.3, 0.2, 0.7, 0.4], g=pp_g,
         x0_exact=[Fr(3, 10), Fr(1, 5), Fr(7, 10), Fr(2, 5)], g_exact=pp_g,
         exact_coords="same"),
    dict(key="vii_kerr", label="(vii) Kerr M=1, a=0.6, BL, (r,theta)=(5,1.1)", expected="(1 presumably)",
         x0=[0.3, 5.0, 1.1, 0.7], g=kerr_g(),
         x0_exact=[Fr(3, 10), Fr(5), Fr(9, 20), Fr(7, 10)], g_exact=kerr_g_exact(),
         exact_coords="(t,r,cos theta,phi), cos theta=9/20", m1=True),
]
for c in CASES:
    c["L"] = [1, 1, 1, 1]


# ---------------------------------------------------------- independent check of Pi(x0)
def sympy_pi_at_point():
    """Independent sympy evaluation of Pi at x0 for Schwarzschild & Kerr (order-0 check)."""
    t, r, th, ph = sp.symbols("t r theta phi")
    X = [t, r, th, ph]
    M_, a_ = 1, sp.Rational(3, 5)
    Sig = r**2 + a_**2 * sp.cos(th)**2
    Del = r**2 - 2 * M_ * r + a_**2
    gK = sp.Matrix([[-(1 - 2 * M_ * r / Sig), 0, 0, -2 * M_ * a_ * r * sp.sin(th)**2 / Sig],
                    [0, Sig / Del, 0, 0], [0, 0, Sig, 0],
                    [-2 * M_ * a_ * r * sp.sin(th)**2 / Sig, 0, 0,
                     (r**2 + a_**2 + 2 * M_ * a_**2 * r * sp.sin(th)**2 / Sig) * sp.sin(th)**2]])
    pt = {t: 0.3, r: 5, th: 1.1, ph: 0.7}
    gi = gK.inv()
    out = np.zeros((4, 4, 4))
    dg = [[[sp.diff(gK[i, j], X[k]).subs(pt).evalf(30) for k in range(4)] for j in range(4)] for i in range(4)]
    gin = np.array(gi.subs(pt).evalf(30), dtype=float)
    dgn = np.array(dg, dtype=float)
    for a in range(4):
        for b in range(4):
            for c in range(4):
                out[a, b, c] = 0.5 * sum(gin[a, d] * (dgn[d, c, b] + dgn[d, b, c] - dgn[b, c, d]) for d in range(4))
    tr = np.einsum("ddc->c", out)
    for a in range(4):
        out[a, a, :] -= tr / 5; out[a, :, a] -= tr / 5
    return out


# =========================================================== main loop
FF = FloatField()
MF = ModField(PRIME)
results = dict(config=dict(NMAX=NMAX, NEXACT=NEXACT, prime=PRIME, rel_tol=REL_TOL,
                           note="float: user coordinates & point; exact: GF(p) in rational coordinates "
                                "(nearby rational point where noted)"),
               cases={})
def write_summary(res):
    L = ["# Experiment 2: projective degree of mobility (jet method)", "",
         f"Script runtime: {res['runtime_s']:.0f} s. Fixed float rank threshold: s < {res['config']['rel_tol']:g} * s_max "
         f"(never adjusted per case). Exact cross-check: Gaussian elimination over GF({res['config']['prime']}) "
         "in rational coordinates (cos theta etc.), at a nearby rational point where the user point is irrational.",
         "", "r_N = rank of the projection of the solution space K_N (polynomial sigma of degree <= N, E = 0 "
         "through order N-1) onto 2-jets (150 coefficients). m = stabilised value.", "",
         "| case | expected | r_N float (N=2..) | r_N GF(p) (N=2..) | m | worst gap s_nz/s_zero (float) | "
         "min s_nz/s_max | max s_zero/s_max |", "|---|---|---|---|---|---|---|---|"]
    for key, c in res["cases"].items():
        gaps = [d["gap"] for d in c["float"] if d["gap"]]
        snz = min(d["s_rel_smallest_nonzero"] for d in c["float"])
        sz = max((d["s_rel_largest_zero"] or 0) for d in c["float"])
        L.append(f"| {c['label']} | {c['expected']} | {c['r_N_float']} | {c['r_N_exact']} | "
                 f"{c['m_float']} (exact {c['m_exact']}) | {min(gaps):.1e} | {snz:.1e} | {sz:.1e} |")
    L += ["", "Projection step (K_N -> 2-jets): singular values of the projected orthonormal kernel basis at N_max:", ""]
    for key, c in res["cases"].items():
        d = c["float"][-1]
        L.append(f"- {c['label']}: dim K = {d['dimK']}, projection singular values "
                 + ", ".join("%.3g" % v for v in d["proj_singular_values"]))
    L += ["", "Taylor coefficients of Pi (max abs, by degree) used to judge scaling (L = 1 in all cases):", ""]
    for key, c in res["cases"].items():
        L.append(f"- {c['label']}: " + ", ".join("%.2g" % v for v in c["Pi_taylor_maxabs_by_degree"]))
    L += ["", "## m = 1 metric reconstruction (g^{bc} = sigma^{bc} |det sigma|, one constant fitted)", ""]
    for key, c in res["cases"].items():
        if "m1_reconstruction" in c:
            r = c["m1_reconstruction"]
            L.append(f"- {c['label']}: max relative deviation of nonzero components = {r['max_rel_dev_nonzero']:.2e}; "
                     f"largest spurious component / max|g^ab| = {r['max_abs_spurious_over_norm']:.2e}")
        if "kerr_Pi0_check_vs_sympy" in c:
            L.append(f"  (Kerr Pi(x0) from series code vs independent sympy: max diff {c['kerr_Pi0_check_vs_sympy']:.1e})")
    L += ["", "## FLRW: is the jet solution space spanned by sigma_g = g^-1 |g|^(1/5) and sigma_A = |g|^(1/5) a^2 u u?", ""]
    for key, c in res["cases"].items():
        if "flrw_span_check" in c:
            f_ = c["flrw_span_check"]
            L.append(f"- {c['label']}: |E s_g|/|s_g| = {f_['residual_sigma_g']:.1e}, |E s_A|/|s_A| = "
                     f"{f_['residual_sigma_A']:.1e}; principal angles between 2-jet projection of K and span = "
                     + ", ".join("%.1e" % v for v in f_["principal_angles_rad_between_K_2jets_and_span"]))
    s = res.get("flrw_symbolic")
    if s:
        L += ["", "## Symbolic FLRW (general a(t), k; sympy)", "",
              f"- A^bc = a^2 u^b u^c satisfies nabla_a A^bc = delta_a^b mu^c + delta_a^c mu^b with mu = a adot u: "
              f"**{s['sinjukov_second_solution_ok']}**",
              f"- gbar = -dt^2/(1+kappa a^2)^2 + a^2/(1+kappa a^2) gamma_k is projectively equivalent to g: "
              f"**{s['projective_equivalence_ok']}**, with psi = {s['psi']}",
              f"- pressure of gbar isotropic: {s['isotropic_pressure']}",
              "- gbar is again FLRW: proper time dtbar = dt/(1+kappa a^2), scale factor abar = a/sqrt(1+kappa a^2), "
              "same Hubble rate (dabar/dtbar)/abar = adot/a.", ""]
        for name in ("dust", "radiation"):
            d = s[name]
            L += [f"### g = {name} + Lambda", "",
                  f"- 8 pi rho_bar(abar) = `{d['rho8pi_of_abar']}`",
                  f"- 8 pi p_bar(abar) = `{d['p8pi_of_abar']}`",
                  f"- effective cosmological constant: Lambda_bar = {d['Lambda_bar_eff']}",
                  f"- matter part: 8 pi rho_m = `{d['rho8pi_matter_of_abar']}`, 8 pi p_m = `{d['p8pi_matter_of_abar']}`",
                  f"- w_m(abar) = `{d['w_matter_of_abar']}`  (= `{d['w_matter_of_a']}` in terms of a)",
                  f"- matches predicted rho form: {d['matches_prediction_rho']}", ""]
    with open(os.path.join(RES, "exp2_summary.md"), "w") as fh:
        fh.write("\n".join(L) + "\n")


only = sys.argv[1:]
if only == ["--summary"]:
    with open(os.path.join(RES, "exp2_results.json")) as fh:
        write_summary(json.load(fh))
    sys.exit(0)

for case in CASES:
    if only and case["key"] not in only:
        continue
    tc = time.time()
    log(f"\n=== {case['label']} ===")
    out = dict(label=case["label"], expected=case["expected"], x0=[float(v) for v in case["x0"]],
               x0_exact=[str(v) for v in case["x0_exact"]], exact_coords=case["exact_coords"],
               float=[], exact=[])
    G = metric_series(FF, case, exact=False)
    Pi, Ginv = christoffel_pi(FF, G)
    out["Pi_taylor_maxabs_by_degree"] = [float(np.abs(Pi[..., MDEG == d]).max()) for d in range(NMAX)]
    log("  max|Pi coeff| by degree:", " ".join("%.2e" % v for v in out["Pi_taylor_maxabs_by_degree"]))
    if case["key"] == "vii_kerr":
        ref = sympy_pi_at_point()
        out["kerr_Pi0_check_vs_sympy"] = float(np.abs(ref - Pi[..., 0]).max())
        log("  Kerr Pi(x0) vs independent sympy: max diff %.2e" % out["kerr_Pi0_check_vs_sympy"])
    Ks = {}
    for N in range(2, NMAX + 1):
        E = assemble(FF, Pi, N)
        info, K = float_analysis(E, N)
        Ks[N] = K
        out["float"].append(info)
        log("  [float] N=%d %s dimK=%d r_N=%d  s_zero<=%.1e  s_nz>=%.1e  gap=%s  (%.1fs)" % (
            N, info["shape"], info["dimK"], info["r_N"],
            info["s_rel_largest_zero"] or 0, info["s_rel_smallest_nonzero"],
            "%.1e" % info["gap"] if info["gap"] else "-", info["svd_seconds"]))
    # exact cross-check
    if NEXACT >= 2:
        Ge = metric_series(MF, case, exact=True)
        Pie, _ = christoffel_pi(MF, Ge)
        for N in range(2, min(NEXACT, NMAX) + 1):
            te = time.time()
            E = assemble(MF, Pie, N).toarray().astype(np.int64)
            lc = low_cols(N)
            hc = np.setdiff1d(np.arange(E.shape[1]), lc)
            Eo = E[:, np.concatenate([hc, lc])]
            rk, rkh = gf_rank_split(Eo, PRIME, len(hc))
            rN = 150 - rk + rkh
            dimK = E.shape[1] - rk
            out["exact"].append(dict(N=N, rank=rk, rank_high=rkh, dimK=dimK, r_N=rN,
                                     seconds=time.time() - te))
            log("  [GF(p)] N=%d rank=%d rank_high=%d dimK=%d r_N=%d (%.1fs)" % (
                N, rk, rkh, dimK, rN, time.time() - te))
    fl = [d["r_N"] for d in out["float"]]
    out["r_N_float"] = fl
    out["r_N_exact"] = [d["r_N"] for d in out["exact"]]
    out["m_float"] = fl[-1]
    out["m_exact"] = out["r_N_exact"][-1] if out["exact"] else None

    Nf = NMAX
    K = Ks[Nf]
    # ---------- m=1 reconstruction
    if out["m_float"] == 1 and K.shape[1] >= 1:
        lc = low_cols(Nf)
        # kernel element whose 2-jet is nonzero: take combination maximising low-part norm
        U_, s_, Vt_ = np.linalg.svd(K[lc, :], full_matrices=False)
        vec = K @ Vt_[0]
        nu = nmon(Nf)
        sig = np.zeros((4, 4))
        for (b, c) in PAIRS:
            sig[b, c] = sig[c, b] = vec[PIDX[(b, c)] * nu + 0] * case["L"][b] * case["L"][c]
        gup = sig * abs(np.linalg.det(sig))
        gtrue = Ginv[:, :, 0]
        cfit = np.sum(gup * gtrue) / np.sum(gup * gup)
        dev = cfit * gup - gtrue
        nzm = np.abs(gtrue) > 1e-14
        out["m1_reconstruction"] = dict(
            sigma0=sig.tolist(), g_inv_reconstructed_scaled=(cfit * gup).tolist(),
            g_inv_true=gtrue.tolist(), fitted_constant=float(cfit),
            max_rel_dev_nonzero=float(np.max(np.abs(dev[nzm]) / np.abs(gtrue[nzm]))),
            max_abs_spurious_over_norm=float(np.max(np.abs(dev[~nzm])) / np.abs(gtrue).max()) if (~nzm).any() else 0.0)
        log("  m=1 reconstruction: max rel dev %.2e, spurious comps %.2e, const %.4g" % (
            out["m1_reconstruction"]["max_rel_dev_nonzero"],
            out["m1_reconstruction"]["max_abs_spurious_over_norm"], cfit))
    # ---------- FLRW: span check
    if "flrw" in case:
        F = FF
        # determinant series of g (y-coords); g diagonal for FLRW
        dg = S(F, G[0, 0].copy())
        for i in range(1, 4):
            dg = dg * S(F, G[i, i].copy())
        w = (-dg) ** 0.2                                   # |det g|^{1/5}
        sig1 = np.zeros((4, 4, NMON))
        for b in range(4):
            for c in range(4):
                sig1[b, c] = smul(F, Ginv[b, c], w.c)
        xs = coord_series(F, case["x0"], case["L"])
        a2 = xs[0] ** (4.0 / 3.0)
        sig2 = np.zeros((4, 4, NMON))
        sig2[0, 0] = (w * a2).c / (case["L"][0] ** 2)      # u = d/dt -> d/dy0 / L0
        nu = nmon(Nf)

        def vecof(sg):
            v = np.zeros(10 * nu)
            for (b, c) in PAIRS:
                v[PIDX[(b, c)] * nu:(PIDX[(b, c)] + 1) * nu] = sg[b, c, :nu]
            return v
        E = assemble(FF, Pi, Nf).toarray()
        v1, v2 = vecof(sig1), vecof(sig2)
        res1 = np.linalg.norm(E @ v1) / np.linalg.norm(v1)
        res2 = np.linalg.norm(E @ v2) / np.linalg.norm(v2)
        # residual relative to typical operator scale
        lc = low_cols(Nf)
        Qk, _ = np.linalg.qr(K[lc, :]) if K.shape[1] else (np.zeros((150, 0)), None)
        C = np.stack([v1[lc], v2[lc]], axis=1)
        Qc, _ = np.linalg.qr(C)
        ang = sla.subspace_angles(Qk, Qc) if K.shape[1] else []
        out["flrw_span_check"] = dict(
            residual_sigma_g=float(res1), residual_sigma_A=float(res2),
            principal_angles_rad_between_K_2jets_and_span=[float(x) for x in ang],
            dimK=int(K.shape[1]))
        log("  FLRW span: |E s1|/|s1|=%.2e |E s2|/|s2|=%.2e principal angles %s" % (
            res1, res2, ["%.1e" % x for x in ang]))
    out["seconds"] = time.time() - tc
    results["cases"][case["key"]] = out
    log("  case time %.1fs" % out["seconds"])


# =========================================================== symbolic FLRW
def flrw_symbolic():
    log("\n=== symbolic FLRW ===")
    ts = time.time()
    t, rho, th, ph = sp.symbols("t rho theta phi", real=True)
    k, kap, C, Lam = sp.symbols("k kappa C Lambda", real=True)
    X = [t, rho, th, ph]
    a = sp.Function("a")(t)
    ad = sp.diff(a, t)
    gam = sp.diag(1 / (1 - k * rho**2), rho**2, rho**2 * sp.sin(th)**2)

    def metric(lapse2, sc2):
        return sp.diag(-lapse2, *(sc2 * gam[i, i] for i in range(3)))

    def chris(g):
        gi = sp.simplify(g.inv())
        return [[[sp.simplify(sum(gi[a_, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b])
                                              - sp.diff(g[b, c], X[d])) for d in range(4)) / 2)
                  for c in range(4)] for b in range(4)] for a_ in range(4)]

    g = metric(1, a**2)
    Gm = chris(g)
    # (1) second Sinjukov solution
    A = sp.zeros(4, 4); A[0, 0] = a**2
    mu = [a * ad, 0, 0, 0]
    ok1 = True
    for a_ in range(4):
        for b in range(4):
            for c in range(4):
                nab = sp.diff(A[b, c], X[a_]) + sum(Gm[b][a_][d] * A[d, c] + Gm[c][a_][d] * A[b, d] for d in range(4))
                rhs = (1 if a_ == b else 0) * mu[c] + (1 if a_ == c else 0) * mu[b]
                if sp.simplify(nab - rhs) != 0:
                    ok1 = False
    log("  nabla_a A^{bc} = delta mu + delta mu :", ok1)
    # (2) projective equivalence of gbar
    gb = metric(1 / (1 + kap * a**2)**2, a**2 / (1 + kap * a**2))
    Gb = chris(gb)
    D = [[[sp.simplify(Gb[a_][b][c] - Gm[a_][b][c]) for c in range(4)] for b in range(4)] for a_ in range(4)]
    psi = [sp.simplify(sum(D[d][d][b] for d in range(4)) / 5) for b in range(4)]
    ok2 = all(sp.simplify(D[a_][b][c] - (1 if a_ == b else 0) * psi[c] - (1 if a_ == c else 0) * psi[b]) == 0
              for a_ in range(4) for b in range(4) for c in range(4))
    log("  Gbar - Gamma = delta psi + delta psi :", ok2, " psi =", psi)

    # Einstein tensor of gbar
    def einstein_mixed(g, Gm_):
        n = 4
        Ric = sp.zeros(n, n)
        for b in range(n):
            for c in range(n):
                Ric[b, c] = sp.simplify(sum(sp.diff(Gm_[a_][b][c], X[a_]) - sp.diff(Gm_[a_][b][a_], X[c])
                                            + sum(Gm_[a_][a_][d] * Gm_[d][b][c] - Gm_[a_][c][d] * Gm_[d][b][a_]
                                                  for d in range(n)) for a_ in range(n)))
        gi = g.inv()
        R = sp.simplify(sum(gi[i, j] * Ric[i, j] for i in range(n) for j in range(n)))
        Gmix = sp.simplify(gi * Ric - sp.eye(n) * R / 2)
        return Gmix
    Gmix = einstein_mixed(gb, Gb)
    rho8 = sp.simplify(-Gmix[0, 0])         # 8 pi rho_bar
    p8 = sp.simplify(Gmix[1, 1])            # 8 pi p_bar
    p8b = sp.simplify(Gmix[2, 2])
    iso = sp.simplify(p8 - p8b) == 0
    abar = sp.symbols("abar", positive=True)
    A_ = sp.symbols("A_", positive=True)
    out = dict(sinjukov_second_solution_ok=bool(ok1), projective_equivalence_ok=bool(ok2),
               psi=[str(x) for x in psi], isotropic_pressure=bool(iso),
               rho8pi_general=str(rho8), p8pi_general=str(p8))
    # sanity: Einstein tensor of g itself
    Gmix0 = einstein_mixed(g, Gm)
    out["check_g_8pi_rho"] = str(sp.simplify(-Gmix0[0, 0]))
    for name, Cterm, Cdd in [("dust", C / A_**3, None), ("radiation", C / A_**4, None)]:
        H2 = Cterm + Lam / 3                # (adot^2 + k)/a^2
        ad2 = sp.expand(H2 * A_**2 - k)     # adot^2
        add = sp.simplify(sp.diff(ad2, A_) / 2)   # a'' = (1/2) d(adot^2)/da
        r_ = rho8.subs(sp.diff(a, t, 2), add).subs(ad, sp.sqrt(ad2)).subs(a, A_)
        p_ = p8.subs(sp.diff(a, t, 2), add).subs(ad, sp.sqrt(ad2)).subs(a, A_)
        r_ = sp.simplify(r_); p_ = sp.simplify(p_)
        # in terms of abar: a = abar / sqrt(1 - kappa abar^2)
        aofab = abar / sp.sqrt(1 - kap * abar**2)
        rb = sp.simplify(r_.subs(A_, aofab))
        pb = sp.simplify(p_.subs(A_, aofab))
        Lbar = Lam + 3 * k * kap
        rm = sp.simplify(rb - Lbar)           # 8 pi rho_matter
        pm = sp.simplify(pb + Lbar)           # 8 pi p_matter
        wm = sp.simplify(pm / rm)
        if name == "dust":
            pred = 3 * C * (1 - kap * abar**2)**sp.Rational(3, 2) / abar**3
        else:
            pred = 3 * C * (1 - kap * abar**2)**2 / abar**4
        out[name] = dict(
            rho8pi_of_a=str(r_), p8pi_of_a=str(p_),
            rho8pi_of_abar=str(rb), p8pi_of_abar=str(pb),
            Lambda_bar_eff="Lambda + 3 k kappa",
            rho8pi_matter_of_abar=str(rm), p8pi_matter_of_abar=str(pm),
            w_matter_of_abar=str(wm), w_matter_of_a=str(sp.simplify(wm.subs(abar, A_ / sp.sqrt(1 + kap * A_**2)))),
            matches_prediction_rho=bool(sp.simplify(rm - pred) == 0))
        log(f"  [{name}] 8pi rho_bar(abar) = {rb}")
        log(f"  [{name}] 8pi p_bar(abar)   = {pb}")
        log(f"  [{name}] matter part: 8pi rho_m = {rm},  w_m = {wm}; matches 3C(1-k a^2)^.. prediction: "
            f"{out[name]['matches_prediction_rho']}")
    out["seconds"] = time.time() - ts
    return out


if not only or "symbolic" in only:
    results["flrw_symbolic"] = flrw_symbolic()

results["runtime_s"] = time.time() - T0
fn = "exp2_results.json" if not only else "exp2_results_partial.json"
with open(os.path.join(RES, fn), "w") as fh:
    json.dump(results, fh, indent=1, default=str)
if not only:
    write_summary(results)
log("\nruntime %.1f s" % (time.time() - T0))
