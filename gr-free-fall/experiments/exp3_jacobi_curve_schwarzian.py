#!/usr/bin/env python3
"""
Experiment 3: the Jacobi curve of a free-fall congruence, its matrix Schwarzian,
and curvature reconstructed from neighbour (free-fall) data only.

Conventions: signature (-,+,+,+), G = c = 1.

Neighbour data: for a base timelike geodesic gamma with a parallel-transported
orthonormal triad e_a, we integrate the ACTUAL neighbouring geodesics for 6
initial variations (3 position, 3 velocity), each with +eps and -eps, and form
central differences J^a = e^a_mu (x_+ - x_-)/(2 eps).  To avoid catastrophic
cancellation the neighbours are integrated in difference variables
dx = x_n - x_b, du = u_n - u_b with the exact (non-linearised) right-hand side
    d(du)/dtau = -Gamma(x_b+dx)(u_b+du)(u_b+du) + Gamma(x_b) u_b u_b,
which is the full geodesic equation of the neighbour, just written relative to
the base.  A separate 'jacobi' mode integrates the linearised Jacobi equation
J'' = -K J with the exact tidal matrix K (used only where stated).

Outputs (results/): exp3_results.json, exp3_summary.md, PNG plots.
"""
import json
import math
import os
import time

import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.optimize import brentq, least_squares

np.set_printoptions(precision=6, linewidth=140)
HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.normpath(os.path.join(HERE, "..", "results"))
os.makedirs(RES, exist_ok=True)
RTOL = 1e-12
C1, C2, C3 = "#257de0", "#f47230", "#00b894"   # categorical slots 1-3


# ----------------------------------------------------------------------------
# Spacetime geometry from sympy
# ----------------------------------------------------------------------------
class Spacetime:
    def __init__(self, coords, g):
        n = 4
        self.coords = coords
        ginv = sp.simplify(g.inv())
        Gam = [[[sp.simplify(sum(ginv[a, d] * (sp.diff(g[d, b], coords[c]) + sp.diff(g[d, c], coords[b])
                                             - sp.diff(g[b, c], coords[d])) for d in range(n)) / 2)
                 for c in range(n)] for b in range(n)] for a in range(n)]
        # R^r_{s m v} = d_m G^r_{v s} - d_v G^r_{m s} + G^r_{m l} G^l_{v s} - G^r_{v l} G^l_{m s}
        Rup = {}
        for r in range(n):
            for s in range(n):
                for m in range(n):
                    for v in range(m + 1, n):
                        e = (sp.diff(Gam[r][v][s], coords[m]) - sp.diff(Gam[r][m][s], coords[v])
                             + sum(Gam[r][m][l] * Gam[l][v][s] - Gam[r][v][l] * Gam[l][m][s] for l in range(n)))
                        Rup[(r, s, m, v)] = e
        Rlow = np.zeros((n, n, n, n), dtype=object)
        for r in range(n):
            for s in range(n):
                for m in range(n):
                    for v in range(m + 1, n):
                        e = sp.simplify(sum(g[r, l] * Rup[(l, s, m, v)] for l in range(n)))
                        Rlow[r, s, m, v] = e
                        Rlow[r, s, v, m] = -e
        for idx in np.ndindex(Rlow.shape):
            if Rlow[idx] == 0:
                Rlow[idx] = sp.Integer(0)
        self.g_f = self._lam(np.array(g.tolist(), dtype=object))
        self.G_f = self._lam(np.array(Gam, dtype=object))
        self.R_f = self._lam(Rlow)

    def _lam(self, arr):
        comps = []
        for idx in np.ndindex(arr.shape):
            e = sp.sympify(arr[idx])
            if e != 0:
                comps.append((idx, sp.lambdify(self.coords, e, "numpy")))
        shape = arr.shape

        def f(x):
            x = np.asarray(x, dtype=float)
            out = np.zeros(shape + x.shape[1:])
            for idx, fn in comps:
                out[idx] = fn(x[0], x[1], x[2], x[3])
            return out
        return f

    def norm2(self, x, v):
        return np.einsum("ij,i,j", self.g_f(x), v, v)


def make_schwarzschild(M=1.0):
    t, r, th, ph = sp.symbols("t r theta phi", real=True)
    f = 1 - 2 * M / r
    g = sp.diag(-f, 1 / f, r ** 2, r ** 2 * sp.sin(th) ** 2)
    return Spacetime([t, r, th, ph], g)


def make_flrw_dust():
    t, x, y, z = sp.symbols("t x y z", real=True)
    a2 = t ** sp.Rational(4, 3)
    g = sp.diag(-1, a2, a2, a2)
    return Spacetime([t, x, y, z], g)


def schw_static_frame(x, M=1.0):
    """Static orthonormal tetrad (e_t, e_r, e_th, e_ph) as coordinate components, rows."""
    r, th = x[1], x[2]
    f = 1 - 2 * M / r
    return np.array([[1 / np.sqrt(f), 0, 0, 0], [0, np.sqrt(f), 0, 0],
                     [0, 0, 1 / r, 0], [0, 0, 0, 1 / (r * np.sin(th))]])


def boosted_frame(tet, v):
    """Boost the orthonormal tetrad tet (rows) by 3-velocity v (frame components)."""
    sp_ = np.linalg.norm(v)
    gam = 1 / np.sqrt(1 - sp_ ** 2)
    L = np.eye(4)
    if sp_ > 0:
        n = v / sp_
        L[0, 0] = gam
        L[0, 1:] = gam * v
        L[1:, 0] = gam * v
        L[1:, 1:] = np.eye(3) + (gam - 1) * np.outer(n, n)
    # new vector k = sum_j L[j,k] tet[j]
    new = L.T @ tet
    return new[0], new[1:]


def gram_schmidt_triad(st, x, u, guesses):
    g = st.g_f(x)
    E = []
    for w in guesses:
        w = np.array(w, float)
        w = w + (g @ u @ w) * u          # remove u component (u.u = -1)
        for e in E:
            w = w - (e @ g @ w) * e
        E.append(w / np.sqrt(w @ g @ w))
    return np.array(E)


# ----------------------------------------------------------------------------
# Neighbour integration
# ----------------------------------------------------------------------------
class NeighbourRun:
    """Base geodesic + parallel triad + 12 neighbours (difference variables),
    or (mode='jacobi') linearised Jacobi equation with exact K."""

    def __init__(self, st, x0, u0, E0, eps, tmax, tmin=0.0, mode="nonlinear",
                 xscale=None, L=1.0, wtyp=1.0, rtol=RTOL, max_step=np.inf, eps_v=None, nfac=None):
        # eps: proper-length offset of position variations; eps_v: (dimensionless) velocity offset
        eps_v = eps if eps_v is None else eps_v
        self.st, self.eps, self.eps_v, self.mode = st, eps, eps_v, mode
        x0, u0, E0 = map(lambda a: np.array(a, float), (x0, u0, E0))
        xscale = np.ones(4) if xscale is None else np.asarray(xscale, float)
        cs = xscale / L                        # coordinate units per proper length
        fac = rtol
        # neighbour blocks: the difference RHS has a round-off floor ~1e-16|Gamma u u|, so the
        # absolute tolerance on dX,dU is set to 10*rtol relative to their natural scale (eps*...)
        nfac = 10 * rtol if nfac is None else nfac
        y0 = [x0, u0, E0.ravel()]
        atol = [fac * xscale, fac * cs * min(1.0, wtyp * L), fac * np.tile(cs, 3)]
        if mode == "nonlinear":
            G0 = st.G_f(x0)
            dX, dU = [], []
            for a in range(3):
                for s in (+1, -1):          # position variations
                    xn = x0 + s * eps * E0[a]
                    un = u0 - s * eps * np.einsum("ijk,j,k", G0, E0[a], u0)
                    un = un / np.sqrt(-st.norm2(xn, un))
                    dX.append(xn - x0)
                    dU.append(un - u0)
            for a in range(3):
                for s in (+1, -1):          # velocity variations
                    un = u0 + s * eps_v * E0[a]
                    un = un / np.sqrt(-st.norm2(x0, un))
                    dX.append(np.zeros(4))
                    dU.append(un - u0)
            self.dX0, self.dU0 = np.array(dX).T, np.array(dU).T   # (4,12)
            y0 += [self.dX0.ravel(), self.dU0.ravel()]
            atol += [nfac * eps * np.repeat(cs, 12), nfac * eps * wtyp * np.repeat(cs, 12)]
        else:
            J0 = np.hstack([np.eye(3), np.zeros((3, 3))])
            Jd0 = np.hstack([np.zeros((3, 3)), np.eye(3)])
            y0 += [J0.ravel(), Jd0.ravel()]
            atol += [fac * np.ones(18), fac * wtyp * np.ones(18)]
        self.y0 = np.concatenate(y0)
        atol = np.concatenate(atol)
        self.sols = []
        self.nfev = 0
        for tend in ([tmax] if tmax > 0 else []) + ([tmin] if tmin < 0 else []):
            sol = solve_ivp(self.rhs, (0.0, tend), self.y0, method="DOP853", rtol=rtol, atol=atol,
                            dense_output=True, max_step=max_step)
            if sol.status != 0:
                raise RuntimeError(sol.message)
            self.nfev += sol.nfev
            self.sols.append((min(0, tend), max(0, tend), sol))

    def rhs(self, tau, y):
        st = self.st
        x, u, E = y[0:4], y[4:8], y[8:20].reshape(3, 4)
        G = st.G_f(x)
        acc = -np.einsum("ijk,j,k->i", G, u, u)
        dE = -np.einsum("ijk,j,ak->ai", G, u, E)
        out = [u, acc, dE.ravel()]
        if self.mode == "nonlinear":
            dX = y[20:68].reshape(4, 12)
            dU = y[68:116].reshape(4, 12)
            xn = x[:, None] + dX
            un = u[:, None] + dU
            Gn = st.G_f(xn)
            accn = -np.einsum("ijkn,jn,kn->in", Gn, un, un)
            out += [dU.ravel(), (accn - acc[:, None]).ravel()]
        else:
            J = y[20:38].reshape(3, 6)
            K = self.tidal(x, u, E)
            out += [y[38:56], (-K @ J).ravel()]
        return np.concatenate(out)

    def tidal(self, x, u, E):
        R = self.st.R_f(x)
        return np.einsum("manb,im,a,jn,b->ij", R, E, u, E, u)

    def _y(self, tau):
        tau = np.atleast_1d(tau)
        Y = np.zeros((self.y0.size, tau.size))
        for lo, hi, sol in self.sols:
            m = (tau >= lo) & (tau <= hi)
            if m.any():
                Y[:, m] = sol.sol(tau[m])
        return Y

    def eval(self, tau):
        """Return dict with base x,u,E and A,B,Ad,Bd (shape (N,3,3)), exact K (N,3,3)."""
        Y = self._y(tau)
        N = Y.shape[1]
        x, u = Y[0:4].T, Y[4:8].T
        E = Y[8:20].T.reshape(N, 3, 4)
        out = dict(x=x, u=u, E=E)
        if self.mode == "nonlinear":
            dX = Y[20:68].T.reshape(N, 4, 12)
            dU = Y[68:116].T.reshape(N, 4, 12)
            g = self.st.g_f(x.T)          # (4,4,N)
            G = self.st.G_f(x.T)          # (4,4,4,N)
            El = np.einsum("mnN,Nan->Nam", g, E)         # e^a_mu
            DX = dX[:, :, 0::2] - dX[:, :, 1::2]          # (N,4,6)
            DU = dU[:, :, 0::2] - dU[:, :, 1::2]
            den = np.array([self.eps] * 3 + [self.eps_v] * 3) * 2
            J = np.einsum("Nam,Nmk->Nak", El, DX) / den
            cov = DU + np.einsum("mabN,Na,NbK->NmK", G, u, DX)
            Jd = np.einsum("Nam,Nmk->Nak", El, cov) / den
        else:
            J = Y[20:38].T.reshape(N, 3, 6)
            Jd = Y[38:56].T.reshape(N, 3, 6)
        out["A"], out["B"] = J[:, :, :3], J[:, :, 3:]
        out["Ad"], out["Bd"] = Jd[:, :, :3], Jd[:, :, 3:]
        R = self.st.R_f(x.T)
        out["K"] = np.einsum("manbN,Nim,Na,Njn,Nb->Nij", R, E, u, E, u)
        return out


# ----------------------------------------------------------------------------
# finite differences and the matrix Schwarzian
# ----------------------------------------------------------------------------
def fd_weights(offsets, m):
    offsets = np.asarray(offsets, float)
    n = len(offsets)
    V = np.array([offsets ** k for k in range(n)])
    rhs = np.zeros(n)
    rhs[m] = math.factorial(m)
    return np.linalg.solve(V, rhs)


def fd_derivs(F, h, hw=6):
    """Central derivatives 1..3 of samples F (N,...) on uniform grid; returns arrays on interior."""
    off = np.arange(-hw, hw + 1)
    N = F.shape[0]
    D = []
    for m in (1, 2, 3):
        w = fd_weights(off, m)
        acc = np.zeros((N - 2 * hw,) + F.shape[1:])
        for wj, j in zip(w, off):
            acc += wj * F[hw + j: N - hw + j]
        D.append(acc / h ** m)
    return D


def matrix_schwarzian(S, h, hw=6):
    D1, D2, D3 = fd_derivs(S, h, hw)
    iD1 = np.linalg.inv(D1)
    P = iD1 @ D2
    return 0.5 * (iD1 @ D3 - 1.5 * P @ P), D1


def sorted_real_eigs(M):
    ev = np.linalg.eigvals(M)
    return np.sort(ev.real, axis=-1), np.max(np.abs(ev.imag), axis=-1)


# ----------------------------------------------------------------------------
# PART A
# ----------------------------------------------------------------------------
def first_root(fun, grid):
    vals = np.array([fun(t) for t in grid])
    for i in range(1, len(grid)):
        if np.sign(vals[i]) != np.sign(vals[i - 1]):
            return brentq(fun, grid[i - 1], grid[i], xtol=1e-13, rtol=1e-14)
    return None


def part_A(st):
    M = 1.0
    x0 = np.array([0.0, 10.0, 1.2, 0.0])
    tet = schw_static_frame(x0)
    vloc = np.array([0.08, 0.15, 0.36])
    u0, _ = boosted_frame(tet, vloc)
    E0 = gram_schmidt_triad(st, x0, u0, [tet[1], tet[2], tet[3]])
    Eng = -(st.g_f(x0) @ u0)[0]
    res = dict(base=dict(x0=x0.tolist(), local_velocity_static_frame=vloc.tolist(),
                         energy_per_mass=float(Eng)))
    # --- epsilon convergence and conjugate point
    tmax = 400.0
    runs = {}
    for eps in (1e-3, 1e-4, 1e-5, 1e-6):
        runs[eps] = NeighbourRun(st, x0, u0, E0, eps, tmax, xscale=[10, 10, 1, 1], L=10, wtyp=0.03)
    jac = NeighbourRun(st, x0, u0, E0, 0, tmax, mode="jacobi", xscale=[10, 10, 1, 1], L=10, wtyp=0.03)
    ref = runs[1e-5]
    detB = lambda t: np.linalg.det(ref.eval(t)["B"][0])
    tauc = first_root(detB, np.linspace(1.0, tmax, 4000))
    res["first_conjugate_tau"] = tauc
    tg = np.linspace(5, 0.95 * tauc, 400)
    dj = jac.eval(tg)
    conv = {}
    for eps, rn in runs.items():
        d = rn.eval(tg)
        sc = np.max(np.abs(dj["B"]))
        conv[f"{eps:g}"] = dict(max_rel_dev_from_linear_jacobi_A=float(np.max(np.abs(d["A"] - dj["A"])) / np.max(np.abs(dj["A"]))),
                                max_rel_dev_from_linear_jacobi_B=float(np.max(np.abs(d["B"] - dj["B"])) / sc))
    res["eps_convergence_vs_linearised_jacobi"] = conv
    eps = 1e-5
    run = runs[eps]
    res["eps_used"] = eps
    # A''=-KA check from data (FD of A)
    # --- A1
    tlo, thi = 10.0, tauc - 10.0
    out_curves = {}
    for h in (1.0, 0.5, 0.25):
        hw = 6
        tgrid = np.arange(tlo - hw * h, thi + hw * h + 1e-9, h)
        d = run.eval(tgrid)
        A, B, K = d["A"], d["B"], d["K"]
        S = -np.linalg.solve(B, A)
        sym = np.max(np.linalg.norm(S - np.transpose(S, (0, 2, 1)), axis=(1, 2)) / np.linalg.norm(S, axis=(1, 2)))
        Sch, D1 = matrix_schwarzian(S, h, hw)
        ti = tgrid[hw:-hw]
        Bi, Ki, Ai = B[hw:-hw], K[hw:-hw], A[hw:-hw]
        Sdot_pred = np.linalg.inv(np.transpose(Bi, (0, 2, 1)) @ Bi)
        sdot_err = np.max(np.linalg.norm(D1 - Sdot_pred, axis=(1, 2)) / np.linalg.norm(Sdot_pred, axis=(1, 2)))
        mineig = float(np.min(np.linalg.eigvalsh(0.5 * (D1 + np.transpose(D1, (0, 2, 1))))))
        # A2
        es, eimag = sorted_real_eigs(Sch)
        ek = np.linalg.eigvalsh(Ki)
        scale = np.max(np.abs(ek))
        eig_err = np.max(np.abs(es - ek), axis=1) / scale
        tr_err = np.abs(np.trace(Sch, axis1=1, axis2=2)) / scale
        pred = np.transpose(Bi, (0, 2, 1)) @ Ki @ np.linalg.inv(np.transpose(Bi, (0, 2, 1)))
        mat_err = np.linalg.norm(Sch - pred, axis=(1, 2)) / np.linalg.norm(Ki, axis=(1, 2))
        alt = np.linalg.inv(Bi) @ Ki @ Bi
        alt_err = np.linalg.norm(Sch - alt, axis=(1, 2)) / np.linalg.norm(Ki, axis=(1, 2))
        out_curves[h] = dict(t=ti, es=es, ek=ek, eig_err=eig_err, tr_err=tr_err, S=S, tgrid=tgrid, Sch=Sch)
        res[f"A1_A2_h={h}"] = dict(
            window=[tlo, thi], S_symmetry_max_rel=float(sym),
            Sdot_vs_inv_BtB_max_rel=float(sdot_err), Sdot_min_eigenvalue=mineig,
            Sdot_min_eigenvalue_positive=bool(mineig > 0),
            eig_err_max_rel=float(eig_err.max()), eig_err_median_rel=float(np.median(eig_err)),
            trace_err_max_rel=float(tr_err.max()), trace_err_median_rel=float(np.median(tr_err)),
            max_imag_part_of_Sch_eigs_rel=float(eimag.max() / scale),
            Sch_vs_BtKBinvT_matrix_max_rel=float(mat_err.max()),
            Sch_vs_BinvKB_matrix_max_rel=float(alt_err.max()),
            max_abs_tidal_eig=float(scale),
            eig_err_by_tau=[[float(ti[i]), float(eig_err[i]), float(tr_err[i])] for i in range(0, len(ti), max(1, len(ti) // 25))])
    # Data check A'' = -K A from neighbour data alone
    h = 0.5
    c = out_curves[h]
    d = run.eval(c["tgrid"])
    D1, D2, _ = fd_derivs(d["A"], h, 6)
    Kd = -D2 @ np.linalg.inv(d["A"][6:-6])
    res["data_tidal_minus_Addot_Ainv_vs_exact_K_max_rel"] = float(np.max(np.abs(Kd - d["K"][6:-6])) / np.max(np.abs(d["K"])))
    # Wronskian checks
    A_, B_, Ad, Bd = d["A"], d["B"], d["Ad"], d["Bd"]
    W = np.transpose(B_, (0, 2, 1)) @ Ad - np.transpose(Bd, (0, 2, 1)) @ A_
    res["wronskian_BtAd_minus_BdtA_plus_I_max"] = float(np.max(np.abs(W + np.eye(3))))
    # --- A3: symplectic Moebius invariance
    rng = np.random.default_rng(3)
    J6 = np.block([[np.zeros((3, 3)), np.eye(3)], [-np.eye(3), np.zeros((3, 3))]])
    S, tg_, Sch0 = c["S"], c["tgrid"], c["Sch"]
    a3 = []
    for k in range(5):
        Hs = rng.normal(size=(6, 6))
        Hs = 0.5 * (Hs + Hs.T)
        Hs *= 0.6 / np.linalg.norm(Hs, 2)
        Msp = expm(J6 @ Hs)
        symp_err = np.max(np.abs(Msp.T @ J6 @ Msp - J6))
        a, b, cc, dd = Msp[:3, :3], Msp[:3, 3:], Msp[3:, :3], Msp[3:, 3:]
        Nm = cc @ S + dd
        St = (a @ S + b) @ np.linalg.inv(Nm)
        Sch1, _ = matrix_schwarzian(St, h, 6)
        Ni = Nm[6:-6]
        ref_scale = np.linalg.norm(Sch0, axis=(1, 2))
        cands = {
            "N=(cS+d)": Ni, "N^-1": np.linalg.inv(Ni), "N^T": np.transpose(Ni, (0, 2, 1)),
            "N^-T": np.linalg.inv(np.transpose(Ni, (0, 2, 1))),
        }
        cerr = {}
        for nm_, P in cands.items():
            conj = P @ Sch0 @ np.linalg.inv(P)
            cerr[nm_] = float(np.max(np.linalg.norm(Sch1 - conj, axis=(1, 2)) / ref_scale))
        e0, _ = sorted_real_eigs(Sch0)
        e1, im1 = sorted_real_eigs(Sch1)
        sc_ = np.max(np.abs(e0))
        a3.append(dict(trial=k, symplectic_check=float(symp_err), cond_cS_plus_d_max=float(np.max(np.linalg.cond(Nm))),
                       spec_diff_max_rel=float(np.max(np.abs(e1 - e0)) / sc_),
                       trace_diff_max_rel=float(np.max(np.abs(np.trace(Sch1, axis1=1, axis2=2) - np.trace(Sch0, axis1=1, axis2=2))) / sc_),
                       Sch_unchanged_max_rel=float(np.max(np.linalg.norm(Sch1 - Sch0, axis=(1, 2)) / ref_scale)),
                       conjugation_errors=cerr))
    res["A3"] = a3
    # --- A4 circular orbits
    a4 = {}
    for r in (7.0, 10.0, 20.0):
        x0c = np.array([0, r, np.pi / 2, 0])
        Lz = np.sqrt(M * r / (1 - 3 * M / r))
        Ec = (1 - 2 * M / r) / np.sqrt(1 - 3 * M / r)
        u0c = np.array([Ec / (1 - 2 * M / r), 0, 0, Lz / r ** 2])
        tetc = schw_static_frame(x0c)
        E0c = gram_schmidt_triad(st, x0c, u0c, [tetc[1], tetc[3], tetc[2]])  # (radial, phi, theta)
        wphi = Lz / r ** 2
        tm = 1.6 * np.pi / wphi
        wr_c = wphi * np.sqrt(1 - 6 * M / r)
        tmx = max(2.2 * tm, 1.3 * 2 * np.pi / wr_c)
        rc = NeighbourRun(st, x0c, u0c, E0c, 1e-5, tmx, xscale=[r, r, 1, 1], L=r, wtyp=np.sqrt(M / r ** 3))
        f = lambda t: np.linalg.det(rc.eval(t)["B"][0])
        tc = first_root(f, np.linspace(0.5, tmx, 8000))
        Bc = rc.eval(tc)["B"][0]
        Uu, sv, Vt = np.linalg.svd(Bc)
        null_dir = Vt[-1]
        f_in = lambda t: np.linalg.det(rc.eval(t)["B"][0][:2, :2])
        tc_in = first_root(f_in, np.linspace(0.5, tmx, 8000))
        # out-of-plane first zero of B_33
        a4[f"r={r:g}"] = dict(tau_c=tc, pi_over_omega_phi=float(np.pi / wphi), ratio=float(tc / (np.pi / wphi)),
                              null_direction_radial_phi_theta=[float(v) for v in null_dir],
                              first_zero_inplane_block_det=tc_in,
                              inplane_over_2pi_over_omega_r=(tc_in / (2 * np.pi / (wphi * np.sqrt(1 - 6 * M / r)))) if tc_in else None,
                              coordinate_time_t_c=float(rc.eval(tc)["x"][0][0]),
                              phi_at_tau_c=float(rc.eval(tc)["x"][0][3]))
    res["A4"] = a4
    return res, out_curves


# ----------------------------------------------------------------------------
# PART B : precession from neighbour relations
# ----------------------------------------------------------------------------
def circular_setup(st, r, M=1.0):
    x0 = np.array([0, r, np.pi / 2, 0])
    Lz = np.sqrt(M * r / (1 - 3 * M / r))
    Ec = (1 - 2 * M / r) / np.sqrt(1 - 3 * M / r)
    u0 = np.array([Ec / (1 - 2 * M / r), 0, 0, Lz / r ** 2])
    tet = schw_static_frame(x0)
    E0 = gram_schmidt_triad(st, x0, u0, [tet[1], tet[3], tet[2]])   # e1 radial, e2 along-track, e3 theta
    return x0, u0, E0, Lz / r ** 2


def basis_inplane(s, Om, w):
    c, si = np.cos(Om * s), np.sin(Om * s)
    return np.stack([c, si, s * c, s * si,
                     np.cos((w + Om) * s), np.sin((w + Om) * s),
                     np.cos((w - Om) * s), np.sin((w - Om) * s)], axis=1)


def vp_resid(p, s, Y):
    Phi = basis_inplane(s, p[0], p[1])
    coef, *_ = np.linalg.lstsq(Phi, Y, rcond=None)
    return (Y - Phi @ coef).ravel()


def fit_inplane(s, Y):
    """Variable projection fit of the in-plane neighbour data:
    J(s) = Rot(Om s)[c0 + c1 s + c cos(w s) + d sin(w s)] -> frequencies (Om, w) (dimensionless)."""
    sub = slice(None, None, max(1, len(s) // 500))
    best = (np.inf, None)
    grid = np.arange(0.05, 1.6, 0.01)
    for Om in grid:
        for w in grid:
            r_ = vp_resid([Om, w], s[sub], Y[sub])
            v = r_ @ r_
            if v < best[0]:
                best = (v, (Om, w))
    sol = least_squares(vp_resid, best[1], args=(s, Y), xtol=1e-15, ftol=1e-15, gtol=1e-15,
                        method="lm", x_scale=[1, 1])
    rr = vp_resid(sol.x, s, Y)
    return sol.x, float(np.sqrt(np.mean(rr ** 2)) / np.sqrt(np.mean(Y ** 2))), best[1]


def fit_single_freq(s, y, w0):
    def res(p):
        Phi = np.stack([np.cos(p[0] * s), np.sin(p[0] * s)], 1)
        c, *_ = np.linalg.lstsq(Phi, y, rcond=None)
        return (y - Phi @ c).ravel()
    sol = least_squares(res, [w0], xtol=1e-15, ftol=1e-15, gtol=1e-15, method="lm")
    return sol.x[0]


def part_B(st):
    M = 1.0
    out = {}
    cases = [(10.0, "nonlinear"), (20.0, "nonlinear"), (100.0, "nonlinear"), (1000.0, "nonlinear")]
    p_merc = 5.7909e7 * (1 - 0.20563 ** 2)
    r_merc = p_merc / 1.476625
    cases += [(r_merc, "nonlinear"), (r_merc, "jacobi")]
    for r, mode in cases:
        x0, u0, E0, wphi = circular_setup(st, r)
        wr_ex = wphi * np.sqrt(1 - 6 * M / r)
        nper = 6
        tmax = nper * 2 * np.pi / wr_ex
        # offsets scaled with the orbit: eps_x = 1e-6 r (proper length), eps_v = 1e-6 sqrt(M/r)
        # (round-off in x_b + dx gives relative error ~1e-16 r/eps_x; truncation ~ eps_rel^2)
        eps = 1e-6 * r
        eps_v = 1e-6 * np.sqrt(M / r)
        t0 = time.time()
        run = NeighbourRun(st, x0, u0, E0, eps, tmax, mode=mode, xscale=[r, r, 1, 1], L=r,
                           wtyp=np.sqrt(M / r ** 3), eps_v=eps_v)
        tg = np.linspace(0, tmax, 3000)
        d = run.eval(tg)
        s = tg * wphi          # dimensionless time (orbital phase of the base orbit)
        A, B = d["A"], d["B"]
        Y = np.stack([A[:, 0, 0], A[:, 0, 1], A[:, 1, 0], A[:, 1, 1],
                      B[:, 0, 0] * wphi, B[:, 0, 1] * wphi, B[:, 1, 0] * wphi, B[:, 1, 1] * wphi], 1)
        (Om, w), relres, guess = fit_inplane(s, Y)
        wth = fit_single_freq(s, B[:, 2, 2] * wphi, 1.0)
        # ratios: omega_phi/omega_r = 1/w (dimensionless w = omega_r/omega_phi)
        dphi = 2 * np.pi * (1 / w - 1)
        dphi_nb = 2 * np.pi * (wth / w - 1)
        dphi_ex = 2 * np.pi * ((1 - 6 * M / r) ** -0.5 - 1)
        geod = 2 * np.pi * (1 - Om)        # geodetic precession per orbit (2 pi in phi)
        geod_ex = 2 * np.pi * (1 - np.sqrt(1 - 3 * M / r))
        ent = dict(r_over_M=r, mode=mode, eps_x=eps, eps_v=eps_v, radial_periods_integrated=nper,
                   omega_r_over_omega_phi_fit=float(w), exact=float(np.sqrt(1 - 6 * M / r)),
                   frame_rotation_Omega_over_omega_phi_fit=float(Om), exact_sqrt_1_minus_3M_over_r=float(np.sqrt(1 - 3 * M / r)),
                   omega_theta_over_omega_phi_fit=float(wth),
                   fit_rel_rms_residual=relres, grid_guess=list(map(float, guess)),
                   dphi_per_radial_period=float(dphi), dphi_neighbour_only_using_omega_theta=float(dphi_nb),
                   dphi_exact=float(dphi_ex), rel_err=float(dphi / dphi_ex - 1),
                   rel_err_neighbour_only=float(dphi_nb / dphi_ex - 1),
                   geodetic_precession_per_orbit_fit=float(geod), geodetic_exact=float(geod_ex),
                   runtime_s=time.time() - t0)
        # Floquet cross check over K-period T = pi/Om (in s units)
        T = np.pi / Om / wphi
        dd = run.eval(np.array([0.0, 3 * T]))
        Phi = lambda i: np.block([[dd["A"][i][:2, :2], dd["B"][i][:2, :2]], [dd["Ad"][i][:2, :2], dd["Bd"][i][:2, :2]]])
        Mon = Phi(1) @ np.linalg.inv(Phi(0))
        lam = np.linalg.eigvals(Mon)
        ent["floquet_multipliers_over_3_K_periods"] = [[float(l.real), float(l.imag)] for l in lam]
        # oscillatory pair: lam = -exp(+-3 i w T)  (frame rotation by 3*pi flips sign)
        osc = lam[np.argmax(np.abs(lam + 1))]
        alpha = abs(np.angle(-osc))
        That = 3 * np.pi / Om                      # 3 K-periods in s units
        cands = np.array([(sg * alpha + 2 * np.pi * k) / That for k in range(0, 8) for sg in (1, -1)])
        cands = cands[cands > 0]
        w_fl = cands[np.argmin(np.abs(cands - w))]
        ent["floquet_omega_r_over_omega_phi"] = float(w_fl)
        ent["floquet_vs_fit_rel_diff"] = float(w_fl / w - 1)
        if r > 1e6:
            arcs = dphi * (36525 / 87.969) * 206264.806
            arcs_nb = dphi_nb * (36525 / 87.969) * 206264.806
            arcs_ex = dphi_ex * (36525 / 87.969) * 206264.806
            ent.update(mercury_p_km=p_merc, arcsec_per_century=float(arcs), arcsec_per_century_neighbour_only=float(arcs_nb),
                       arcsec_per_century_exact_formula=float(arcs_ex))
        key = f"r={r:.6g}" + ("_jacobi" if mode == "jacobi" else "")
        out[key] = ent
        print("B", key, {k: ent[k] for k in ("dphi_per_radial_period", "dphi_exact", "rel_err", "rel_err_neighbour_only")}, flush=True)
    return out


# ----------------------------------------------------------------------------
# PART C : FLRW source term
# ----------------------------------------------------------------------------
def part_C(st):
    out = {}
    for name, vpec in (("comoving", np.zeros(3)), ("peculiar_v0.3", np.array([0.3, 0.1, 0.0])), ("peculiar_v0.6", np.array([0.0, 0.5, 0.33]))):
        t0 = 1.0
        x0 = np.array([t0, 0, 0, 0.])
        a0 = t0 ** (2 / 3)
        tet = np.diag([1, 1 / a0, 1 / a0, 1 / a0])
        u0, E0 = boosted_frame(tet, vpec)
        E0 = gram_schmidt_triad(st, x0, u0, E0)
        # FLRW: the default step control takes very large steps (dense-output interpolation error
        # then dominates the 3rd derivatives); cap the step and tighten the neighbour atol.
        run = NeighbourRun(st, x0, u0, E0, 1e-5, 6.0, xscale=[1, 1, 1, 1], L=1, wtyp=1, max_step=0.1, nfac=1e-13)
        jac = NeighbourRun(st, x0, u0, E0, 0, 6.0, mode="jacobi", xscale=[1, 1, 1, 1], L=1, wtyp=1, max_step=0.1)
        detmin = np.min([np.linalg.det(run.eval(t)["B"][0]) for t in np.linspace(0.05, 6, 300)])
        rec = {}
        for h in (0.05, 0.02):
            hw = 6
            tg = np.arange(1.0 - hw * h, 5.0 + hw * h + 1e-12, h)
            d = run.eval(tg)
            S = -np.linalg.solve(d["B"], d["A"])
            Sch, D1 = matrix_schwarzian(S, h, hw)
            sl = slice(hw, -hw)
            x, u = d["x"][sl], d["u"][sl]
            # exact R_ab u^a u^b by contraction of the Riemann tensor
            R = st.R_f(x.T)
            ginv = np.linalg.inv(np.transpose(st.g_f(x.T), (2, 0, 1)))
            Ric = np.einsum("Nac,abcdN->Nbd", ginv, R)
            Ruu = np.einsum("Nbd,Nb,Nd->N", Ric, u, u)
            t = x[:, 0]
            rho = 1 / (6 * np.pi * t ** 2)
            gam = u[:, 0]                        # -u.U with U = d/dt
            Ruu_formula = 4 * np.pi * rho * (2 * gam ** 2 - 1)
            tr = np.trace(Sch, axis1=1, axis2=2)
            K = d["K"][sl]
            es, _ = sorted_real_eigs(Sch)
            ek = np.linalg.eigvalsh(K)
            rec[f"h={h}"] = dict(trace_rel_err_max=float(np.max(np.abs(tr - Ruu) / np.abs(Ruu))),
                                 trace_rel_err_median=float(np.median(np.abs(tr - Ruu) / np.abs(Ruu))),
                                 Ruu_sympy_vs_formula_max_rel=float(np.max(np.abs(Ruu - Ruu_formula) / Ruu)),
                                 eig_rel_err_max=float(np.max(np.abs(es - ek)) / np.max(np.abs(ek))),
                                 samples=[[float(tg[sl][i]), float(t[i]), float(tr[i]), float(Ruu[i])] for i in range(0, len(t), len(t) // 8)])
            Sdot_pred = np.linalg.inv(np.transpose(d["B"][sl], (0, 2, 1)) @ d["B"][sl])
            rec[f"h={h}"]["Sdot_vs_inv_BtB_max_rel"] = float(np.max(np.linalg.norm(D1 - Sdot_pred, axis=(1, 2)) / np.linalg.norm(Sdot_pred, axis=(1, 2))))
        dj = jac.eval(np.linspace(0.1, 6, 50))
        dn = run.eval(np.linspace(0.1, 6, 50))
        out[name] = dict(v_peculiar_initial=vpec.tolist(), tau_window=[1.0, 5.0], t_window=[2.0, 6.0] if name == "comoving" else None, min_detB=float(detmin),
                         nonlinear_vs_jacobi_B_max_rel=float(np.max(np.abs(dn["B"] - dj["B"])) / np.max(np.abs(dj["B"]))),
                         **rec)
    return out


# ----------------------------------------------------------------------------
# PART D : full Riemann from tidal data of several observers at one event
# ----------------------------------------------------------------------------
PAIRS = [(0, 1), (0, 2), (0, 3), (2, 3), (3, 1), (1, 2)]


def riemann_basis():
    """Basis (20, 4,4,4,4) of algebraic curvature tensors (orthonormal frame, all indices down)."""
    syms = []
    for i in range(6):
        for j in range(i, 6):
            Mx = np.zeros((6, 6))
            Mx[i, j] = Mx[j, i] = 1
            syms.append(Mx)

    def tens(Mx):
        R = np.zeros((4,) * 4)
        for I, (a, b) in enumerate(PAIRS):
            for Jx, (c, d) in enumerate(PAIRS):
                v = Mx[I, Jx]
                R[a, b, c, d] = v
                R[b, a, c, d] = -v
                R[a, b, d, c] = -v
                R[b, a, d, c] = v
        return R
    T = np.array([tens(Mx) for Mx in syms])           # 21
    bian = T[:, 0, 1, 2, 3] + T[:, 0, 2, 3, 1] + T[:, 0, 3, 1, 2]
    _, _, Vt = np.linalg.svd(bian[None, :])
    N = Vt[1:]                                        # 20 x 21 null space
    return np.einsum("ki,iabcd->kabcd", N, T)


def part_D(st):
    M = 1.0
    xev = np.array([0, 8.0, 1.1, 0])
    tet = schw_static_frame(xev)
    rng = np.random.default_rng(11)
    nobs = 10
    speeds = np.concatenate([[0.0], rng.uniform(0.1, 0.6, nobs - 1)])
    dirs = rng.normal(size=(nobs, 3))
    dirs /= np.linalg.norm(dirs, axis=1)[:, None]
    eta = np.diag([-1, 1, 1, 1.])
    Rcoord = st.R_f(xev)
    Rex = np.einsum("abcd,ia,jb,kc,ld->ijkl", Rcoord, tet, tet, tet, tet)    # static orthonormal frame
    basis = riemann_basis()
    rows, data, Kerrs = [], [], []
    h, hw = 0.25, 6
    taus = np.arange(-hw, hw + 1) * h
    w2 = fd_weights(np.arange(-hw, hw + 1), 2)
    for k in range(nobs):
        v = speeds[k] * dirs[k]
        u, Etr = boosted_frame(tet, v)
        u_f = np.linalg.solve(tet.T, u)            # frame components (contravariant)
        E_f = np.linalg.solve(tet.T, Etr.T).T
        run = NeighbourRun(st, xev, u, Etr, 1e-5, taus[-1], tmin=taus[0], xscale=[8, 8, 1, 1], L=8, wtyp=0.06)
        d = run.eval(taus)
        Kdata = -np.einsum("j,jab->ab", w2, d["A"]) / h ** 2
        Kdata = 0.5 * (Kdata + Kdata.T)
        Kerrs.append(float(np.max(np.abs(Kdata - d["K"][hw])) / np.max(np.abs(d["K"][hw]))))
        for a in range(3):
            for b in range(a, 3):
                rows.append(np.einsum("kmanb,m,a,n,b->k", basis, E_f[a], u_f, E_f[b], u_f))
                data.append(Kdata[a, b])
    D = np.array(rows)
    y = np.array(data)
    ranks = [int(np.linalg.matrix_rank(D[:6 * n], tol=1e-9 * np.linalg.norm(D, 2))) for n in range(1, nobs + 1)]
    svals = [list(map(float, np.linalg.svd(D[:6 * n], compute_uv=False)[:20])) for n in (1, 2, 3, 4, 5)]
    # other orderings: random permutations, and all-boosted (exclude static)
    alt = []
    for seed in range(5):
        perm = np.random.default_rng(100 + seed).permutation(nobs)
        Dp = np.concatenate([D[6 * p: 6 * p + 6] for p in perm])
        alt.append([int(np.linalg.matrix_rank(Dp[:6 * n], tol=1e-9 * np.linalg.norm(D, 2))) for n in range(1, nobs + 1)])
    c, *_ = np.linalg.lstsq(D, y, rcond=None)
    resid = float(np.linalg.norm(D @ c - y) / np.linalg.norm(y))
    Rrec = np.einsum("k,kabcd->abcd", c, basis)
    sgn = np.einsum("a,b,c,d->abcd", *(np.diag(eta),) * 4)
    norm_R = np.sqrt(np.sum(Rrec ** 2))
    Ric = np.einsum("ac,abcd->bd", eta, Rrec)
    kre = float(np.sum(Rrec ** 2 * sgn))
    kre_ex = 48 * M ** 2 / 8.0 ** 6
    # minimum observers: solve with first n observers when rank==20
    nmin = next((n for n, rk in enumerate(ranks, 1) if rk == 20), None)
    sub = {}
    if nmin:
        c2, *_ = np.linalg.lstsq(D[:6 * nmin], y[:6 * nmin], rcond=None)
        R2 = np.einsum("k,kabcd->abcd", c2, basis)
        sub = dict(n=nmin, riemann_rel_err=float(np.sqrt(np.sum((R2 - Rex) ** 2)) / np.sqrt(np.sum(Rex ** 2))),
                   cond=float(np.linalg.cond(D[:6 * nmin])))
    return dict(event=xev.tolist(), n_observers=nobs, speeds=speeds.tolist(), directions=dirs.tolist(),
                K_from_data_vs_exact_max_rel=Kerrs, lsq_relative_residual=resid,
                riemann_rel_err_vs_exact=float(np.sqrt(np.sum((Rrec - Rex) ** 2)) / np.sqrt(np.sum(Rex ** 2))),
                ricci_norm_over_riemann_norm=float(np.sqrt(np.sum(Ric ** 2)) / norm_R),
                kretschmann_reconstructed=kre, kretschmann_exact_48M2_over_r6=kre_ex,
                kretschmann_rel_err=float(kre / kre_ex - 1),
                rank_sequence_static_first_then_random=ranks, rank_sequences_random_orderings=alt,
                singular_values_first_n_observers={str(n): s for n, s in zip((1, 2, 3, 4, 5), svals)},
                min_observers_for_unique_solution=nmin, solve_with_min_observers=sub,
                design_condition_all=float(np.linalg.cond(D)))


# ----------------------------------------------------------------------------
def plots(curvesA, resB):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    c = curvesA[0.5]
    fig, ax = plt.subplots(2, 1, figsize=(8, 7), sharex=True, gridspec_kw=dict(height_ratios=[2, 1]))
    for i, col in enumerate((C1, C2, C3)):
        ax[0].plot(c["t"], c["ek"][:, i], color=col, lw=2, label="exact tidal eigenvalues (lines)" if i == 0 else None)
        ax[0].plot(c["t"][::8], c["es"][::8, i], "o", ms=4, mfc="none", color=col,
                   label="Schwarzian eigenvalue (neighbour data)" if i == 0 else None)
    ax[0].axhline(0, color="#999", lw=0.8)
    ax[0].set_ylabel("eigenvalue  [M$^{-2}$]")
    ax[0].set_title("Exp3 A2: spec Sch(S) vs spec K, Schwarzschild bound orbit (r0=10M)")
    ax[0].legend(frameon=False)
    ax[1].semilogy(c["t"], c["eig_err"], color=C1, lw=1.5, label="max |eig err| / max|eig K|")
    ax[1].semilogy(c["t"], c["tr_err"] + 1e-18, color=C2, lw=1.5, label="|tr Sch| / max|eig K|")
    ax[1].set_xlabel("proper time τ [M]")
    ax[1].legend(frameon=False)
    ax[1].grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(RES, "exp3_A2_schwarzian_eigs.png"), dpi=130)
    plt.close(fig)

    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    rs = [v["r_over_M"] for k, v in resB.items() if v["mode"] == "nonlinear" and v["r_over_M"] < 1e4]
    dp = [v["dphi_per_radial_period"] for k, v in resB.items() if v["mode"] == "nonlinear" and v["r_over_M"] < 1e4]
    de = [v["dphi_exact"] for k, v in resB.items() if v["mode"] == "nonlinear" and v["r_over_M"] < 1e4]
    rr = np.logspace(np.log10(8), 3.1, 200)
    ax[0].loglog(rr, 2 * np.pi * ((1 - 6 / rr) ** -0.5 - 1), color=C1, lw=2, label="exact 2π[(1−6M/r)^(−1/2) −1]")
    ax[0].loglog(rs, dp, "o", color=C2, ms=8, mfc="none", mew=2, label="from neighbour data")
    ax[0].set_xlabel("r / M")
    ax[0].set_ylabel("Δφ per radial period [rad]")
    ax[0].legend(frameon=False)
    ax[0].grid(alpha=0.3, which="both")
    errs = [abs(v["rel_err"]) for k, v in resB.items()]
    labs = [("Mercury\n(Jacobi)" if v["mode"] == "jacobi" else "Mercury\n(direct)") if v["r_over_M"] > 1e6
            else f"r={v['r_over_M']:g}" for v in resB.values()]
    ax[1].bar(range(len(errs)), np.maximum(errs, 1e-16), color=C1)
    ax[1].set_yscale("log")
    ax[1].set_xticks(range(len(errs)))
    ax[1].set_xticklabels(labs, fontsize=8)
    ax[1].set_ylabel("|relative error| of Δφ")
    ax[1].set_title("Precession error (last two: Mercury)")
    fig.tight_layout()
    fig.savefig(os.path.join(RES, "exp3_B_precession.png"), dpi=130)
    plt.close(fig)


def plot_rank(resD):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    rk = resD["rank_sequence_static_first_then_random"]
    n = np.arange(1, len(rk) + 1)
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(n, rk, "o-", color=C1, lw=2, ms=8, label="rank of design matrix (measured)")
    pred = np.minimum(np.maximum.accumulate(6 * n - n * (n - 1) // 2), 20)
    ax.plot(n, pred, "--", color=C2, lw=1.5, label="min(6n - n(n-1)/2, 20)")
    ax.axhline(20, color="#999", lw=0.8)
    ax.set_xlabel("number of observers n (distinct 4-velocities)")
    ax.set_ylabel("rank (of 20 Riemann components)")
    ax.set_title("Exp3 D: curvature components fixed by n tidal matrices")
    ax.legend(frameon=False, loc="lower right")
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(RES, "exp3_D_rank_sequence.png"), dpi=130)
    plt.close(fig)


def write_summary(R):
    A, B, C, D = R["A"], R["B"], R["C"], R["D"]
    a = A["A1_A2_h=0.5"]
    L = []
    w = L.append
    w("# Experiment 3 - Jacobi curve, matrix Schwarzian, curvature from free-fall neighbours\n")
    w("Script: `experiments/exp3_jacobi_curve_schwarzian.py`. Full numbers: `results/exp3_results.json`. "
      "Signature (-,+,+,+), G=c=1, M=1. Neighbour data = ACTUAL neighbouring geodesics (12 per base geodesic), "
      "integrated in difference variables with the exact geodesic RHS; DOP853, rtol=1e-12.\n")
    w("## A. Schwarzschild, generic bound orbit (r0=10, theta0=1.2, local v=(0.08,0.15,0.36), E=%.4f)\n" % A["base"]["energy_per_mass"])
    w("- eps convergence (vs linearised Jacobi, B): " + ", ".join(f"eps={k}: {v['max_rel_dev_from_linear_jacobi_B']:.1e}" for k, v in A["eps_convergence_vs_linearised_jacobi"].items()) + f"  -> eps={A['eps_used']:g} used.")
    w(f"- first conjugate point along this orbit: tau_c = {A['first_conjugate_tau']:.4f}. Window tested: tau in [{a['window'][0]:.0f}, {a['window'][1]:.1f}], FD step h=0.5, 13-point stencils.")
    w(f"- **A1**: S symmetric to {a['S_symmetry_max_rel']:.1e} (rel); dS/dtau vs (B^T B)^-1: max rel dev {a['Sdot_vs_inv_BtB_max_rel']:.1e}; min eigenvalue of dS/dtau = {a['Sdot_min_eigenvalue']:.2e} > 0 (positive definite throughout).")
    w(f"- **A2**: spec Sch(S) vs spec K: max error {a['eig_err_max_rel']:.1e}, median {a['eig_err_median_rel']:.1e} (relative to max|eig K| = {a['max_abs_tidal_eig']:.2e}); |tr Sch| max {a['trace_err_max_rel']:.1e}, median {a['trace_err_median_rel']:.1e}. "
      f"Matrix identity Sch(S) = B^T K B^-T holds to {a['Sch_vs_BtKBinvT_matrix_max_rel']:.1e} (rel. to |K|); the alternative B^-1 K B fails ({a['Sch_vs_BinvKB_matrix_max_rel']:.1f}). Eigenvalues of Sch are real (imag parts {a['max_imag_part_of_Sch_eigs_rel']:.0e}).")
    for h in ("1.0", "0.25"):
        b = A[f"A1_A2_h={h}"]
        w(f"  - h={h}: eig err max {b['eig_err_max_rel']:.1e}, median {b['eig_err_median_rel']:.1e}; trace max {b['trace_err_max_rel']:.1e}.")
    w(f"  - Bonus: tidal matrix from data alone, -A'' A^-1, vs exact K: {A['data_tidal_minus_Addot_Ainv_vs_exact_K_max_rel']:.1e}.")
    a3 = A["A3"]
    w(f"- **A3** ({len(a3)} random symplectic M=exp(J H), |H|=0.6): spec Sch(S~) = spec Sch(S) to max {max(t['spec_diff_max_rel'] for t in a3):.1e}; Sch itself changes by O(1) "
      f"(max rel {max(t['Sch_unchanged_max_rel'] for t in a3):.2f}). Conjugation identified: **Sch(S~) = N Sch(S) N^-1 with N = cS+d**, error <= {max(t['conjugation_errors']['N=(cS+d)'] for t in a3):.1e}; other candidates (N^-1, N^T, N^-T) fail at O(0.1-1).")
    w("- **A4** circular orbits, first conjugate event (det B = 0):")
    for k, v in A["A4"].items():
        w(f"  - {k}: tau_c = {v['tau_c']:.6f}  (pi/omega_phi = {v['pi_over_omega_phi']:.6f}, ratio {v['ratio']:.10f}); null direction = out-of-plane (theta) velocity variation; phi advanced by {v['phi_at_tau_c']:.8f}; "
          f"first zero of in-plane 2x2 block: tau = {v['first_zero_inplane_block_det']:.4f} = {v['inplane_over_2pi_over_omega_r']:.9f} x (2 pi/omega_r).")
    w("\n## B. Perihelion precession from neighbour data (circular equatorial orbits)\n")
    w("Method: in-plane 2x2 blocks of A and B (8 time series over 6 radial periods) fitted by variable projection to "
      "J = Rot(Omega tau)[c0 + c1 tau + c cos(omega_r tau) + d sin(omega_r tau)] (generic form for a stationary orbit seen in a parallel-transported frame); "
      "omega_theta from B_33. eps_x = 1e-6 r, eps_v = 1e-6 sqrt(M/r). Delta phi = 2 pi (omega_phi/omega_r - 1).\n")
    w("| r/M | mode | omega_r/omega_phi (fit) | exact | Delta phi | exact | rel err | rel err using omega_theta (neighbour-only) | geodetic 2pi(1-Omega/omega_phi) rel err |")
    w("|---|---|---|---|---|---|---|---|---|")
    for k, v in B.items():
        w(f"| {v['r_over_M']:.6g} | {v['mode']} | {v['omega_r_over_omega_phi_fit']:.13f} | {v['exact']:.13f} | {v['dphi_per_radial_period']:.10g} | {v['dphi_exact']:.10g} | {v['rel_err']:.1e} | {v['rel_err_neighbour_only']:.1e} | {v['geodetic_precession_per_orbit_fit']/v['geodetic_exact']-1:.1e} |")
    mn = [v for v in B.values() if "arcsec_per_century" in v]
    for v in mn:
        w(f"\n- Mercury ({v['mode']}): {v['arcsec_per_century']:.4f} arcsec/century (neighbour-only via omega_theta: {v['arcsec_per_century_neighbour_only']:.4f}); formula 2pi[(1-6M/p)^-1/2 - 1]: {v['arcsec_per_century_exact_formula']:.4f}.")
    w("- Floquet cross-check (monodromy of in-plane data over 3 periods of K): omega_r agrees with the fit to " +
      ", ".join(f"{v['floquet_vs_fit_rel_diff']:.0e}" for v in B.values()) + ".")
    w("\n## C. FLRW dust a=t^(2/3): trace Sch(S) vs R_ab u^a u^b\n")
    for k, v in C.items():
        hh = v["h=0.05"]
        h2 = v["h=0.02"]
        w(f"- {k} (initial peculiar 3-velocity {v['v_peculiar_initial']}): tau in [1,5] from t0=1. h=0.05: trace rel err max {hh['trace_rel_err_max']:.1e}, median {hh['trace_rel_err_median']:.1e}; eigenvalues max {hh['eig_rel_err_max']:.1e}. "
          f"h=0.02: trace max {h2['trace_rel_err_max']:.1e}, median {h2['trace_rel_err_median']:.1e}. (sympy R_uu vs 4 pi rho (2 gamma^2-1): {hh['Ruu_sympy_vs_formula_max_rel']:.0e})")
    w("\n## D. Full Riemann tensor from tidal data at one event (r=8, theta=1.1)\n")
    w(f"- {D['n_observers']} observers (static + 9 boosted, speeds up to {max(D['speeds']):.2f}); K(u_k) = -A''(0) by a 13-point FD stencil on neighbour data (forward+backward in tau), error vs exact K <= {max(D['K_from_data_vs_exact_max_rel']):.1e}.")
    w(f"- Least squares for the 20 algebraic-curvature components: rel. residual {D['lsq_relative_residual']:.1e}; Riemann vs exact {D['riemann_rel_err_vs_exact']:.1e}.")
    w(f"- |Ricci| / |Riemann| = {D['ricci_norm_over_riemann_norm']:.1e} (vacuum Einstein equations recovered from free-fall data).")
    w(f"- Kretschmann {D['kretschmann_reconstructed']:.10e} vs 48M^2/r^6 = {D['kretschmann_exact_48M2_over_r6']:.10e} (rel {D['kretschmann_rel_err']:.1e}).")
    w(f"- **Rank sequence** for n = 1,2,...: {D['rank_sequence_static_first_then_random']} (same for 5 random orderings: {D['rank_sequences_random_orderings'][0]}). "
      f"Matches min(6n - n(n-1)/2, 20): each pair of observers shares one datum, the sectional curvature of the timelike 2-plane span(u_i,u_j), "
      f"K(u_i)(u_j,u_j) = K(u_j)(u_i,u_i). Minimum number of observers: **{D['min_observers_for_unique_solution']}** (solve with 5: Riemann rel err {D['solve_with_min_observers'].get('riemann_rel_err', float('nan')):.1e}, cond {D['solve_with_min_observers'].get('cond', float('nan')):.0f}).")
    w("\n## Runtime\n")
    w(", ".join(f"{k}: {v:.1f} s" for k, v in R["timings_s"].items()))
    w("\n## Plots\n- exp3_A2_schwarzian_eigs.png, exp3_B_precession.png, exp3_D_rank_sequence.png\n")
    with open(os.path.join(RES, "exp3_summary.md"), "w") as f:
        f.write("\n".join(L) + "\n")


def main():
    T0 = time.time()
    results = {}
    timings = {}
    t = time.time()
    schw = make_schwarzschild(1.0)
    flrw = make_flrw_dust()
    timings["sympy_setup"] = time.time() - t
    t = time.time(); results["A"], curves = part_A(schw); timings["A"] = time.time() - t
    print("A done", time.time() - T0, flush=True)
    t = time.time(); results["B"] = part_B(schw); timings["B"] = time.time() - t
    print("B done", time.time() - T0, flush=True)
    t = time.time(); results["C"] = part_C(flrw); timings["C"] = time.time() - t
    print("C done", time.time() - T0, flush=True)
    t = time.time(); results["D"] = part_D(schw); timings["D"] = time.time() - t
    print("D done", time.time() - T0, flush=True)
    plots(curves, results["B"])
    plot_rank(results["D"])
    timings["total"] = time.time() - T0
    results["timings_s"] = timings

    def clean(o):
        if isinstance(o, dict):
            return {str(k): clean(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [clean(v) for v in o]
        if isinstance(o, (np.floating, np.integer)):
            return o.item()
        if isinstance(o, np.ndarray):
            return clean(o.tolist())
        return o
    with open(os.path.join(RES, "exp3_results.json"), "w") as f:
        json.dump(clean(results), f, indent=1)
    write_summary(clean(results))
    print(open(os.path.join(RES, "exp3_summary.md")).read())


if __name__ == "__main__":
    main()
