#!/usr/bin/env python3
"""
Experiment 1: free-fall paths as a projective structure (the "cubic law").

From unparametrized trajectory data only (points (t,r,theta,phi) along
Schwarzschild timelike geodesics through an event x0), estimate w^i = dx^i/dt and
d^2x^i/dt^2 at x0 and least-squares fit the 36 independent components of the
trace-free Thomas projective symbols Pi^a_bc using

    d^2x^i/dt^2 = -Pi^i_ab v^a v^b + w^i Pi^0_ab v^a v^b ,   v = (1, w).

Negative control: charged particles with a Lorentz force from the test field
A_phi = B r^2 sin^2(theta) / 2 (fixed q/m = 1, and random q/m per particle).

Conventions: signature (-,+,+,+), G=c=1, M=1.
Outputs: results/exp1_results.json, results/exp1_residuals.png
"""
import json
import os
import time

import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
os.makedirs(RES, exist_ok=True)

rng = np.random.default_rng(20261130)
M = 1.0
X0 = np.array([0.0, 8.0, 1.1, 0.3])
NTRAJ = 80
B_FIELD = 0.05
HT = 0.3            # half-window in coordinate time used for the local fit
NPTS = 61           # points kept per trajectory (unparametrized samples)
DEG = 8             # degree of local polynomial fit x^i(t)

# ---------------------------------------------------------------- symbolic
t, r, th, ph = sp.symbols("t r theta phi", real=True)
X = [t, r, th, ph]
f = 1 - 2 * M / r
g = sp.diag(-f, 1 / f, r**2, r**2 * sp.sin(th) ** 2)
ginv = g.inv()
Gam = [[[sp.simplify(sum(ginv[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b])
                                        - sp.diff(g[b, c], X[d])) for d in range(4)) / 2)
         for c in range(4)] for b in range(4)] for a in range(4)]
Gam_f = sp.lambdify(X, Gam, "numpy")
ginv_f = sp.lambdify(X, ginv, "numpy")
g_f = sp.lambdify(X, g, "numpy")

# test field: A_phi = B r^2 sin^2 / 2 ; F_ab = d_a A_b - d_b A_a (lower)
Aphi = B_FIELD * r**2 * sp.sin(th) ** 2 / 2
Alow = [0, 0, 0, Aphi]
F = sp.Matrix(4, 4, lambda a, b: sp.diff(Alow[b], X[a]) - sp.diff(Alow[a], X[b]))
Fmix = sp.simplify(ginv * F)          # F^a_b
Fmix_f = sp.lambdify(X, Fmix, "numpy")


def Gam_num(x):
    return np.array(Gam_f(*x), dtype=float)


def exact_Pi(x):
    G = Gam_num(x)
    tr = np.einsum("ddc->c", G)
    Pi = G.copy()
    for a in range(4):
        Pi[a, a, :] -= tr / 5
        Pi[a, :, a] -= tr / 5
    return Pi


PI_EXACT = exact_Pi(X0)


# ---------------------------------------------------------------- dynamics
def rhs(tau, y, qm):
    x, u = y[:4], y[4:]
    G = Gam_num(x)
    du = -np.einsum("abc,b,c->a", G, u, u)
    if qm != 0.0:
        du = du + qm * np.array(Fmix_f(*x), dtype=float) @ u
    return np.concatenate([u, du])


def initial_u(x, speed, n):
    """Local static-observer frame: speed in unit direction n (r,theta,phi)."""
    gam = 1 / np.sqrt(1 - speed**2)
    fr = 1 - 2 * M / x[1]
    u = np.array([gam / np.sqrt(fr),
                  gam * speed * n[0] * np.sqrt(fr),
                  gam * speed * n[1] / x[1],
                  gam * speed * n[2] / (x[1] * np.sin(x[2]))])
    gg = np.array(g_f(*x), dtype=float)
    assert abs(u @ gg @ u + 1) < 1e-12
    return u


def trajectory_points(u0, qm):
    """Integrate in proper time both ways, then return ONLY points (t,r,th,ph)."""
    tau_max = 1.6 * HT / u0[0]
    pts = []
    for sgn in (+1, -1):
        sol = solve_ivp(rhs, (0, sgn * tau_max), np.concatenate([X0, u0]), args=(qm,),
                        method="DOP853", rtol=1e-12, atol=1e-14, dense_output=True)
        assert sol.success
        taus = np.linspace(0, sgn * tau_max, 400)
        pts.append(sol.sol(taus)[:4].T)
    P = np.vstack([pts[1][::-1], pts[0][1:]])
    # --- proper time is discarded here; only the point set remains ---
    P = P[np.abs(P[:, 0] - X0[0]) <= HT]
    # resample to NPTS points (unparametrized: we just thin the point set)
    idx = np.linspace(0, len(P) - 1, NPTS).round().astype(int)
    return P[idx]


def derivs_from_points(P):
    """Local polynomial fit of x^i as functions of t; return w and a at t=t0."""
    s = (P[:, 0] - X0[0]) / HT
    V = np.vander(s, DEG + 1, increasing=True)
    w = np.zeros(3)
    acc = np.zeros(3)
    for i in range(3):
        c, *_ = np.linalg.lstsq(V, P[:, i + 1] - X0[i + 1], rcond=None)
        w[i] = c[1] / HT
        acc[i] = 2 * c[2] / HT**2
    return w, acc


# ------------------------------------------------- linear model for Pi
PAIRS = [(b, c) for b in range(4) for c in range(b, 4)]          # 10
NFULL = 40                                                          # (a, pair)


def full_index(a, b, c):
    if b > c:
        b, c = c, b
    return a * 10 + PAIRS.index((b, c))


# trace-free constraint: sum_a Pi^a_{a c} = 0 for each c
Ctr = np.zeros((4, NFULL))
for c in range(4):
    for a in range(4):
        Ctr[c, full_index(a, a, c)] += 1.0
_, _, Vt = np.linalg.svd(Ctr)
BASIS = Vt[4:].T                    # 40 x 36 orthonormal basis of trace-free Pi
assert BASIS.shape == (40, 36)


def rows_for(w):
    v = np.concatenate([[1.0], w])
    R = np.zeros((3, NFULL))
    for i in range(3):
        for (b, c) in PAIRS:
            m = (1.0 if b == c else 2.0) * v[b] * v[c]
            R[i, full_index(i + 1, b, c)] -= m
            R[i, full_index(0, b, c)] += w[i] * m
    return R @ BASIS


def to_tensor(pfull):
    Pi = np.zeros((4, 4, 4))
    for a in range(4):
        for (b, c) in PAIRS:
            Pi[a, b, c] = Pi[a, c, b] = pfull[full_index(a, b, c)]
    return Pi


def fit(data):
    A = np.vstack([rows_for(d["w"]) for d in data])
    b = np.concatenate([d["acc"] for d in data])
    p, *_ = np.linalg.lstsq(A, b, rcond=None)
    res = A @ p - b
    rel_rms = np.linalg.norm(res) / np.linalg.norm(b)
    per = [np.linalg.norm(res[3 * k:3 * k + 3]) / np.linalg.norm(b[3 * k:3 * k + 3])
           for k in range(len(data))]
    Pi = to_tensor(BASIS @ p)
    err = np.max(np.abs(Pi - PI_EXACT))
    cond = np.linalg.cond(A)
    return dict(rel_rms=rel_rms, per=per, Pi=Pi, max_abs_err=err, cond=cond)


# ------------------------------------------------------------- run
def make_data(qm_mode):
    data = []
    for k in range(NTRAJ):
        n = rng.normal(size=3)
        n /= np.linalg.norm(n)
        speed = 0.9 * rng.uniform() ** 0.5 if k >= 4 else [0.05, 0.3, 0.6, 0.9][k]
        if qm_mode == "neutral":
            qm = 0.0
        elif qm_mode == "fixed":
            qm = 1.0
        else:
            qm = rng.uniform(-1.0, 1.0)
        u0 = initial_u(X0, speed, n)
        P = trajectory_points(u0, qm)
        w, acc = derivs_from_points(P)
        data.append(dict(speed=speed, qm=qm, w=w, acc=acc, n=n))
    return data


# Check of the derivative estimator against the exact geodesic RHS (neutral):
def exact_acc(w):
    v = np.concatenate([[1.0], w])
    G = Gam_num(X0)
    q = np.einsum("abc,b,c->a", G, v, v)
    return -q[1:] + w * q[0]


results = {"config": dict(M=M, x0=X0.tolist(), ntraj=NTRAJ, B=B_FIELD, half_window_t=HT,
                          npts=NPTS, poly_degree=DEG, integrator="DOP853 rtol=1e-12 atol=1e-14")}
cases = {}
for mode in ["neutral", "fixed", "random"]:
    data = make_data(mode)
    F_all = fit(data)
    est_err = None
    if mode == "neutral":
        est_err = max(np.max(np.abs(d["acc"] - exact_acc(d["w"]))) for d in data)
    # scaling with number of trajectories (random subsets)
    scaling = []
    for ns in [12, 13, 15, 20, 30, 40, 60, 80]:
        rr, ee, cc = [], [], []
        for rep in range(20 if ns < 80 else 1):
            sub = rng.choice(NTRAJ, size=ns, replace=False) if ns < 80 else np.arange(80)
            Fs = fit([data[i] for i in sub])
            rr.append(Fs["rel_rms"]); ee.append(Fs["max_abs_err"]); cc.append(Fs["cond"])
        scaling.append(dict(ntraj=ns, median_rel_rms=float(np.median(rr)),
                            median_max_abs_err=float(np.median(ee)),
                            worst_max_abs_err=float(np.max(ee)),
                            median_cond=float(np.median(cc))))
    cases[mode] = dict(
        rel_rms=float(F_all["rel_rms"]),
        max_abs_err_vs_exact_Pi=float(F_all["max_abs_err"]),
        max_abs_exact_Pi=float(np.max(np.abs(PI_EXACT))),
        cond=float(F_all["cond"]),
        per_traj_residual=[float(x) for x in F_all["per"]],
        speeds=[float(d["speed"]) for d in data],
        qm=[float(d["qm"]) for d in data],
        derivative_estimator_max_err=None if est_err is None else float(est_err),
        scaling=scaling,
    )
    if mode == "neutral":
        cases[mode]["Pi_fit_nonzero"] = {
            f"Pi^{a}_{b}{c}": [float(F_all["Pi"][a, b, c]), float(PI_EXACT[a, b, c])]
            for a in range(4) for (b, c) in PAIRS if abs(PI_EXACT[a, b, c]) > 1e-12}
    print(f"[{mode}] rel_rms={F_all['rel_rms']:.3e}  max|Pi-Pi_exact|={F_all['max_abs_err']:.3e}"
          f"  cond={F_all['cond']:.2e}" + (f"  deriv-est err={est_err:.2e}" if est_err else ""))
    for s in scaling:
        print("    n=%2d  med rel_rms=%.3e  med maxerr=%.3e  worst maxerr=%.3e  cond=%.1e" %
              (s["ntraj"], s["median_rel_rms"], s["median_max_abs_err"], s["worst_max_abs_err"],
               s["median_cond"]))

results["cases"] = cases
results["exact_Pi_nonzero"] = {f"Pi^{a}_{b}{c}": float(PI_EXACT[a, b, c])
                               for a in range(4) for (b, c) in PAIRS if abs(PI_EXACT[a, b, c]) > 1e-12}
results["runtime_s"] = time.time() - T0
with open(os.path.join(RES, "exp1_results.json"), "w") as fh:
    json.dump(results, fh, indent=1)

# ------------------------------------------------------------- plot
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

fig, ax = plt.subplots(figsize=(7, 4.5))
style = {"neutral": ("#1f5fa8", "o", "neutral (geodesic)"),
         "fixed": ("#c4512b", "s", "charged, q/m = 1"),
         "random": ("#2e8b57", "^", "charged, q/m ~ U(-1,1)")}
for mode, (col, mk, lab) in style.items():
    c = cases[mode]
    ax.scatter(c["speeds"], c["per_traj_residual"], s=18, marker=mk, color=col,
               label=f"{lab}: global rel. RMS = {c['rel_rms']:.1e}")
ax.set_yscale("log")
ax.set_xlabel("local speed |v| (static frame)")
ax.set_ylabel("per-trajectory relative residual of best cubic fit")
ax.set_title("Cubic path law at x0=(0,8,1.1,0.3), Schwarzschild M=1")
ax.legend(fontsize=8, loc="center right")
ax.grid(alpha=0.3, which="both")
fig.tight_layout()
fig.savefig(os.path.join(RES, "exp1_residuals.png"), dpi=140)
print("runtime %.1f s" % (time.time() - T0))
