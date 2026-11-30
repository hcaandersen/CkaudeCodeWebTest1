r"""Symbolic derivation for exp4: vacuum Einstein equations for the
freely-falling plane-symmetric lattice metric
    ds^2 = -dt^2 + X^2 dx^2 + Y^2 dy^2 + L^2 dz^2,   X,Y,L functions of (t,z).

Returns evolution equations (solved for X_tt, Y_tt, L_tt from R_xx=R_yy=R_zz=0),
constraints C_H = G_tt, C_M = G_tz, and tidal frame components R_{\hat i t \hat i t}.
"""
import sympy as sp

t, z, x, y = sp.symbols('t z x y', real=True)
X = sp.Function('X')(t, z)
Y = sp.Function('Y')(t, z)
L = sp.Function('L')(t, z)
coords = [t, x, y, z]
g = sp.diag(-1, X**2, Y**2, L**2)
ginv = g.inv()
n = 4


def christoffel():
    Gam = [[[0]*n for _ in range(n)] for _ in range(n)]
    for a in range(n):
        for b in range(n):
            for c in range(n):
                Gam[a][b][c] = sp.simplify(sum(ginv[a, d]*(sp.diff(g[d, b], coords[c]) + sp.diff(g[d, c], coords[b])
                                                         - sp.diff(g[b, c], coords[d])) for d in range(n))/2)
    return Gam


def riemann(Gam):
    # R^a_{bcd}
    R = {}
    for a in range(n):
        for b in range(n):
            for c in range(n):
                for d in range(n):
                    expr = sp.diff(Gam[a][b][d], coords[c]) - sp.diff(Gam[a][b][c], coords[d])
                    expr += sum(Gam[a][c][e]*Gam[e][b][d] - Gam[a][d][e]*Gam[e][b][c] for e in range(n))
                    R[(a, b, c, d)] = sp.simplify(expr)
    return R


def derive():
    Gam = christoffel()
    Riem = riemann(Gam)
    Ric = sp.zeros(n)
    for b in range(n):
        for d in range(n):
            Ric[b, d] = sp.simplify(sum(Riem[(a, b, a, d)] for a in range(n)))
    Rs = sp.simplify(sum(ginv[a, b]*Ric[a, b] for a in range(n) for b in range(n)))
    G = sp.simplify(Ric - Rs*g/2)
    Xtt, Ytt, Ltt = sp.diff(X, t, 2), sp.diff(Y, t, 2), sp.diff(L, t, 2)
    sol = sp.solve([Ric[1, 1], Ric[2, 2], Ric[3, 3]], [Xtt, Ytt, Ltt], dict=True)[0]
    sol = {k: sp.simplify(sp.expand(v)) for k, v in sol.items()}
    # tidal frame components R_{\hat i \hat t \hat i \hat t} = R^i_{t i t} (no sum), lowered with g_ii / g_ii
    tidal = {}
    for i, f, name in [(1, X, 'x'), (2, Y, 'y'), (3, L, 'z')]:
        # R_{i t i t} / g_ii = R^i_{t i t}
        tidal[name] = sp.simplify(Riem[(i, 0, i, 0)])
    checks = {
        'Kx_eq_minus_Xtt_over_X': sp.simplify(tidal['x'] + Xtt/X),
        'Ky_eq_minus_Ytt_over_Y': sp.simplify(tidal['y'] + Ytt/Y),
        'Kz_eq_minus_Ltt_over_L': sp.simplify(tidal['z'] + Ltt/L),
        'traceK_equals_R_tt': sp.simplify(tidal['x'] + tidal['y'] + tidal['z'] - Ric[0, 0]),
    }
    # Kretschmann scalar R_abcd R^abcd (diagonal metric): sum_(a,b,c,d) (R^a_bcd)^2 g_aa g^bb g^cc g^dd
    kre = 0
    for (a, b, c, d), v in Riem.items():
        if v != 0:
            kre += v**2*g[a, a]*ginv[b, b]*ginv[c, c]*ginv[d, d]
    return dict(Ric=Ric, G=G, evol=sol, CH=sp.simplify(G[0, 0]), CM=sp.simplify(G[0, 3]),
                tidal=tidal, checks=checks, Xtt=Xtt, Ytt=Ytt, Ltt=Ltt, kretschmann=kre)


def plain(expr):
    """Pretty string with subscript-derivative notation."""
    s = {}
    for f, nm in [(X, 'X'), (Y, 'Y'), (L, 'L')]:
        for k in range(2, 0, -1):
            for kt in range(k+1):
                kz = k-kt
                args = [t]*kt + [z]*kz
                d = sp.diff(f, *args) if args else f
                s[d] = sp.Symbol(nm + '_' + 't'*kt + 'z'*kz)
        s[f] = sp.Symbol(nm)
    # substitute highest derivatives first
    e = expr
    for k in sorted(s, key=lambda d: -len(getattr(d, 'variables', ()))):
        e = e.subs(k, s[k])
    return str(e)


if __name__ == '__main__':
    r = derive()
    for k, v in r['evol'].items():
        print(plain(k), '=', plain(v))
    print('C_H =', plain(r['CH']))
    print('C_M =', plain(r['CM']))
    for k, v in r['tidal'].items():
        print('K_' + k, '=', plain(v))
    print(r['checks'])
