"""Check of two identities used in the framework document (02-framework.md, Section 4).

For a matrix Jacobi equation  J'' = -K(t) J  (K symmetric 3x3), with fundamental
solutions A (A(0)=I, A'(0)=0) and B (B(0)=0, B'(0)=I), define S = -B^{-1} A and
    Sch_t(S) = 1/2 [ S'^{-1} S''' - 3/2 (S'^{-1} S'')^2 ].
Claim 1:  Sch_t(S) = B^T K B^{-T}                      (so spec Sch = spec K)
Claim 2 (reparametrisation cocycle): for t = t(p),
          Sch_p(S) = t'(p)^2 Sch_t(S) + 1/2 {t,p} * Id,   {.,.} the scalar Schwarzian.
Both are checked symbolically-in-time with exact Taylor series (mpmath, 40 digits).
"""
import mpmath as mp
mp.mp.dps = 40

def K(t):
    return mp.matrix([[0.3+0.2*mp.sin(t), 0.1*t, -0.05],
                      [0.1*t, -0.4+0.1*mp.cos(2*t), 0.07*t*t],
                      [-0.05, 0.07*t*t, 0.25*mp.exp(-t)]])

def rhs(t, y):
    J = mp.matrix(3, 3); V = mp.matrix(3, 3)
    for i in range(3):
        for j in range(3):
            J[i, j] = y[3*i+j]; V[i, j] = y[9+3*i+j]
    acc = -K(t)*J
    return [V[i, j] for i in range(3) for j in range(3)] + [acc[i, j] for i in range(3) for j in range(3)]

def solve(J0, V0):
    y0 = [J0[i, j] for i in range(3) for j in range(3)] + [V0[i, j] for i in range(3) for j in range(3)]
    return mp.odefun(rhs, 0, y0)

I3 = mp.eye(3); Z3 = mp.zeros(3)
solA = solve(I3, Z3); solB = solve(Z3, I3)
def mat(sol, t):
    y = sol(t); return mp.matrix(3, 3, ) if False else mp.matrix([[y[3*i+j] for j in range(3)] for i in range(3)])
def S_of_t(t):
    return -mp.inverse(mat(solB, t))*mat(solA, t)

def matdiff(F, x, n):
    M = mp.matrix(3, 3)
    for i in range(3):
        for j in range(3):
            M[i, j] = mp.diff(lambda s: F(s)[i, j], x, n, h=mp.mpf('1e-6'))
    return M

def sch(F, x):
    d1, d2, d3 = (matdiff(F, x, n) for n in (1, 2, 3))
    q = mp.inverse(d1)
    return (q*d3 - mp.mpf(3)/2*(q*d2)*(q*d2))/2

t0 = mp.mpf('0.9')
Sch_t = sch(S_of_t, t0)
B = mat(solB, t0)
pred = B.T*K(t0)*mp.inverse(B.T)
print("Claim 1  max|Sch - B^T K B^-T| =", mp.nstr(max(abs(x) for x in (Sch_t-pred)), 5))
print("         tr Sch - tr K =", mp.nstr(sum(Sch_t[i, i] for i in range(3)) - sum(K(t0)[i, i] for i in range(3)), 5))

tp = lambda p: p + mp.mpf('0.3')*p**2 + mp.mpf('0.1')*mp.sin(p)       # t(p)
p0 = mp.findroot(lambda p: tp(p)-t0, 0.7)
Sch_p = sch(lambda p: S_of_t(tp(p)), p0)
d1, d2, d3 = (mp.diff(tp, p0, n) for n in (1, 2, 3))
schw = d3/d1 - mp.mpf(3)/2*(d2/d1)**2
pred2 = d1**2*Sch_t + schw/2*mp.eye(3)
print("Claim 2  max|Sch_p - (t'^2 Sch_t + {t,p}/2 I)| =", mp.nstr(max(abs(x) for x in (Sch_p-pred2)), 5))
