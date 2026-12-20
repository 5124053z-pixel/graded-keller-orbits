# Sanity check for the paper: for m = 2 (g = s + 3 s^2, W0 = 1) build (A, B, Lambda),
# form F = (x1*Lam, B/x1, A/x1^2) with u = x1*x2, v = x1^2*x3, and check
# (i) F is polynomial, (ii) det JF is constant, (iii) generic fibre of the quotient map has 2m points.
import sympy as sp
from math import comb
u, v, x1, x2, x3 = sp.symbols('u v x1 x2 x3')
R = sp.Rational

def lift(g, W0):
    m = len(g) - 1; s0 = -W0**2
    gfun = lambda s: sum(g[k]*s**k for k in range(1, m+1))
    gp = lambda s: sum(k*g[k]*s**(k-1) for k in range(1, m+1))
    h = lambda s: sum(g[k]*s**(k-1) for k in range(1, m+1))
    hp = lambda s: sum((k-1)*g[k]*s**(k-2) for k in range(2, m+1))
    rc = {}
    for k in range(1, m+1):
        for j in range(k):
            rc[(k-1-j, j)] = rc.get((k-1-j, j), 0) + R(2*k)*g[k]*comb(k-1, j)*(-1)**j/R(2*j+1)
    r = lambda W, P: sum(c*P**a*W**(2*j+1) for (a, j), c in rc.items())
    drdW = lambda W, P: sum(c*P**a*(2*j+1)*W**(2*j) for (a, j), c in rc.items())
    assert gfun(s0) + W0*r(W0, 0) == 0
    z0 = -(-2*W0*gp(s0) + r(W0, 0) + W0*drdW(W0, 0)); y0 = s0/z0; e0 = y0/z0
    hs, hps = h(s0), hp(s0)
    a = -(1 + 2*e0*hs**2 + 2*e0**2*hs*hps*z0**2)/(4*z0*e0**3*hs*hps)
    G = z0 + a*u + v; E = e0 + u; S = G**2*E
    H = sum(g[k]*S**(k-1) for k in range(1, m+1))
    A = sp.expand(E + E**2*H**2); P = G**2*A; EH = E*H
    B = sp.expand(1 + sum(c*P**aa*G**(2*j)*EH**(2*j+1) for (aa, j), c in rc.items()))
    return A, B, sp.expand(G)

g = [0, R(1), R(3)]
A, B, L = lift(g, R(1))
sub = {u: x1*x2, v: x1**2*x3}
F = [sp.expand(x1*L.subs(sub)), sp.cancel(B.subs(sub)/x1), sp.cancel(A.subs(sub)/x1**2)]
print("denominators of F:", [sp.fraction(sp.together(f))[1] for f in F])
def sing(p):
    P = sp.Poly(p, u, v)
    return "+".join(f"(number({c.p})/{c.q})*u^{i}*v^{j}" for (i, j), c in P.terms())
# write a Singular script counting the generic fibre of the quotient map (vdim)
with open("fibre_m2.sing", "w") as fh:
    fh.write("ring r=0,(u,v),dp;\n")
    fh.write("poly A=" + sing(A) + ";\n")
    fh.write("poly B=" + sing(B) + ";\n")
    fh.write("poly L=" + sing(L) + ";\n")
    fh.write("ideal I=B*L-3/7, A*L^2+5/11; I=std(I); \"vdim:\"; vdim(I);\n")
    fh.write("ideal J=I, diff(B*L,u)*diff(A*L^2,v)-diff(B*L,v)*diff(A*L^2,u); J=std(J); \"vdim with Jacobian (should be 0):\"; vdim(J);\nquit;\n")
J = sp.Matrix(F).jacobian([x1, x2, x3])
print("det JF =", sp.factor(sp.expand(J.det())))
print("deg A, deg B:", sp.Poly(A, u, v).total_degree(), sp.Poly(B, u, v).total_degree())
