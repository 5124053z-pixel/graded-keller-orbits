# Check (A): lift covariance under g~ = mu g(lam s), s0~ = s0/lam
import sympy as sp, sys, time
from fractions import Fraction as Fr
from math import comb
t0=time.time()
v1,v2=sp.symbols('v1 v2')
def lift(g,W0):
    m=len(g)-1; s0=-W0**2
    gfun=lambda s: sum(g[k]*s**k for k in range(1,m+1))
    gp=lambda s: sum(k*g[k]*s**(k-1) for k in range(1,m+1))
    h=lambda s: sum(g[k]*s**(k-1) for k in range(1,m+1))
    hp=lambda s: sum((k-1)*g[k]*s**(k-2) for k in range(2,m+1))
    rc={}
    for k in range(1,m+1):
        for j in range(k):
            rc[(k-1-j,j)]=rc.get((k-1-j,j),0)+sp.Rational(2*k)*g[k]*comb(k-1,j)*(-1)**j/sp.Rational(2*j+1)
    r=lambda W,P: sum(c*P**a*W**(2*j+1) for (a,j),c in rc.items())
    drdW=lambda W,P: sum(c*P**a*(2*j+1)*W**(2*j) for (a,j),c in rc.items())
    assert gfun(s0)+W0*r(W0,0)==0
    z0=-(-2*W0*gp(s0)+r(W0,0)+W0*drdW(W0,0)); y0=s0/z0; u0=y0/z0
    hs,hps=h(s0),hp(s0); assert z0!=0 and hs!=0 and hps!=0
    a=-(1+2*u0*hs**2+2*u0**2*hs*hps*z0**2)/(4*z0*u0**3*hs*hps)
    G=z0+a*v1+v2; U=u0+v1; S=G**2*U
    H=sum(g[k]*S**(k-1) for k in range(1,m+1))
    E2=sp.expand(U+U**2*H**2); P=G**2*E2; UH=U*H
    B=sp.expand(1+sum(c*P**aa*G**(2*j)*UH**(2*j+1) for (aa,j),c in rc.items()))
    return E2,B,sp.expand(G),z0
m=int(sys.argv[1]); R=sp.Rational
g=[0,R(1),R(2,3),R(-1,2),R(3,4),R(1,5)][:m+1]
W0=R(1); s0=-1
g[m]=-sum(g[k]*R(s0)**k/(2*k-1) for k in range(1,m))*(2*m-1)/R(s0)**m
mu,lam,sq=R(3),R(4),R(2)
gt=[0]+[mu*lam**k*g[k] for k in range(1,m+1)]
A,B,L,z0=lift(g,W0); At,Bt,Lt,z0t=lift(gt,W0/sq)
al=1/(mu*sq); be=mu*lam*sq
print("z0~ == z0/alpha:",z0t==z0/al)
sub={v1:al/be*v1,v2:v2/al}
print("A~(phi v) == (al^2/lam) A:",sp.expand(At.subs(sub,simultaneous=True)-al**2/lam*A)==0)
print("B~(phi v) == B:",sp.expand(Bt.subs(sub,simultaneous=True)-B)==0)
print("L~(phi v) == L/al:",sp.expand(Lt.subs(sub,simultaneous=True)-L/al)==0)
print("time",round(time.time()-t0,1))
