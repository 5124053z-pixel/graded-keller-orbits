"""Geometric monodromy of the cover over Lambda_0: roots W of F_{P,Q}(W)/(W-Wd)^2, P=Wd^2, Q=r(Wd,Wd^2).
F_{P,Q}(W)=g(P-W^2)+W r(W,P)-W Q. Usage: python mono.py m seed W0"""
import sys, random, time
from fractions import Fraction as Fr
import sympy as sp, numpy as np, mpmath as mp
from sympy.combinatorics import Permutation, PermutationGroup
t0=time.time()
m=int(sys.argv[1]); random.seed(int(sys.argv[2])); W0=Fr(sys.argv[3])
g=[Fr(0)]+[Fr(random.randint(-5,5) or 1, random.randint(1,4)) for _ in range(m)]
g[1]=Fr(1); s0=-W0**2
g[m]=-sum(g[k]*s0**k/(2*k-1) for k in range(1,m))*(2*m-1)/s0**m
W,Wd,P,T,tau=sp.symbols('W Wd P T tau')
gs=sum(sp.Rational(g[k].numerator,g[k].denominator)*T**k for k in range(1,m+1))
r=sp.expand(sp.integrate(2*sp.diff(gs,T).subs(T,P-tau**2),(tau,0,W)))
Q=r.subs({W:Wd,P:Wd**2},simultaneous=True)
F=sp.expand(gs.subs(T,P-W**2)+W*r-W*sp.Symbol('Qs'))
F=sp.expand(F.subs({P:Wd**2,sp.Symbol('Qs'):Q},simultaneous=True))
q,rem=sp.div(sp.Poly(F,W),sp.Poly((W-Wd)**2,W))
assert rem.is_zero
qp=sp.Poly(q.as_expr(),W,Wd)
n=sp.degree(q.as_expr(),W)
# fiber over Wd=0
f0=sp.Poly(q.as_expr().subs(Wd,0),W); print("n=",n,"fiber over O:",sp.factor(f0.as_expr()))
disc=sp.Poly(sp.discriminant(q.as_expr(),W),Wd)
print("disc deg",disc.degree(),"time",round(time.time()-t0,1))
mp.mp.dps=40
bps=[complex(b) for b in mp.polyroots([mp.mpf(c.p)/c.q for c in disc.all_coeffs()],maxsteps=400,extraprec=400)]
bps=np.array(bps)
# dedupe
ub=[]
for b in bps:
    if all(abs(b-c)>1e-8 for c in ub): ub.append(b)
print("distinct branch points",len(ub))
coeffs=[sp.lambdify(Wd,c.as_expr(),'numpy') for c in sp.Poly(q.as_expr(),W).all_coeffs()]
def roots_at(x): return np.roots([complex(c(x)) for c in coeffs])
def track(path,R):
    R=R.copy()
    for x in path[1:]:
        new=roots_at(x)
        perm=[int(np.argmin(abs(new-r_))) for r_ in R]
        if len(set(perm))<len(R): return None
        R=new[perm]
    return R
B=complex(0.37,0.81)*max(1,max(abs(b) for b in ub))*1.3
R0=roots_at(B)
mind=min(abs(a-b) for i,a in enumerate(ub) for b in ub[:i]) if len(ub)>1 else 1
gens=[]
for b in ub:
    eps=min(0.3*mind,0.3*min([abs(b-c) for c in ub if c is not b]+[1]))
    d=(b-B)/abs(b-B); start=b-eps*d
    K=4000
    line=[B+(start-B)*k/K for k in range(K+1)]
    circ=[b-eps*d*np.exp(2j*np.pi*k/K) for k in range(K+1)]
    path=line+circ[1:]+line[::-1][1:]
    R=track(path,R0)
    if R is None: print("tracking failed at",b); continue
    perm=[int(np.argmin(abs(R0-x))) for x in R]
    gens.append(Permutation(perm))
G=PermutationGroup(gens)
print("gens cycle types",[p.cycle_structure for p in gens])
print("transitive",G.is_transitive(),"order",G.order(),"S_n order",sp.factorial(n))
# centralizer in S_n
from sympy.combinatorics.named_groups import SymmetricGroup
C=SymmetricGroup(n).centralizer(G)
print("centralizer order",C.order(),"time",round(time.time()-t0,1))
