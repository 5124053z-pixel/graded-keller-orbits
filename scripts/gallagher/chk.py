import sympy as sp, random, time
t0=time.time()
w,g,s,nu=sp.symbols('w gamma s nu')
def seed_from_roots(roots):
    # p' = prod(w - r), p(0)=0 ; returns p (not yet normalized)
    pp=sp.expand(sp.prod([w-r for r in roots]))
    return sp.integrate(pp,(w,0,w))
def H(p,c):
    q=sp.integrate(sp.expand(w*sp.diff(p,w))/c,(w,0,w))
    return sp.expand(c*g+p), sp.expand(w*g+q), q
random.seed(1)
for d in [3,4,5]:
    roots=[sp.Rational(random.randint(-9,9),random.randint(1,5)) for _ in range(d-1)]
    roots=[r if r!=0 else sp.Rational(7,3) for r in roots]
    p0=seed_from_roots(roots)
    R=sp.integrate(p0,(w,0,w))
    marks=sp.Poly(sp.cancel(R/w**2),w).nroots()
    print('d',d,'cusps',roots,'markings (roots of R/w^2)',[complex(m) for m in marks])
    # exact check of transport with symbolic rho root: use generic identity with rho symbol and R(rho)=0 substituted later
    rho=sp.Symbol('rho')
    p1=p0  # seed with base point rho (not normalized); check the identity for p1 normalized at 1? Use p_a(w)=p0(a w) normalized at 1 needs R(a)=0.
    # identity check: for any rho, p2(w)=nu*p1(rho w), c1, c2=-nu*p1(rho) ; H_p2 = L o H_p1 o M
    c1=sp.Symbol('c1')
    c2=-nu*p1.subs(w,rho)
    p2=sp.expand(nu*p1.subs(w,rho*w))
    P1,Q1,q1=H(p1,c1); P2,Q2,q2=H(p2,c2)
    k=c2/(nu*c1)
    sub={w:rho*w, g:k*g}
    e1=sp.simplify(P2-nu*P1.subs(sub,simultaneous=True))
    e2=sp.simplify(Q2-(nu*c1/(rho*c2))*Q1.subs(sub,simultaneous=True))
    print('  transport identity residues:',e1,e2)
    # seed axioms for normalized seeds at each marking
    for m in marks:
        m=complex(m)
        pn=[complex(sp.N(nu*0+1))]
        ps=sp.lambdify(w,p0,'numpy')
        import numpy as np
        pc=sp.Poly(p0,w).all_coeffs()
        # p_m(w)=p0(m w): check int_0^1 = R(m)/m, p(1)=p0(m), kappa
        Rv=complex(R.subs(w,m)); p1v=complex(p0.subs(w,m)); dp=complex(sp.diff(p0,w).subs(w,m))*m
        c=-p1v; kappa=dp/c
        print('   mark %.4g%+.4gj: int=%.1e c=%.4g%+.4gj kappa=%.4g%+.4gj'%(m.real,m.imag,abs(Rv/m),c.real,c.imag,kappa.real,kappa.imag))
print('time',time.time()-t0)
