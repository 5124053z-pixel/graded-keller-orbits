import sympy as sp
w=sp.Symbol('w')
for roots in [[-1,sp.Rational(-7,3)],[sp.Rational(-3,2),sp.Rational(5,4),sp.Rational(3,2)],[sp.Rational(-3,2),sp.Rational(-9,4),sp.Rational(4,5),sp.Rational(-9,4)]]:
    p=sp.integrate(sp.expand(sp.prod([w-r for r in roots])),(w,0,w)); R=sp.integrate(p,(w,0,w))
    print(len(roots)+1, sp.resultant(sp.cancel(p/w),sp.cancel(R/w**2),w), sp.resultant(sp.cancel(p/w),sp.cancel(R/w**2),w)!=0)
