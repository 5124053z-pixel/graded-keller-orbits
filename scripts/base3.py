import sympy as sp
x,d=sp.symbols('x d')
for gg in [(1,1,1),(1,-2,3)]:
    g1,g2,g3=map(sp.Integer,gg)
    K=g1-g2*(x-d)*(x+3*d)/3+g3*(x-d)**2*(x**2+4*d*x+5*d**2)/5
    D=sp.Poly(sp.discriminant(sp.Poly(K,x)),d)
    print(gg,"deg",D.degree(),"squarefree",sp.degree(sp.gcd(D,D.diff(d)),d)==0, sp.factor_list(D.as_expr()))
    print(" factor over Q:",sp.factor_list(sp.expand(K*15)))
