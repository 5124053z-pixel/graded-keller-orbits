import sympy as sp, time
t0=time.time()
x,d,T,tau,th=sp.symbols('x d T tau theta')
def Hk(k):
    P=d**2
    r=lambda W: sp.integrate(2*k*(P-tau**2)**(k-1),(tau,0,W))
    return sp.expand((P-x**2)**k + x*(r(x)-r(d)))
def Qk(k):
    tt=d+(x-d)*th
    return sp.expand(sp.integrate(2*k*(1-th)*(d**2-tt**2)**(k-1),(th,0,1)))
for k in range(1,6):
    q,rem=sp.div(Hk(k),(x-d)**2,x)
    print(k, sp.expand(q-Qk(k))==0, rem==0, sp.factor(Qk(k)))
g1,g2,g3=sp.symbols('g1 g2 g3')
K=g1+g2*Qk(2)+g3*Qk(3)
D=sp.discriminant(sp.Poly(K,x))
D=sp.factor(D); print("disc generic m=3:",D)
print("time",time.time()-t0)
