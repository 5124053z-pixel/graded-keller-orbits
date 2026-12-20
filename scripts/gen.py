"""Generate a Singular script for a member of the general-m family.
g(s) = sum_{k=1}^m g_k s^k, c = w^2, mark W0 with Gt(-W0^2)=0, Gt(s)=sum g_k s^k/(2k-1).
Usage: python gen.py m seed W0 > file.sing
"""
import sys, random
from fractions import Fraction as Fr
from math import comb
m=int(sys.argv[1]); random.seed(int(sys.argv[2])); W0=Fr(sys.argv[3])
g=[Fr(0)]+[Fr(random.randint(-5,5) or 1, random.randint(1,4)) for _ in range(m)]
g[1]=Fr(1)
s0=-W0**2
# solve g_m from Gt(s0)=0
rest=sum(g[k]*s0**k/(2*k-1) for k in range(1,m))
g[m]=-rest*(2*m-1)/s0**m
assert g[m]!=0
def gfun(s): return sum(g[k]*s**k for k in range(1,m+1))
def gp(s): return sum(k*g[k]*s**(k-1) for k in range(1,m+1))
def h(s): return sum(g[k]*s**(k-1) for k in range(1,m+1))
def hp(s): return sum((k-1)*g[k]*s**(k-2) for k in range(2,m+1))
# r(W,P)= sum_k 2k g_k sum_j C(k-1,j)(-1)^j P^{k-1-j} W^{2j+1}/(2j+1)
def rcoef():
    out={}
    for k in range(1,m+1):
        for j in range(k):
            out[(k-1-j,j)]=out.get((k-1-j,j),0)+2*k*g[k]*comb(k-1,j)*(-1)**j/Fr(2*j+1)
    return out
rc=rcoef()
def r(W,P): return sum(c*P**a*W**(2*j+1) for (a,j),c in rc.items())
def drdW(W,P): return sum(c*P**a*(2*j+1)*W**(2*j) for (a,j),c in rc.items())
# F00(W)=g(-W^2)+W r(W,0); F00'(W)
F00=gfun(-W0**2)+W0*r(W0,0); assert F00==0
Fp=-2*W0*gp(-W0**2)+r(W0,0)+W0*drdW(W0,0)
z0=-Fp; assert z0!=0
y0=s0/z0; u0=y0/z0
hs=h(s0); hps=hp(s0)
assert hs!=0 and hps!=0, (hs,hps)
E2u=1+2*u0*hs**2+2*u0**2*hs*hps*z0**2
E2g=4*z0*u0**3*hs*hps
a=-E2u/E2g
def S(x): return f"(number({x.numerator})/{x.denominator})"
L=[]
L.append('ring R=0,(v1,v2),dp; option(redSB);')
L.append(f'poly G={S(z0)}+{S(a)}*v1+v2; poly U={S(u0)}+v1;')
L.append('poly Sv=G^2*U;')
L.append('poly H='+'+'.join(f'{S(g[k])}*Sv^{k-1}' for k in range(1,m+1))+';')
L.append('poly E2=U+U^2*H^2; poly P=G^2*E2; poly UH=U*H;')
terms=[f'{S(c)}*P^{aa}*G^{2*j}*UH^{2*j+1}' for (aa,j),c in rc.items() if c!=0]
L.append('poly B=1+'+'+'.join(terms)+';')
L.append('poly A=E2;')
L.append('proc br(poly f,poly h){return(diff(f,v1)*diff(h,v2)-diff(f,v2)*diff(h,v1));}')
L.append('poly mu=G*br(B,A)+2*A*br(B,G)+B*br(G,A);')
L.append('"mu:"; if(size(mu)<5){mu;}else{"nonconst"; deg(mu);}')
L.append('"degA,degB:"; deg(A); deg(B);')
L.append(f'"predicted:"; {6*m-4}; {(6*m-2)*(m-1)+3*m-2};')
L.append('ideal IA=v1^2,v2; ideal IB=v1,v2; IA=std(IA); IB=std(IB);')
L.append('"A in (v1^2,v2), B in (v1,v2):"; reduce(A,IA); reduce(B,IB);')
L.append('"v2-degrees:"; deg(A,intvec(0,1)); deg(B,intvec(0,1));')
L.append('"size A,B:"; size(A); size(B);')
L.append('quit;')
print('\n'.join(L))
sys.stderr.write(f"m={m} g={[str(x) for x in g]} W0={W0} z0={z0} u0={u0} a={a}\n")
