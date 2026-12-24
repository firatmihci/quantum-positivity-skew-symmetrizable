# Usage: python3 pp_schur.py K H   (e.g. 3 5).  Exact check of the two-alphabet theorem of the paper through height H.
# Order 1 is the order of the theorem; order 0 (opposite order) is a negative control.
# Independent test of the two-alphabet Schur positivity (power-sum / lambda-ring computation).
# Inputs both COMPLETE type: log A(xZ)=sum_l p_l(x) Z_l /(l(t^l-t^-l)).
# Output at (a,b): sum_l s^{l-1} psi_l(F_ab)Z_{l(a,b)}/(l(t^l-t^-l)), s=(-1)^{k a b}.
import sys, itertools
from fractions import Fraction as Q
from math import gcd, factorial
from collections import defaultdict
k,H=int(sys.argv[1]),int(sys.argv[2]); AM=int(sys.argv[3]) if len(sys.argv)>3 else H
T=16
# element: {(a,b):{(rho,sigma):{e:c}}}
def smul(f,g,cut,sh=0):
    r=defaultdict(Q)
    for i,x in f.items():
        for j,y in g.items():
            if i+j+sh<=cut: r[i+j+sh]+=x*y
    return {e:c for e,c in r.items() if c}
def inv(l,cut):   # 1/(t^l-t^-l) = -(t^l+t^{3l}+...)
    return {e:Q(-1) for e in range(l,cut+1,2*l)}
CUT=T+k*H*H+2*H     # safe working precision
def om(u,w): return k*(u[0]*w[1]-u[1]*w[0])
def mul(X,Y):
    R={}
    for u,fu in X.items():
        for w,gw in Y.items():
            z=(u[0]+w[0],u[1]+w[1])
            if sum(z)>H or max(z)>AM: continue
            D=R.setdefault(z,{})
            for (r1,s1),c1 in fu.items():
                for (r2,s2),c2 in gw.items():
                    key=(tuple(sorted(r1+r2)),tuple(sorted(s1+s2)))
                    p=smul(c1,c2,CUT,om(u,w)); d=D.setdefault(key,defaultdict(Q))
                    for e,c in p.items(): d[e]+=c
    return R
ONE={(0,0):{((),()):{0:Q(1)}}}
def add(X,Y,c=Q(1)):
    R={z:{K:dict(p) for K,p in f.items()} for z,f in X.items()}
    for z,f in Y.items():
        for K,p in f.items():
            d=R.setdefault(z,{}).setdefault(K,{})
            for e,x in p.items(): d[e]=d.get(e,Q(0))+c*x
    return R
def exp(L):
    R=ONE; P=ONE; n=1
    while True:
        P=mul(P,L)
        if not P: return R
        R=add(R,P,Q(1,factorial(n))); n+=1
def scale(p,c): return {e:x*c for e,x in p.items()}
LA={(l,0):{((l,),()):scale(inv(l,CUT),Q(1,l))} for l in range(1,min(H,AM)+1)}
LB={(0,l):{((),(l,)):scale(inv(l,CUT),Q(1,l))} for l in range(1,min(H,AM)+1)}
def psi(F,l): return {(tuple(l*i for i in r),tuple(l*i for i in s)):{l*e:c for e,c in p.items()} for (r,s),p in F.items()}
def raylog(z0,Fs):
    L={}
    g=1
    while sum(z0)*g<=H and max(z0)*g<=AM:
        z=(z0[0]*g,z0[1]*g); acc={}
        for l in range(1,g+1):
            if g%l: continue
            zz=(z[0]//l,z[1]//l)
            if zz not in Fs: continue
            sg=(-1)**((l-1)*(k*zz[0]*zz[1]))
            for K,p in psi(Fs[zz],l).items():
                q=scale(smul(p,inv(l,CUT),CUT),Q(sg,l)); d=acc.setdefault(K,{})
                for e,c in q.items(): d[e]=d.get(e,Q(0))+c
        if acc: L[z]=acc
        g+=1
    return L
one={(1,0):{((1,),()):{0:Q(1)}},(0,1):{((),(1,)):{0:Q(1)}}}
def lhs(order): return mul(exp(LA),exp(LB)) if order else mul(exp(LB),exp(LA))
def run(order):
    target=lhs(order); Fs=dict(one)
    prim=sorted({(a//gcd(a,b),b//gcd(a,b)) for a in range(H+1) for b in range(H+1) if 0<a+b<=H and max(a,b)<=AM},key=lambda z:Q(z[1],1)/z[0] if z[0] else Q(10**9))
    seq=prim[::-1] if order else prim      # reverse order of the input
    for h in range(2,H+1):
        R=ONE
        for z0 in seq:
            L=raylog(z0,Fs)
            if L: R=mul(R,exp(L))
        for a in range(1,h):
            b=h-a
            if max(a,b)>AM: continue
            res=add({(a,b):target.get((a,b),{})},{(a,b):R.get((a,b),{})},Q(-1))[(a,b)]
            # res = F/(t-1/t)
            F={}
            for K,p in res.items():
                q=defaultdict(Q)
                for e,c in p.items(): q[e+1]+=c; q[e-1]-=c
                assert all(q.get(e,0)==q.get(-e,0) for e in range(T+1)),(a,b,K)
                q={e:c for e,c in q.items() if c and e<=0}; q.update({-e:c for e,c in list(q.items())})
                if q: F[K]=q
            if F: Fs[(a,b)]=F
    return Fs
def parts(n,m=None):
    m=m or n
    if n==0: yield (); return
    for i in range(min(n,m),0,-1):
        for r in parts(n-i,i): yield (i,)+r
from functools import lru_cache
@lru_cache(None)
def chi(lam,rho):          # Murnaghan-Nakayama via beta numbers
    if not rho: return 1
    r=rho[0]; n=len(lam); B=[lam[i]+n-1-i for i in range(n)]; tot=0
    for i,b in enumerate(B):
        c=b-r
        if c>=0 and c not in B:
            s=sum(1 for x in B if c<x<b); N=sorted([x for x in B if x!=b]+[c],reverse=True)
            tot+=(-1)**s*chi(tuple(N[j]-(n-1-j) for j in range(n)),rho[1:])
    return tot
if __name__=="__main__":
    for order in (1,0):
        try: Fs=run(order)
        except Exception as ex: print("order",order,"error",ex); continue
        bad=neg=par=tot=0; out=[]
        for (a,b),F in sorted(Fs.items()):
            if a*b==0: continue
            dim=k*a*b-a-b+1
            for lam in parts(a):
                for mu in parts(b):
                    q=defaultdict(Q)
                    for (r,s),p in F.items():
                        c=chi(lam,r)*chi(mu,s)
                        for e,x in p.items(): q[e]+=c*x
                    q={e:c for e,c in q.items() if c}
                    for e,c in q.items():
                        tot+=1
                        if c.denominator!=1: bad+=1
                        if c<0: neg+=1
                        if (e-dim)%2 or abs(e)>max(dim,0): par+=1
                    if q and a+b<=4: out.append(((a,b),lam,mu,{e:str(c) for e,c in sorted(q.items())}))
        print(f"k={k} H={H} order={order}: coeffs {tot} nonint {bad} neg {neg} parity/degree violations {par}")
        for o in out[:14]: print("  ",o)
