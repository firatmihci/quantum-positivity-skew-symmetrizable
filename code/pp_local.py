# Exact checks of the string lemma (I) and of the two-width reordering proposition (II) of the paper.
# (I) s_lam(1,z,..,z^{r-1}) = z^? * (1-z^r)/(1-z^g) * T, T>=0, g=gcd(r,|lam|)
# (II) direct two-wall test, NO Schur input: widths d,e, pairing K in v.
#   A_d(Z_a) A_e(Z_b) (type 1) refactored in reverse order; at (a,b) letters of width w=gcd(L,ad,be),
#   type K/L*ab+a+b mod 2. Prints negatives in letter multiplicities. Incomparable widths = negative control.
from fractions import Fraction as Q
from math import gcd, factorial
from collections import defaultdict
def parts(n,m=None):
    m=m or n
    if n==0: yield (); return
    for i in range(min(n,m),0,-1):
        for r in parts(n-i,i): yield (i,)+r
def ssyt_poly(lam,r):   # principal specialization by hook-content
    num=[1]; 
    def mulp(p,q):
        R=[0]*(len(p)+len(q)-1)
        for i,x in enumerate(p):
            for j,y in enumerate(q): R[i+j]+=x*y
        return R
    conj=[sum(1 for l in lam if l>j) for j in range(lam[0])]
    dens=[]
    for i,l in enumerate(lam):
        for j in range(l):
            c=r+j-i
            if c<=0: return None
            num=mulp(num,[1]+[0]*(c-1)+[-1]); dens.append(l-j+conj[j]-i-1)
    for h in dens:
        # divide by 1-z^h
        q=num[:]
        for n in range(h,len(q)): q[n]+=q[n-h]
        assert all(x==0 for x in q[len(q)-h:]); num=q[:len(q)-h]
    return num
cnt=bad=0
for r in range(1,9):
    for a in range(1,8):
        for lam in parts(a):
            F=ssyt_poly(lam,r)
            if F is None: continue
            g=gcd(r,a); G=F+[0]*g
            for n in range(len(G)-1,g-1,-1): G[n]-=G[n-g]
            for n in range(r,len(G)): G[n]+=G[n-r]
            cnt+=1
            if any(x<0 for x in G) or any(G[len(F)+g-r:]): bad+=1
print("(I) cases",cnt,"failures",bad)
def run(d,e,K,H,T=6):
    L=d*e//gcd(d,e); assert K%d==0 and K%e==0
    CUT=T+K*H*H+(d+e+L)*H
    ser=lambda l:{x:Q(-1) for x in range(l,CUT+1,2*l)}
    def sm(f,g,sh=0):
        R=defaultdict(Q)
        for i,x in f.items():
            for j,y in g.items():
                if i+j+sh<=CUT: R[i+j+sh]+=x*y
        return {k:c for k,c in R.items() if c}
    def mul(X,Y):
        R={}
        for u,f in X.items():
            for w,g in Y.items():
                z=(u[0]+w[0],u[1]+w[1])
                if sum(z)<=H:
                    D=R.setdefault(z,defaultdict(Q))
                    for k,c in sm(f,g,K*(u[0]*w[1]-u[1]*w[0])).items(): D[k]+=c
        return R
    def ex(Lg):
        R={(0,0):{0:Q(1)}}; P=R; n=1
        while True:
            P=mul(P,Lg)
            if not P: return R
            R={z:dict(f) for z,f in R.items()}
            for z,f in P.items():
                D=R.setdefault(z,{})
                for k,c in f.items(): D[k]=D.get(k,0)+c/factorial(n)
            n+=1
    sc=lambda f,c:{k:x*c for k,x in f.items()}
    la={(l,0):sc(ser(d*l),Q((-1)**(l-1),l)) for l in range(1,H+1)}
    lb={(0,l):sc(ser(e*l),Q((-1)**(l-1),l)) for l in range(1,H+1)}
    tgt=mul(ex(la),ex(lb))
    let={(1,0):({0:Q(1)},d,1),(0,1):({0:Q(1)},e,1)}   # letters, width, type
    prim=sorted({(a//gcd(a,b),b//gcd(a,b)) for a in range(H+1) for b in range(H+1) if 0<a+b<=H},key=lambda z:Q(z[1],z[0]) if z[0] else Q(10**9),reverse=True)
    neg=nonint=tot=0; ex1=None
    for h in range(2,H+1):
        R={(0,0):{0:Q(1)}}
        for z0 in prim:
            Lg={}
            for g in range(1,H//sum(z0)+1):
                acc=defaultdict(Q)
                for l in range(1,g+1):
                    if g%l==0 and (z0[0]*g//l,z0[1]*g//l) in let:
                        f,w,ty=let[(z0[0]*g//l,z0[1]*g//l)]
                        for k,c in sm({l*k:c for k,c in f.items()},ser(w*l)).items(): acc[k]+=c*Q((-1)**((l-1)*ty),l)
                if acc: Lg[(z0[0]*g,z0[1]*g)]=dict(acc)
            if Lg: R=mul(R,ex(Lg))
        for a in range(1,h):
            b=h-a; res=defaultdict(Q)
            for k,c in tgt.get((a,b),{}).items(): res[k]+=c
            for k,c in R.get((a,b),{}).items(): res[k]-=c
            w=gcd(L,gcd(a*d,b*e)); f=defaultdict(Q)
            for k,c in res.items(): f[k+w]+=c; f[k-w]-=c
            asym=[k for k in f if abs(k)<=T and f.get(k,0)!=f.get(-k,0)]; assert not asym,(a,b,asym)
            f={k:c for k,c in f.items() if c and k<=0}; f.update({-k:c for k,c in list(f.items())})
            for k,c in f.items():
                tot+=1; neg+=c<0; nonint+=c.denominator!=1
                if c<0 and ex1 is None: ex1=((a,b),w,{x:str(y) for x,y in sorted(f.items())})
            if f: let[(a,b)]=(f,w,(K//L*a*b+a+b)%2)
    print(f"(II) d={d} e={e} K={K} H={H}: letters {tot} negative {neg} nonint {nonint}",("first "+str(ex1)) if ex1 else "")
if __name__=="__main__":
    for (d,e,K,H) in [(1,2,2,7),(1,2,4,6),(1,2,6,5),(2,4,4,6),(1,4,4,6),(1,3,3,6),(3,1,6,5),(2,6,6,5),(2,2,4,6),(2,3,6,5),(1,6,6,6)]: run(d,e,K,H)
