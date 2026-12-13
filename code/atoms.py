"""Check mixed-width quantum dilogarithm swaps by their adjoints over Z[v,v^-1]."""
from fractions import Fraction
from math import gcd, lcm
from itertools import product

def add(f,g,shift=0,scale=1):
    for i,c in g.items():
        j=i+shift
        f[j]=f.get(j,0)+c*scale
        if not f[j]:del f[j]
    return f

def divide(f,g):
    f=dict(f)
    h={}
    while f:
        i=max(f)-max(g)
        assert g[max(g)]==1
        c=h[i]=f[max(f)]
        assert c>0, (i,c)
        add(f,g,i,-c)
    return h

def slots(w,m):
    return range(w*(1-abs(m)),w*abs(m),2*w)

def action(atoms, X, Y, K, H):
    # X,Y are pairings with a test exponent. The two charge vectors pair to K.
    state={(0,0):{0:1}}
    for a,b,w,e,P in reversed(atoms):
        new={}
        for (i,j),f in state.items():
            m,t=divmod(a*X+b*Y+K*(a*j-b*i),w)
            assert t==0
            bound=(H-i-j)//(a+b)
            pol=[dict(f)]+[{} for l in range(bound)]
            # e=1 elementary, e=0 complete. Inverses negate and swap type.
            power=e if m>0 else 1-e
            order=range(bound,0,-1) if power else range(1,bound+1)
            for h,c in P.items():
                for s in slots(w,m):
                    for _ in range(c):
                        for r in order:add(pol[r],pol[r-1],h+s,1 if m>0 else -1)
            for r,p in enumerate(pol):
                if p:add(new.setdefault((i+r*a,j+r*b),{}),p)
        state={k:f for k,f in new.items() if f}
    return state

def test(d,e,k,ea,eb,H):
    L=lcm(d,e)
    assert L%min(d,e)==0
    K=L*k
    left=[(1,0,d,ea,{0:1}),(0,1,e,eb,{0:1})]
    right=left[::-1]
    # Recover the step m of the reordered product from its adjoint on one test object.
    exact=action(left,d,0,K,H)
    for m in range(2,H+1):
        current=action(right,d,0,K,m)
        for a in range(1,m):
            b=m-a
            f=add(dict(exact.get((a,b),{})),current.get((a,b),{}),0,-1)
            w=gcd(L,gcd(a*d,b*e))
            P=divide(f,{i:1 for i in slots(w,(a*d)//w)})
            if not P:continue
            assert P=={-i:c for i,c in P.items()}
            right.append((a,b,w,(k*a*b+a*ea+b*eb)%2,P))
        right.sort(key=lambda z:Fraction(z[0],z[0]+z[1]))
    for X,Y in [(d,0),(0,e),(-d,2*e),(3*d,-e)]:
        assert action(left,X,Y,K,H)==action(right,X,Y,K,H),(d,e,k,ea,eb,H,X,Y)
    return right[1:-1]

if __name__=='__main__':
    assert __debug__
    count=terms=0
    for d,e in [(1,1),(1,2),(2,1),(1,3),(2,4),(1,4),(1,6),(6,1),(3,9),(2,8)]:
        for k,x,y in product([1,2],range(2),range(2)):
            r=test(d,e,k,x,y,5)
            count+=1
            terms+=sum(len(p) for a,b,w,f,p in r)
            if (d,e,k,x,y)==(1,6,1,1,1):
                print('Example 1 vs 6. Output (a,b,width,type,multiplicity at v=1).')
                for a,b,w,f,p in r:
                    print((a,b,w,'E' if f else 'H',sum(p.values())))
        print('passed widths',d,e,flush=True)
    print('Swaps',count,'test exponents',4*count,'nonzero Laurent terms',terms,'through height 5')
    # The leading term of an incomparable swap cannot be a positive width-one packet.
    bad={2:1,0:-1,-2:1}
    t={}
    for i in slots(2,3): add(t,{i:1})
    f={}
    for j in slots(1,3): add(f,bad,j)
    assert t==f
    print('Width 2 vs 3 obstruction verified')
