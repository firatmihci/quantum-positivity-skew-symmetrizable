# Quantum cluster variables with principal coefficients, expanded in the initial seed, for all reduced mutation words up to
# a given length.  Coefficients are lists of Python integers (unbounded); nothing is packed into machine words.
# A coefficient is (lo, list) = sum list[i] v^(lo+i).  Going back one mutation acts on each row in the charge coordinate k by
#   R(z) = sum_a C_a z^(s-a);   new R = R * prod_l (1 + v^(d(2l+1-|u|)) z)^(-sign u),   with exact division when u > 0.
# Output: number of words, words skipped (more than 200 charges at some step), coefficients, negative coefficients,
# coefficients that are not bar-invariant, bit length of the largest coefficient.
import itertools
class Rem(Exception): pass
class TooBig(Exception): pass
def padd(x, y, sg):                      # x + sg*y
    if y is None: return x
    if x is None: return (y[0], [sg*c for c in y[1]]) if sg != 1 else y
    lo = min(x[0], y[0]); hi = max(x[0]+len(x[1]), y[0]+len(y[1]))
    r = [0]*(hi-lo); o = x[0]-lo; r[o:o+len(x[1])] = x[1]; o = y[0]-lo; ys = y[1]
    seg = r[o:o+len(ys)]
    r[o:o+len(ys)] = [a+b for a, b in zip(seg, ys)] if sg == 1 else [a-b for a, b in zip(seg, ys)]
    i = 0; j = len(r)
    while i < j and r[i] == 0: i += 1
    while j > i and r[j-1] == 0: j -= 1
    return (lo+i, r[i:j]) if j > i else None
def shift(x, e): return None if x is None else (x[0]+e, x[1])
def mut(B, k):
    n = len(B); pos = lambda t: t if t > 0 else 0
    return [[-B[i][j] if i == k or j == k else B[i][j]+pos(B[i][k])*pos(B[k][j])-pos(-B[i][k])*pos(-B[k][j])
             for j in range(n)] for i in range(n)]
def expand(B, D, word, limit=None):
    n = len(B); S = [B]
    for k in word: S.append(mut(S[-1], k))
    g = [0]*n; g[word[-1]] = 1; X = {(0,)*n: (0, [1])}
    for j in range(len(word), 0, -1):
        k = word[j-1]; c = g[k]; A = S[j]
        g = [-c if i == k else g[i] + max(A[i][k] if c > 0 else -A[i][k], 0)*c for i in range(n)]
        b = S[j-1][k]; d = D[k]; rows = {}
        for a, p in X.items(): rows.setdefault(a[:k]+a[k+1:], {})[a[k]] = p
        Y = {}
        for rest, row in rows.items():
            a0 = rest[:k]+(0,)+rest[k:]
            s = max(g[k], 0)+sum(max(b[i], 0)*a0[i] for i in range(n)); u = g[k]+sum(b[i]*a0[i] for i in range(n))
            lo = min(s-a for a in row); hi = max(s-a for a in row)
            r = [row.get(s-p) for p in range(lo, hi+1)]
            m = abs(u)
            for l in range(m):
                e = d*(2*l+1-m)
                if u < 0:
                    r = [padd(r[p] if p < len(r) else None, shift(r[p-1], e) if p else None, 1) for p in range(len(r)+1)]
                else:
                    q = []; prev = None
                    for p in range(len(r)):
                        prev = padd(r[p], shift(prev, e), -1); q.append(prev)
                    if q.pop() is not None: raise Rem
                    r = q
            for i, p in enumerate(r):
                if p is not None:
                    a = lo+i; assert a >= 0; Y[a0[:k]+(a,)+a0[k+1:]] = p
        X = Y
        if limit and len(X) > limit: raise TooBig
    return X, g
def stats(X):
    tot = neg = bar = 0; mx = 0; cl = 0
    for lo, c in X.values():
        nz = [t for t in c if t]; tot += len(nz); neg += sum(t < 0 for t in nz)
        bar += not (lo == -(lo+len(c)-1) and c == c[::-1])
        m = max(nz); mx = max(mx, m); cl = max(cl, sum(c))
    return dict(pos=len(X), coeffs=tot, neg=neg, nonbar=bar, max=mx, bits=mx.bit_length(), classical=cl, cbits=cl.bit_length())

def run(B, D, depth, limit=200, last=None):
    r = range(len(B)); assert all(D[i]*B[i][j] == -D[j]*B[j][i] for i in r for j in r)
    T = dict(words=0, skipped=0, coeffs=0, neg=0, nonbar=0, bits=0)
    for l in range(1, depth+1):
        for w in itertools.product(r, repeat=l):
            if any(w[i] == w[i+1] for i in range(l-1)) or (last and w[-1] not in last): continue
            try: X, g = expand(B, D, w, limit)
            except TooBig: T['skipped'] += 1; continue
            s = stats(X); T['words'] += 1
            for k in ('coeffs', 'neg', 'nonbar'): T[k] += s[k]
            T['bits'] = max(T['bits'], s['bits'])
    return T
if __name__ == "__main__":
    for name, B, D, last, depth in (
        ("Theorem 1.1, D=(1,2,1,2)", [[0,4,3,-4],[-2,0,2,2],[-3,-4,0,4],[2,-2,-2,0]], (1,2,1,2), None, 3),
        ("Theorem 1.1, D=(1,2,4)", [[0,2,-4],[-1,0,2],[1,-1,0]], (1,2,4), None, 7),
        ("Theorem 1.1, D=(1,1,3,3)", [[0,1,0,-3],[-1,0,3,0],[0,-1,0,1],[1,0,-1,0]], (1,1,3,3), None, 5),
        ("Theorem 1.2, D=(2,2,3,3), variables of width 2", [[0,1,3,-3],[-1,0,3,3],[-2,-2,0,2],[2,-2,-2,0]], (2,2,3,3), (0,1), 3),
        ("Theorem 1.2, D=(2,2,3,3), variables of width 2", [[0,1,0,-3],[-1,0,3,0],[0,-2,0,2],[2,0,-2,0]], (2,2,3,3), (0,1), 4)):
        print(name, "B =", B, "depth", depth, run(B, D, depth, last=last), flush=True)
