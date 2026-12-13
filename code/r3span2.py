"""Round three: adaptive rank-two SPAN test (general3.md, Lemma F), faster version of r3span.py.

x = x_{i0}(S0); W = S0 . p; chain P_ab(W), seeds t_k (k in Z, t_0 = W, t_1 = W[a], t_-1 = W[b]).
x is expanded in t_k incrementally (exact substitution + exact division, integer coefficients).
Local part of x at t_k: monomials with h_a >= 0 and h_b >= 0 (chain cluster monomials times
frozen monomials).  Candidate decomposition: sum over k of local parts, deduplicated.
Residual test x - sum == 0: by evaluation at NPTS random points modulo 2^61-1 (fast screen),
and exactly (full Laurent polynomials) when exact=True.
"""
import random
from sc15 import mutate_matrix, pmul, pdiv, mutate_seed, initial

P = (1 << 61) - 1


def binomial(B, k, n):
    p = {(0,) * n: 1}
    m = {(0,) * n: 1}
    pe = [0] * n
    me = [0] * n
    for i in range(n):
        if B[i][k] > 0:
            pe[i] = B[i][k]
        elif B[i][k] < 0:
            me[i] = -B[i][k]
    s = {tuple(pe): 1}
    s[tuple(me)] = s.get(tuple(me), 0) + 1
    return s


def ppow(f, e, n):
    r = {(0,) * n: 1}
    for _ in range(e):
        r = pmul(r, f)
    return r


def substitute(f, B, k):
    """f Laurent in seed t (matrix B); return f in t[k]."""
    n = len(B)
    Pb = binomial(B, k, n)
    groups = {}
    for h, c in f.items():
        e = h[k]
        hh = list(h); hh[k] = 0
        groups.setdefault(e, {})[tuple(hh)] = c
    E = max(0, -min(groups))
    num = {}
    powcache = {}
    for e, g in groups.items():
        pe = e + E
        if pe not in powcache:
            powcache[pe] = ppow(Pb, pe, n)
        t = pmul(g, powcache[pe])
        for h, c in t.items():
            hh = list(h); hh[k] -= e
            hh = tuple(hh)
            num[hh] = num.get(hh, 0) + c
    num = {h: c for h, c in num.items() if c}
    if E == 0:
        return num
    return pdiv(num, ppow(Pb, E, n))


def chain_label(a, b, k):
    """label of the mutation t_{k} -> t_{k+1} (k >= 0) or t_{k} -> t_{k-1} (k <= 0)"""
    if k >= 0:
        return a if k % 2 == 0 else b
    return b if (-k) % 2 == 1 else a


class Chain:
    def __init__(self, B0, p, i0, a, b, seed=7):
        n = self.n = len(B0)
        self.a, self.b = a, b
        B = B0
        for k in p:
            B = mutate_matrix(B, k)
        self.BW = B
        # x in W: start at W, run reverse path
        X = initial(n)
        Bs = B
        for k in reversed(p):
            X, Bs = mutate_seed(X, Bs, k)
        self.xW = X[i0]
        self.x = {0: self.xW}
        self.B = {0: B}
        rng = random.Random(seed)
        self.pts = [[rng.randrange(2, P - 1) for _ in range(n)] for _ in range(3)]
        self.vals = {0: [list(pt) for pt in self.pts]}       # values of the cluster of t_k at the points
        self.lo, self.hi = 0, 0

    def extend_bounded(self, kmin, kmax):
        sides = [s for s in (1, -1) if (s == 1 and self.hi < kmax) or (s == -1 and self.lo > kmin)]
        self.extend(sides)

    def extend(self, sides=(1, -1)):
        a, b = self.a, self.b
        for side in sides:
            k = self.hi if side == 1 else self.lo
            lab = chain_label(a, b, k if side == 1 else k)
            if side == 1:
                lab = a if k % 2 == 0 else b
            else:
                lab = b if (-k) % 2 == 0 else a
            Bk = self.B[k]
            self.x[k + side] = substitute(self.x[k], Bk, lab)
            vals = []
            for v in self.vals[k]:
                pp = mm = 1
                for i in range(self.n):
                    if Bk[i][lab] > 0:
                        pp = pp * pow(v[i], Bk[i][lab], P) % P
                    elif Bk[i][lab] < 0:
                        mm = mm * pow(v[i], -Bk[i][lab], P) % P
                v2 = list(v)
                v2[lab] = (pp + mm) * pow(v[lab], P - 2, P) % P
                vals.append(v2)
            self.vals[k + side] = vals
            self.B[k + side] = mutate_matrix(Bk, lab)
            if side == 1:
                self.hi += 1
            else:
                self.lo -= 1

    def local(self, k):
        a, b = self.a, self.b
        return {h: c for h, c in self.x[k].items() if h[a] >= 0 and h[b] >= 0}

    def residual_values(self):
        """x(pt) - sum of deduplicated local parts at the points; dedup by the monomial's value vector."""
        terms = {}
        conflicts = 0
        for k in range(self.lo, self.hi + 1):
            for h, c in self.local(k).items():
                vv = []
                for v in self.vals[k]:
                    t = 1
                    for i, e in enumerate(h):
                        t = t * pow(v[i], e % (P - 1), P) % P
                    vv.append(t)
                kk = tuple(vv)
                if kk in terms:
                    if terms[kk][0] != c:
                        conflicts += 1
                else:
                    terms[kk] = (c, k, h)
        res = []
        for j in range(len(self.pts)):
            s = 0
            for h, c in self.xW.items():
                t = c
                for i, e in enumerate(h):
                    t = t * pow(self.pts[j][i], e % (P - 1), P) % P
                s += t
            for kk, (c, k, h) in terms.items():
                s -= c * kk[j]
            res.append(s % P)
        return all(r == 0 for r in res), terms, conflicts


def span(B0, p, i0, a, b, Kmax=6, verbose=True):
    ch = Chain(B0, p, i0, a, b)
    for K in range(0, Kmax + 1):
        if K > 0:
            ch.extend()
        ok, terms, conf = ch.residual_values()
        if ok:
            break
    seeds = sorted({v[1] for v in terms.values()})
    neg = sum(1 for v in terms.values() if v[0] < 0)
    if verbose:
        print(f'  W={list(p)} labels {a},{b}: |x_W|={len(ch.xW)}; span {"YES" if ok else "no"} at K={K}; '
              f'support seeds k={seeds}; {len(terms)} monomials; conflicts {conf}; negative {neg}', flush=True)
    return ok, seeds, ch, terms


if __name__ == '__main__':
    import sys, ast
    from sc12 import CLASSES
    cls = [k for k in CLASSES if k.startswith(sys.argv[1])][0]
    B0 = CLASSES[cls][0]
    i0 = int(sys.argv[2]); p = ast.literal_eval(sys.argv[3])
    Kmax = int(sys.argv[4]) if len(sys.argv) > 4 else 5
    n = len(B0)
    for a in range(n):
        for b in range(a + 1, n):
            span(B0, p, i0, a, b, Kmax)
