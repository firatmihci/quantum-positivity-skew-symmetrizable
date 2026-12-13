"""Round three: exact quantum computations in rank n with an extended exchange matrix (general3.md).

Berenstein-Zelevinsky conventions (as qr2.py): v = q^{1/2}, M(a)M(b) = v^{Lambda(a,b)} M(a+b),
X_k' = M(-e_k + [b_k]_+) + M(-e_k + [-b_k]_+).  Elements: dict exponent -> {v-exponent: int}.
Compatible Lambda:
  * principal coefficients  Bt = [B ; I],  Lambda = [[0, -D], [D, B^T D]]  (any B);
  * coefficient-free (B invertible): qr2.compatible_lambda.
Division: G * Q = H solved by leading terms for a monomial order given by a weight vector
(tie-broken lexicographically); the leading coefficient of G must be +-v^s (asserted).
"""
from qr2 import Torus, mutate_B, mutate_L, compatible_lambda, vadd, vmul


class QTorus(Torus):
    def __init__(self, L, weight=None):
        super().__init__(L)
        self.weight = weight

    def mul(self, F, G):
        """faster product: Lambda(a, b) = a . (L b), L b computed once per b."""
        L = self.L
        m = self.m
        out = {}
        for b, cb in G.items():
            Lb = [sum(L[i][j] * b[j] for j in range(m) if b[j]) for i in range(m)]
            for a, ca in F.items():
                s = sum(a[i] * Lb[i] for i in range(m) if a[i])
                k = tuple(x + y for x, y in zip(a, b))
                d = out.get(k)
                if d is None:
                    d = out[k] = {}
                for e1, x1 in ca.items():
                    for e2, x2 in cb.items():
                        e = e1 + e2 + s
                        d[e] = d.get(e, 0) + x1 * x2
        res = {}
        for k, d in out.items():
            d = {e: c for e, c in d.items() if c}
            if d:
                res[k] = d
        return res

    def key(self, a):
        if self.weight is None:
            return a
        return (sum(w * x for w, x in zip(self.weight, a)), a)

    def ldiv(self, G, H):
        lg = max(G, key=self.key)
        cg = G[lg]
        assert len(cg) == 1, ('leading coefficient not a unit', cg)
        (sg, ug), = cg.items()
        assert ug in (1, -1)
        import heapq
        R = {k: dict(v) for k, v in H.items()}
        heap = [(tuple(-x for x in (self.key(k) if self.weight is None else (self.key(k)[0],) + k)), k) for k in R]
        heapq.heapify(heap)
        Q = {}
        steps = 0
        L, m = self.L, self.m
        Gl = list(G.items())
        while heap:
            _, lr = heapq.heappop(heap)
            if lr not in R:
                continue
            s = tuple(x - y for x, y in zip(lr, lg))
            sh = sg + self.lam(lg, s)
            c = {e - sh: x * ug for e, x in R[lr].items()}
            Q[s] = c
            Ls = [sum(L[i][j] * s[j] for j in range(m) if s[j]) for i in range(m)]
            for a, ca in Gl:
                lam = sum(a[i] * Ls[i] for i in range(m) if a[i])
                k = tuple(x + y for x, y in zip(a, s))
                d = R.get(k)
                new = d is None
                if new:
                    d = {}
                for e1, x1 in ca.items():
                    for e2, x2 in c.items():
                        e = e1 + e2 + lam
                        d[e] = d.get(e, 0) - x1 * x2
                        if not d[e]:
                            del d[e]
                if d:
                    R[k] = d
                    if new:
                        heapq.heappush(heap, (tuple(-x for x in (self.key(k) if self.weight is None else (self.key(k)[0],) + k)), k))
                elif not new:
                    del R[k]
            assert lr not in R, 'division failed'
            steps += 1
            assert steps < 10 ** 7
        return Q


def principal(B, D):
    n = len(B)
    Bt = [r[:] for r in B] + [[int(i == j) for j in range(n)] for i in range(n)]
    m = 2 * n
    L = [[0] * m for _ in range(m)]
    for i in range(n):
        L[i][n + i] = -D[i]
        L[n + i][i] = D[i]
    for i in range(n):
        for j in range(n):
            L[n + i][n + j] = sum(B[k][i] * D[k] * (k == j) for k in range(n))   # (B^T D)_{ij} = B[j][i] D[j]
    for i in range(n):
        for j in range(n):
            L[n + i][n + j] = B[j][i] * D[j]
    # check compatibility
    for k in range(n):
        for j in range(m):
            assert sum(Bt[i][k] * L[i][j] for i in range(m)) == (D[k] if j == k else 0)
    for i in range(m):
        for j in range(m):
            assert L[i][j] == -L[j][i]
    return Bt, L


def seed_after(Bt, L, word):
    for k in word:
        L = mutate_L(L, Bt, k)
        Bt = mutate_B(Bt, k)
    return Bt, L


def gens(m):
    return [{tuple(int(i == j) for i in range(m)): {0: 1}} for j in range(m)]


def run(Bt, L, word, weight=None):
    """cluster variables of the seed (Bt, L) . word, expanded in the based torus of (Bt, L)."""
    m = len(Bt)
    T = QTorus(L, weight)
    X = gens(m)
    B, Lt = [r[:] for r in Bt], [r[:] for r in L]
    for k in word:
        col = [B[i][k] for i in range(m)]
        Y = {}
        for sgn in (1, -1):
            c = [max(sgn * x, 0) for x in col]
            s = sum(Lt[k][j] * c[j] for j in range(m))
            s -= sum(c[i] * c[j] * Lt[i][j] for i in range(m) for j in range(i + 1, m))
            term = {(0,) * m: {s: 1}}
            for i in range(m):
                if c[i]:
                    term = T.mul(term, T.pw(X[i], c[i]))
            Y = T.add(Y, term)
        X = list(X)
        X[k] = T.ldiv(X[k], Y)
        Lt = mutate_L(Lt, B, k)
        B = mutate_B(B, k)
    return X, B, Lt


def based_monomial(T, X, Lt, h):
    """M_t(h) in the base torus T, given the cluster X of t in base coordinates and Lambda_t.
    Negative exponents only for generators that are base monomials."""
    m = len(h)
    s = -sum(h[i] * h[j] * Lt[i][j] for i in range(m) for j in range(i + 1, m))
    r = {(0,) * m: {s: 1}}
    for i in range(m):
        e = h[i]
        if e == 0:
            continue
        f = X[i]
        if e < 0:
            assert len(f) == 1
            (mon, co), = f.items()
            assert co == {0: 1}, co
            f = {tuple(-x for x in mon): {0: 1}}
            # inverse of a based monomial M(a) is M(-a)
            e = -e
        r = T.mul(r, T.pw(f, e))
    return r


def positive(F):
    return all(c > 0 for co in F.values() for c in co.values())


def specialize(F, nmut=None):
    """v -> 1 (and, if nmut is given, frozen coordinates dropped)."""
    out = {}
    for h, co in F.items():
        hh = h if nmut is None else h[:nmut]
        out[hh] = out.get(hh, 0) + sum(co.values())
    return {h: c for h, c in out.items() if c}
