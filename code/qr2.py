"""Round two: exact quantum rank-two computations with arbitrary frozen rows (check of Lemma B).

Berenstein-Zelevinsky conventions, v = q^{1/2}:  M(a) M(b) = v^{Lambda(a,b)} M(a+b),
X_k' = M(-e_k + [b_k]_+) + M(-e_k + [-b_k]_+),  Lambda' = E^T Lambda E,  B' = E B F  (eps = +1).
Elements of the initial based torus: dict exponent tuple -> {v exponent: integer}.
For each random compatible pair (B~, Lambda) with mutable rank 2 we compute the cluster variables
X_{k;t} of the rank-two pattern for |k| <= K in the initial seed (exact non-commutative left division)
and check that every coefficient lies in N[v^{+-1}].  Any seed of a rank-two pattern is the initial
seed of another rank-two pattern with suitable frozen rows, so the initial seed is no restriction.
Also checks the coefficient-free finite types b*c <= 3 (D-compatible Lambda chosen rational, then scaled).
"""
import sys, random
from fractions import Fraction
from math import lcm


def vadd(f, g, s=1):
    out = dict(f)
    for e, c in g.items():
        out[e] = out.get(e, 0) + s * c
        if not out[e]:
            del out[e]
    return out


def vmul(f, g):
    out = {}
    for a, x in f.items():
        for b, y in g.items():
            out[a + b] = out.get(a + b, 0) + x * y
    return {k: c for k, c in out.items() if c}


class Torus:
    def __init__(self, L):
        self.L = L
        self.m = len(L)

    def lam(self, a, b):
        L = self.L
        return sum(a[i] * L[i][j] * b[j] for i in range(self.m) for j in range(self.m) if a[i] and b[j])

    def mul(self, F, G):
        out = {}
        for a, ca in F.items():
            for b, cb in G.items():
                s = self.lam(a, b)
                k = tuple(x + y for x, y in zip(a, b))
                c = vmul(ca, cb)
                c = {e + s: x for e, x in c.items()}
                out[k] = vadd(out.get(k, {}), c)
                if not out[k]:
                    del out[k]
        return out

    def add(self, F, G):
        out = dict(F)
        for k, c in G.items():
            out[k] = vadd(out.get(k, {}), c)
            if not out[k]:
                del out[k]
        return out

    def pw(self, F, e):
        r = {(0,) * self.m: {0: 1}}
        for _ in range(e):
            r = self.mul(r, F)
        return r

    def ldiv(self, G, H):
        """Q with G * Q = H (exact), lex leading terms; the leading coefficient of G must be +-v^s."""
        lg = max(G)
        cg = G[lg]
        assert len(cg) == 1, 'leading coefficient not a unit'
        (sg, ug), = cg.items()
        assert ug in (1, -1)
        R = dict(H)
        Q = {}
        steps = 0
        while R:
            lr = max(R)
            s = tuple(x - y for x, y in zip(lr, lg))
            sh = sg + self.lam(lg, s)
            c = {e - sh: x * ug for e, x in R[lr].items()}
            Q[s] = c
            R = self.add(R, self.mul(G, {s: {e: -x for e, x in c.items()}}))
            steps += 1
            assert steps < 10 ** 6
        return Q


def mutate_B(B, k):
    m, n = len(B), len(B[0])
    return [[-B[i][j] if (i == k or j == k) else
             B[i][j] + max(B[i][k], 0) * max(B[k][j], 0) - max(-B[i][k], 0) * max(-B[k][j], 0)
             for j in range(n)] for i in range(m)]


def mutate_L(L, B, k):
    m = len(L)
    E = [[int(i == j) for j in range(m)] for i in range(m)]
    for i in range(m):
        E[i][k] = max(-B[i][k], 0) if i != k else -1
    # L' = E^T L E
    LE = [[sum(L[i][r] * E[r][j] for r in range(m)) for j in range(m)] for i in range(m)]
    return [[sum(E[r][i] * LE[r][j] for r in range(m)) for j in range(m)] for i in range(m)]


def compatible_lambda(Bt, D):
    """integral skew Lambda with Bt^T Lambda = (N D  0) for some N >= 1 (construction of general2.md 4)."""
    m, n = len(Bt), len(Bt[0])
    # basis: columns of Bt, then e_n .. e_{m-1}
    P = [[Fraction(Bt[i][j]) for j in range(n)] + [Fraction(int(i == j)) for j in range(n, m)] for i in range(m)]
    # Gram matrix G in this basis
    G = [[Fraction(0)] * m for _ in range(m)]
    for k in range(n):
        for l in range(n):
            G[k][l] = Fraction(D[k] * Bt[k][l])
        for j in range(n, m):
            G[k][j] = Fraction(D[k] * P[k][j])        # = d_k (w_j)_k = 0 for frozen e_j; kept for clarity
            G[j][k] = -G[k][j]
    # Lambda = P^{-T} G P^{-1}
    Pi = inverse(P)
    PiT = [list(r) for r in zip(*Pi)]
    L = matmul(matmul(PiT, G), Pi)
    N = 1
    for r in L:
        for x in r:
            N = lcm(N, x.denominator)
    Li = [[int(x * N) for x in r] for r in L]
    for k in range(n):
        for j in range(m):
            assert sum(Bt[i][k] * Li[i][j] for i in range(m)) == (N * D[k] if j == k else 0)
    return Li, N


def matmul(A, B):
    return [[sum(A[i][r] * B[r][j] for r in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]


def inverse(A):
    n = len(A)
    M = [list(A[i]) + [Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        iv = 1 / M[c][c]
        M[c] = [x * iv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return [r[n:] for r in M]


def pattern(Bt, L, K):
    """cluster variables X_k, k in [-K, K+1], of the rank-two pattern, expanded in the initial seed."""
    m = len(Bt)
    T = Torus(L)
    gens0 = [{tuple(int(i == j) for i in range(m)): {0: 1}} for j in range(m)]
    out = {}
    for direction in (0, 1):
        gens = list(gens0)
        B, Lt = [r[:] for r in Bt], [r[:] for r in L]
        k = direction
        for step in range(K):
            col = [B[i][k] for i in range(m)]
            Y = {}
            for sgn in (1, -1):
                c = [max(sgn * x, 0) for x in col]
                assert c[k] == 0
                # v^{Lambda_t(e_k, c)} M_t(c),  M_t(c) = v^{-sum_{i<j} c_i c_j l_ij} X_1^{c_1} ... X_m^{c_m}
                s = sum(Lt[k][j] * c[j] for j in range(m))
                s -= sum(c[i] * c[j] * Lt[i][j] for i in range(m) for j in range(i + 1, m))
                term = {(0,) * m: {s: 1}}
                for i in range(m):
                    if c[i]:
                        term = T.mul(term, T.pw(gens[i], c[i]))
                Y = T.add(Y, term)
            newk = T.ldiv(gens[k], Y)
            Lt = mutate_L(Lt, B, k)
            B = mutate_B(B, k)
            gens = list(gens)
            gens[k] = newk
            out[(direction, step)] = newk
            k = 1 - k
    return out


def positive(F):
    return all(c > 0 for co in F.values() for c in co.values())


def run_random(trials, seed, K):
    rng = random.Random(seed)
    tested = bad = 0
    for t in range(trials):
        d1, d2 = rng.choice([(1, 1), (1, 2), (2, 1), (2, 3), (3, 2), (1, 3), (2, 2), (3, 4)])
        g = rng.choice([1, 2, 3])
        # d1 b12 = - d2 b21 :  b12 = g*d2/gcd, b21 = -g*d1/gcd
        from math import gcd
        h = gcd(d1, d2)
        b12, b21 = g * d2 // h, -g * d1 // h
        if rng.random() < 0.5:
            b12, b21 = -b12, -b21
        f = rng.choice([0, 1, 2])
        Bt = [[0, b12], [b21, 0]] + [[rng.randint(-2, 2), rng.randint(-2, 2)] for _ in range(f)]
        L, N = compatible_lambda(Bt, [d1, d2])
        kk = K if abs(b12 * b21) <= 4 else max(3, K - 2)
        X = pattern(Bt, L, kk)
        ok = all(positive(F) for F in X.values())
        tested += 1
        if not ok:
            bad += 1
            print('NONPOSITIVE', Bt, L, flush=True)
    print(f'random compatible pairs with frozen rows: {tested} tested, {bad} with a nonpositive coefficient', flush=True)


def finite_types():
    for (b12, b21, D) in [(1, -1, (1, 1)), (1, -2, (2, 1)), (2, -1, (1, 2)), (1, -3, (3, 1)), (3, -1, (1, 3))]:
        Bt = [[0, b12], [b21, 0]]
        L, N = compatible_lambda(Bt, list(D))
        X = pattern(Bt, L, 10)
        print(f'coefficient-free finite type b12={b12}, b21={b21}, D={D} (Lambda scaled by {N}): '
              f'{len(X)} variables computed, all positive: {all(positive(F) for F in X.values())}; '
              f'distinct expansions: {len({frozenset((k, frozenset(c.items())) for k, c in F.items()) for F in X.values()})}',
              flush=True)


if __name__ == '__main__':
    finite_types()
    run_random(int(sys.argv[1]) if len(sys.argv) > 1 else 60, 1, int(sys.argv[2]) if len(sys.argv) > 2 else 5)
