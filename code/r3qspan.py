"""Round three: EXACT QUANTUM span test along a rank-two chain (general3.md, Lemma F, Lemma V).

Pattern: principal coefficients at S0 (Bt = [B; I], Lambda = [[0,-D],[D,B^T D]]), or coefficient-free
when --free is given and B is invertible.  x = X_{i0;S0}.  W = S0 . p, chain P_ab(W), seeds t_k.
For each k in [-K, K]: quantum x in t_k (exact, by running the mutation path t_k -> S0), its local part
(mutable exponents h_a >= 0, h_b >= 0; all other coordinates arbitrary).  Each local monomial is the based
monomial M_{t_k}(h) (a chain cluster monomial times a monomial in the variables that are frozen for the
chain).  Candidate y = sum over distinct based monomials (expanded in W) of coefficient * M; the
readings of a monomial shared by two adjacent seeds must agree.  Report: exact equality x == y in W,
positivity of every coefficient, and for each monomial whether it is a vertex of the Newton polytope
of x in a host seed (full exponent lattice; exact certificate).
"""
import sys
from r3q import principal, seed_after, run, based_monomial, QTorus, positive
from qr2 import compatible_lambda, mutate_B, mutate_L


def chain_word(a, b, k):
    if k >= 0:
        return [a if i % 2 == 0 else b for i in range(k)]
    return [b if i % 2 == 0 else a for i in range(-k)]


def key(F):
    return frozenset((h, frozenset(c.items())) for h, c in F.items())


def vertex_cert(supp, h, tries=600):
    import random
    pts = [s for s in supp if s != h]
    if not pts:
        return ()
    n = len(h)
    rng = random.Random(1234)
    c = [sum(s[i] for s in pts) / len(pts) for i in range(n)]
    base = [h[i] - c[i] for i in range(n)]
    cands = [tuple(int(round(100 * base[i])) + rng.randint(-5, 5) for i in range(n)) for _ in range(tries)]
    cands += [tuple(rng.randint(-60, 60) for _ in range(n)) for _ in range(tries)]
    for xi in cands:
        v = sum(a * b for a, b in zip(xi, h))
        if all(sum(a * b for a, b in zip(xi, s)) < v for s in pts):
            return xi
    return None


def qspan(B, D, i0, p, a, b, K, free=False, verbose=True):
    n = len(B)
    if free:
        L, N = compatible_lambda([r[:] for r in B], D)
        Bt = [r[:] for r in B]
    else:
        Bt, L = principal(B, D)
    m = len(Bt)
    weight = None if free else [0] * n + [1] * (m - n)
    BW, LW = seed_after(Bt, L, p)
    TW = QTorus(LW, weight)
    xs, locs = {}, {}
    Xt_in_W = {}
    for k in range(-K, K + 1):
        cw = chain_word(a, b, k)
        Bk, Lk = seed_after(BW, LW, cw)
        X, _, _ = run(Bk, Lk, list(reversed(cw)) + list(reversed(p)), weight=None if free else weight_for(Bk, n))
        xs[k] = (X[i0], Lk)
        Xt, _, Lt = run(BW, LW, cw, weight=None if free else weight_for(BW, n))
        Xt_in_W[k] = (Xt, Lt)
    xW = xs[0][0]
    terms = {}
    conflict = 0
    for k in range(-K, K + 1):
        x, Lk = xs[k]
        for h, c in x.items():
            if h[a] >= 0 and h[b] >= 0:
                Xt, Lt = Xt_in_W[k]
                M = based_monomial(TW, Xt, Lt, h)
                kk = key(M)
                if kk in terms:
                    if terms[kk][0] != c:
                        conflict += 1
                    terms[kk][2][k] = h
                else:
                    terms[kk] = [c, M, {k: h}]
    y = {}
    for c, M, hd in terms.values():
        y = TW.add(y, TW.mul({(0,) * m: c}, M))
    res = TW.add(xW, {h: {e: -v for e, v in co.items()} for h, co in y.items()})
    allpos = all(all(v > 0 for v in c.values()) for c, M, hd in terms.values())
    vert = []
    for c, M, hd in terms.values():
        vk = None
        for k, h in sorted(hd.items(), key=lambda t: abs(t[0])):
            xi = vertex_cert(list(xs[k][0]), h)
            if xi is not None:
                vk = (k, xi)
                break
        vert.append((c, sorted(hd), vk))
    if verbose:
        print(f'  quantum ({"coefficient-free" if free else "principal coefficients"}): W={list(p)}, chain {a},{b}, '
              f'K={K}: |x_W|={len(xW)}, {len(terms)} chain monomials, conflicts {conflict}, '
              f'residual {len(res)} terms, all coefficients in N[v^+-1]: {allpos}', flush=True)
        for c, ks, vk in vert:
            if not (set(ks) & {-1, 0, 1}):
                print(f'     monomial hosted at {ks}, coefficient {c}, vertex certificate {vk}', flush=True)
    return len(res) == 0 and conflict == 0, terms, vert, xs


def weight_for(Bt, n):
    """a weight on the frozen coordinates that is positive on every extended column's frozen part's
    sign-coherent c-vector direction is not needed for correctness: division only needs a unit leading
    coefficient, which ldiv asserts.  Use the plain frozen-sum weight."""
    m = len(Bt)
    return [0] * n + [1] * (m - n)


if __name__ == '__main__':
    import ast
    from sc12 import CLASSES
    cls = [k for k in CLASSES if k.startswith(sys.argv[1])][0]
    B, D = CLASSES[cls]
    i0 = int(sys.argv[2]); p = ast.literal_eval(sys.argv[3]); a, b = int(sys.argv[4]), int(sys.argv[5])
    K = int(sys.argv[6])
    for KK in range(1, K + 1):
        ok = qspan(B, D, i0, p, a, b, KK, free='--free' in sys.argv, verbose=True)[0]
        if ok:
            break
