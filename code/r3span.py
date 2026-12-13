"""Round three: the rank-two SPAN test (general3.md, Lemma F).

For a cluster variable x = x_{i0}(S0), a seed W (word p from S0) and labels a, b, decide whether x is a
Z-linear combination of cluster monomials of the rank-two chain P_ab(W) (other directions frozen,
any integer exponents in them).  Classical, coefficient-free, exact integer Laurent polynomials
(sc15 arithmetic).

Method: for chain seeds t_k (k = -K..K) collect the coefficients of x in t_k at monomials with
h_a >= 0 and h_b >= 0; each such monomial is a chain cluster monomial times a frozen monomial.
Merge duplicates (monomials shared by adjacent seeds; the two readings must agree), then check
x == sum c * m exactly in W.  Report the residual size if not.
"""
import sys
from sc15 import mutate_matrix, pmul, run, key


def chain_word(a, b, k):
    if k >= 0:
        return [a if i % 2 == 0 else b for i in range(k)]
    return [b if i % 2 == 0 else a for i in range(-k)]


def matrix_after(B, w):
    for k in w:
        B = mutate_matrix(B, k)
    return B


def ppow_l(f, e, n):
    r = {(0,) * n: 1}
    for _ in range(e):
        r = pmul(r, f)
    return r


def monomial_in(Xs, h, n):
    """product of Xs[j]^h[j] (Xs Laurent polys; negative exponents only allowed for single-term Xs)"""
    r = {(0,) * n: 1}
    for j, e in enumerate(h):
        if e == 0:
            continue
        f = Xs[j]
        if e < 0:
            assert len(f) == 1
            (m, c), = f.items()
            assert c == 1
            f = {tuple(-x for x in m): 1}
            e = -e
        r = pmul(r, ppow_l(f, e, n))
    return r


def span_test(B0, p, i0, a, b, K=6, verbose=True):
    n = len(B0)
    BW = matrix_after(B0, p)
    xW = run(BW, list(reversed(p)))[0][i0]
    terms = {}          # key of cluster monomial -> (coef, poly, (k, h))
    conflicts = 0
    used = set()
    for k in range(-K, K + 1):
        cw = chain_word(a, b, k)
        Bt = matrix_after(BW, cw)
        xt = run(Bt, list(reversed(cw)) + list(reversed(p)))[0][i0]
        Xt = run(BW, cw)[0]          # cluster variables of t_k in W coordinates
        for h, c in xt.items():
            if h[a] >= 0 and h[b] >= 0:
                # frozen part: X_j (j != a, b) are the same in all chain seeds
                m = monomial_in(Xt, h, n)
                kk = key(m)
                if kk in terms:
                    if terms[kk][0] != c:
                        conflicts += 1
                else:
                    terms[kk] = (c, m, (k, h))
                used.add(k)
    S = {}
    for c, m, _ in terms.values():
        for mon, cc in m.items():
            S[mon] = S.get(mon, 0) + c * cc
    S = {m: c for m, c in S.items() if c}
    res = dict(xW)
    for m, c in S.items():
        res[m] = res.get(m, 0) - c
    res = {m: c for m, c in res.items() if c}
    seeds = sorted({v[2][0] for v in terms.values()})
    neg = [v for v in terms.values() if v[0] < 0]
    if verbose:
        print(f'  W={p} labels {a},{b}: |x_W|={len(xW)}; chain monomials found {len(terms)} in seeds k={seeds}; '
              f'conflicts {conflicts}; negative coefs {len(neg)}; residual {len(res)} terms', flush=True)
        if res:
            mins = sorted(res.items(), key=lambda t: (t[0][a] + t[0][b]))[:4]
            print('     residual sample:', mins, flush=True)
    return len(res) == 0, seeds, res, xW


if __name__ == '__main__':
    from sc12 import CLASSES
    import ast
    cls = sys.argv[1]
    i0 = int(sys.argv[2])
    p = ast.literal_eval(sys.argv[3])
    a, b = int(sys.argv[4]), int(sys.argv[5])
    K = int(sys.argv[6]) if len(sys.argv) > 6 else 6
    B0 = [k for k in CLASSES if k.startswith(cls)]
    B0 = CLASSES[B0[0]][0]
    span_test(B0, p, i0, a, b, K)
