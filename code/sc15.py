"""Round two (continuation): independent exact re-verification of the (SC*) counterexamples of sc12.

Written from scratch; shares no code with sc.py ... sc14.py.  Classical, coefficient-free cluster
variables are computed as full Laurent polynomials with integer coefficients (exact division with
an integrality assertion).  Cluster variables are compared as Laurent polynomials in the base seed
T (no g-vectors, no tropical evaluation).

For a pair (x, T) given by a word u read T -> S0 (x = the variable created by the last letter):
  1. delta(x, T) = len(u): x is not a cluster variable of any seed at tree distance < len(u) from T;
  2. all reduced words of length len(u) from T whose last mutation creates x (= all geodesics);
  3. for each geodesic, with W the vertex before the terminal two-label segment (seen from S0),
     the expansion of x in W, W[a], W[b]:
       NN(W; a, b)  : no monomial of x in W with h_a < 0 and h_b < 0,
       SC_a(W[a])   : every monomial of x in W[a] with h_a > 0 has h_b >= 0,
       SC_b(W[b])   : every monomial of x in W[b] with h_b > 0 has h_a >= 0.
     Lemma A (general2.md) predicts NN = SC_a = SC_b.  The pair is BLOCKED if all are False for every geodesic.
Usage: python3 sc15.py            (runs the built-in list of claimed blocked pairs)
"""
import sys, time, itertools


def mutate_matrix(B, k):
    n = len(B)
    return [[-B[i][j] if (i == k or j == k) else
             B[i][j] + max(B[i][k], 0) * max(B[k][j], 0) - max(-B[i][k], 0) * max(-B[k][j], 0)
             for j in range(n)] for i in range(n)]


def pmul(f, g):
    out = {}
    for a, x in f.items():
        for b, y in g.items():
            k = tuple(i + j for i, j in zip(a, b))
            out[k] = out.get(k, 0) + x * y
    return {k: c for k, c in out.items() if c}


def ppow(f, e, n):
    r = {(0,) * n: 1}
    for _ in range(e):
        r = pmul(r, f)
    return r


def pdiv(f, g):
    """exact quotient f / g of Laurent polynomials, integer arithmetic, lex leading terms (heap)."""
    import heapq
    lg = max(g)
    cg = g[lg]
    r = dict(f)
    heap = [tuple(-x for x in k) for k in r]
    heapq.heapify(heap)
    q = {}
    while heap:
        neg = heapq.heappop(heap)
        lr = tuple(-x for x in neg)
        c0 = r.get(lr, 0)
        if not c0:
            continue
        c, rem = divmod(c0, cg)
        assert rem == 0, 'non-integral quotient'
        s = tuple(i - j for i, j in zip(lr, lg))
        q[s] = c
        for k, x in g.items():
            kk = tuple(i + j for i, j in zip(k, s))
            old = r.get(kk, 0)
            v = old - c * x
            if v:
                r[kk] = v
                if not old:
                    heapq.heappush(heap, tuple(-y for y in kk))
            else:
                r.pop(kk, None)
        assert lr not in r
    assert not r
    return q


def mutate_seed(X, B, k):
    n = len(B)
    p = {(0,) * n: 1}
    m = {(0,) * n: 1}
    for i in range(n):
        if B[i][k] > 0:
            p = pmul(p, ppow(X[i], B[i][k], n))
        elif B[i][k] < 0:
            m = pmul(m, ppow(X[i], -B[i][k], n))
    s = dict(p)
    for kk, c in m.items():
        s[kk] = s.get(kk, 0) + c
    X2 = list(X)
    X2[k] = pdiv(s, X[k])
    return X2, mutate_matrix(B, k)


def initial(n):
    return [{tuple(int(i == j) for i in range(n)): 1} for j in range(n)]


def run(B, word):
    X = initial(len(B))
    for k in word:
        X, B = mutate_seed(X, B, k)
    return X, B


def key(f):
    return frozenset(f.items())


def verify(B, word_S0_T, label):
    t0 = time.time()
    n = len(B)
    u = list(reversed(word_S0_T))          # T -> S0
    N = len(u)
    X, _ = run(B, u)
    x = X[u[-1]]
    kx = key(x)
    # 1./2. exact filter: values at a random point modulo a large prime.  Different values => different
    # Laurent polynomials (exact); equal values are then confirmed by full polynomial comparison.
    P = (1 << 61) - 1
    import random as _r
    rng = _r.Random(12345)
    pt = [rng.randrange(2, P - 1) for _ in range(n)]

    def ev(f):
        s = 0
        for h, c in f.items():
            t = c
            for i, e in enumerate(h):
                t = t * pow(pt[i], e % (P - 1), P) % P
            s = (s + t) % P
        return s

    def mstep(vals, Bs, k):
        p = m = 1
        for i in range(n):
            if Bs[i][k] > 0:
                p = p * pow(vals[i], Bs[i][k], P) % P
            elif Bs[i][k] < 0:
                m = m * pow(vals[i], -Bs[i][k], P) % P
        v2 = list(vals)
        v2[k] = (p + m) * pow(vals[k], P - 2, P) % P
        return v2, mutate_matrix(Bs, k)
    xval = ev(x)
    closer = False
    level = [((), list(pt), B)]
    for depth in range(1, N):
        nxt = []
        for w, vs, Bs in level:
            for k in range(n):
                if w and w[-1] == k:
                    continue
                v2, B2 = mstep(vs, Bs, k)
                if v2[k] == xval and key(run(B, list(w + (k,)))[0][k]) == kx:
                    closer = True
                nxt.append((w + (k,), v2, B2))
        level = nxt
    if any(v == xval for v in pt):
        closer = closer or any(key(f) == kx for f in initial(n))
    geo = []
    for w, vs, Bs in level:
        for k in range(n):
            if w and w[-1] == k:
                continue
            v2, _ = mstep(vs, Bs, k)
            if v2[k] == xval and key(run(B, list(w + (k,)))[0][k]) == kx:
                geo.append(w + (k,))
    # 3. the step at each geodesic
    rows = []
    for w in geo:
        if len(set(w)) < 3:
            rows.append((w, 'two labels', None))
            continue
        pair = {w[0], w[1]}
        l = 2
        while l < N and w[l] in pair:
            l += 1
        a = w[l - 1]
        b = (pair - {a}).pop()
        BW = B
        for k in w[:l]:
            BW = mutate_matrix(BW, k)
        XW, _ = run(BW, list(w[l:]))
        xW = XW[w[-1]]
        nn = not any(h[a] < 0 and h[b] < 0 for h in xW)
        bad = sorted(h for h in xW if h[a] < 0 and h[b] < 0)
        Ba = mutate_matrix(BW, a)
        Xa, _ = run(Ba, [a] + list(w[l:]))
        sca = all(h[b] >= 0 for h in Xa[w[-1]] if h[a] > 0)
        Bb = mutate_matrix(BW, b)
        Xb, _ = run(Bb, [b] + list(w[l:]))
        scb = all(h[a] >= 0 for h in Xb[w[-1]] if h[b] > 0)
        rows.append((w, (a, b, l), (nn, sca, scb, len(xW), bad[:2])))
    blocked = (not closer) and all(r[2] is not None and not any(r[2][:3]) for r in rows) and len(rows) > 0
    print(f'{label}; S0->T {word_S0_T}; x has {len(x)} monomials in T; x in a closer seed: {closer}; '
          f'geodesic words (T->S0): {len(geo)}', flush=True)
    for w, info, res in rows:
        print(f'    {list(w)} (a,b,l)={info}: NN, SC_a, SC_b = {res[:3] if res else None}; '
              f'|supp_W x| = {res[3] if res else "-"}; some bad monomials {res[4] if res else ""}', flush=True)
        if res:
            assert res[0] == res[1] == res[2], 'Lemma A violated'
    print(f'    => BLOCKED: {blocked}   ({time.time() - t0:.1f}s)', flush=True)
    return blocked


CASES = [
    ('Markov + 0->3, 1->3', [[0, 2, -2, 1], [-2, 0, 2, 1], [2, -2, 0, 0], [-1, -1, 0, 0]], [1, 0, 3, 1, 0]),
    ('K4-type: Markov + 3 with double arrows 0=>3=>1',
     [[0, 2, -2, 2], [-2, 0, 2, -2], [2, -2, 0, 0], [-2, 2, 0, 0]], [3, 0, 1, 3, 0]),
    ('Markov D=2 + vertex D=3, 0->3', [[0, 2, -2, 3], [-2, 0, 2, 0], [2, -2, 0, 0], [-2, 0, 0, 0]], [2, 0, 3, 0, 2]),
    ('Markov D=2 + vertex D=3, 0->3->1', [[0, 2, -2, 3], [-2, 0, 2, -3], [2, -2, 0, 0], [-2, 2, 0, 0]], [3, 0, 1, 3, 0]),
    ('cyclic D=(2,3,6) + 3 (D_3=1), 3->0', [[0, 3, -6, -1], [-2, 0, 4, 0], [2, -2, 0, 0], [2, 0, 0, 0]], [3, 0, 1, 0, 3]),
    ('cycle D=(2,3,1) + 3, D=(2,3,1,1), 3->2', [[0, 3, -1, 0], [-2, 0, 1, 0], [2, -3, 0, -1], [0, 0, 1, 0]], [0, 2, 1, 2, 0]),
    ('oriented 4-cycle with all double arrows', [[0, 2, 0, -2], [-2, 0, 2, 0], [0, -2, 0, 2], [2, 0, -2, 0]], [0, 1, 2, 1, 0]),
    ('rank 5: Markov D=2 + 3 (D=3) + 4 (D=1)',
     [[0, 2, -2, 3, 0], [-2, 0, 2, 0, 0], [2, -2, 0, 0, 0], [-2, 0, 0, 0, 1], [0, 0, 0, -3, 0]], [0, 3, 4, 3, 0]),
]

if __name__ == '__main__':
    sel = sys.argv[1:]
    for lab, B, w in CASES:
        if sel and not any(lab.startswith(s) for s in sel):
            continue
        verify(B, w, lab)
