"""Round two (continuation): independent check of the NN decisions used by sc16.py.

NN_W(x; a, b) is decided here by exact bivariate arithmetic, with no tropical evaluation and no
Kronecker packing: along the mutation path from W to S0 every cluster variable is specialized at
x_j = 1 (j != a, b).  Specialization is a ring map into Z[x_a^{+-1}, x_b^{+-1}] and the specialized
variables are nonzero, so each exchange step is an exact division there.  By classical positivity
(Gross-Hacking-Keel-Kontsevich, JAMS 2018) no cancellation occurs, so the specialized polynomial has
support equal to the projection of supp_W(x) to (h_a, h_b).

Usage: python3 sc17.py R class-prefix [--rank3]
Runs the sc16 fixed point twice on the same ball, once with sc12.NN and once with the bivariate NN,
and compares every NN value computed and the two derived sets.
"""
import sys, heapq, time
import sc12, sc16
from sc12 import mutate_matrix, CLASSES


def bmul(f, g):
    out = {}
    for (a1, b1), x in f.items():
        for (a2, b2), y in g.items():
            k = (a1 + a2, b1 + b2)
            out[k] = out.get(k, 0) + x * y
    return {k: c for k, c in out.items() if c}


def bpow(f, e):
    r = {(0, 0): 1}
    base = f
    while e:
        if e & 1:
            r = bmul(r, base)
        e >>= 1
        if e:
            base = bmul(base, base)
    return r


def bdiv(f, g):
    lg = max(g)
    cg = g[lg]
    r = dict(f)
    heap = [(-k[0], -k[1]) for k in r]
    heapq.heapify(heap)
    q = {}
    while heap:
        na, nb = heapq.heappop(heap)
        lr = (-na, -nb)
        c0 = r.get(lr, 0)
        if not c0:
            continue
        c, rem = divmod(c0, cg)
        assert rem == 0, 'non-integral quotient'
        s = (lr[0] - lg[0], lr[1] - lg[1])
        q[s] = c
        for k, x in g.items():
            kk = (k[0] + s[0], k[1] + s[1])
            old = r.get(kk, 0)
            v = old - c * x
            if v:
                r[kk] = v
                if not old:
                    heapq.heappush(heap, (-kk[0], -kk[1]))
            else:
                r.pop(kk, None)
    assert not r
    return q


def proj_x(BW, path, last, a, b):
    n = len(BW)
    X = []
    for j in range(n):
        if j == a:
            X.append({(1, 0): 1})
        elif j == b:
            X.append({(0, 1): 1})
        else:
            X.append({(0, 0): 1})
    B = BW
    for k in path:
        p = {(0, 0): 1}
        m = {(0, 0): 1}
        for i in range(n):
            if B[i][k] > 0:
                p = bmul(p, bpow(X[i], B[i][k]))
            elif B[i][k] < 0:
                m = bmul(m, bpow(X[i], -B[i][k]))
        s = dict(p)
        for kk, c in m.items():
            s[kk] = s.get(kk, 0) + c
        X[k] = bdiv(s, X[k])
        B = mutate_matrix(B, k)
    return X[last]


def NN_hybrid(BW, path, last, a, b):
    """sc12.NN (d-vector shortcut, tropical certificates, capped Kronecker); where sc12 is undecided,
    the exact bivariate computation.  Always decided."""
    r = sc12.NN(BW, path, last, a, b)
    if r[0] is None:
        sc12.stats['bivariate fallback'] += 1
        return NN_biv(BW, path, last, a, b)
    return r


def NN_biv(BW, path, last, a, b):
    f = proj_x(BW, path, last, a, b)
    assert all(c > 0 for c in f.values()), 'negative coefficient (would contradict classical positivity)'
    return (not any(i < 0 and j < 0 for i, j in f)), 'biv'


if __name__ == '__main__':
    args = [s for s in sys.argv[1:] if not s.startswith('--')]
    rank3 = '--rank3' in sys.argv
    R = int(args[0])
    k = [k for k in CLASSES if k.startswith(args[1])][0]
    B, d = CLASSES[k]
    ball = sc16.Ball(B, R)
    print(f'== {k}: radius {R}, {len(ball.rep)} seeds; rank3 {rank3}', flush=True)
    orig = sc16.NN
    for i0 in range(len(B)):
        t0 = time.time()
        sc16.NN = orig
        sc12.BITCAP = 2 * 10 ** 7
        log1 = {}

        def rec1(BW, path, last, a, b, _log=log1):
            r = orig(BW, path, last, a, b)
            _log[(tuple(path), a, b)] = r[0]
            return r
        sc16.NN = rec1
        c1, u1, _ = sc16.analyse(ball, i0, k, rank3, quiet=True, optimistic=True)
        log2 = {}

        def rec2(BW, path, last, a, b, _log=log2):
            r = NN_biv(BW, path, last, a, b)
            _log[(tuple(path), a, b)] = r[0]
            return r
        sc16.NN = rec2
        c2, u2, _ = sc16.analyse(ball, i0, k, rank3, quiet=True)
        common = set(log1) & set(log2)
        disagree = [kk for kk in common if log1[kk] is not None and log1[kk] != log2[kk]]
        undec = sum(1 for kk in common if log1[kk] is None)
        print(f'  x_{i0}: NN values compared {len(common)} (sc12 undecided {undec}), disagreements {len(disagree)}; '
              f'derived sc12-optimistic {len(c1)}, bivariate-exact {len(c2)}, same set: {set(c1) == set(c2)}; '
              f'{time.time() - t0:.1f}s', flush=True)
        if disagree:
            print('   DISAGREE', disagree[:3], flush=True)
    sc16.NN = orig
