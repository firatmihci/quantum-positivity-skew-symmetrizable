"""Round three: closure of the derivation calculus with the SPAN rule (general3.md, Theorem F').

Nodes: seeds within exchange-graph radius R of S0 (sc16.Ball, g-vector identification).
x = x_{i0}(S0).
Rules:
  start: every seed containing x;
  span : for a rank-two chain C = P_ab(u): if x is a combination of chain cluster monomials (times
         frozen monomials), and every monomial of the decomposition has at least one host seed
         (a chain seed where it is a local monomial) that is derived, then every seed of C is derived.
The span decomposition is found by r3span2 (local parts, residual screened at 3 random points mod
2^61-1; certificates are re-checked exactly by r3cert.py).
"""
import sys, time
from collections import defaultdict, deque
from sc16 import Ball, cols
from sc12 import CLASSES, skew_ok
from r3span2 import Chain, P


VERTEX = '--novertex' not in sys.argv


def vertex_cert(f, h, tries=400):
    """an integer vector xi with xi.h > xi.s for every other s in supp(f) (certifies that h is a vertex
    of the Newton polytope of f), or None if none is found.  Candidates: coordinate-type directions and
    pseudo-random integer vectors; every returned certificate is checked exactly."""
    import random
    pts = [s for s in f if s != h]
    if not pts:
        return tuple([0] * len(h))
    n = len(h)
    rng = random.Random(hash(h) & 0xffffffff)
    cands = []
    for i in range(n):
        for sg in (1, -1):
            cands.append(tuple(sg * (1000 if j == i else 1) for j in range(n)))
    for _ in range(tries):
        cands.append(tuple(rng.randint(-50, 50) for _ in range(n)))
    # direction pointing from the centroid to h, perturbed
    c = [sum(s[i] for s in pts) / len(pts) for i in range(n)]
    base = [h[i] - c[i] for i in range(n)]
    for _ in range(tries):
        cands.append(tuple(int(round(100 * base[i])) + rng.randint(-5, 5) for i in range(n)))
    for xi in cands:
        v = sum(a * b for a, b in zip(xi, h))
        if all(sum(a * b for a, b in zip(xi, s)) < v for s in pts):
            return xi
    return None


def walk(ball, u, a, b, K):
    """k -> node for the chain through u (labels a, b in u's labelling), |k| <= K, inside the ball."""
    out = {0: u}
    for first, sgn in ((a, 1), (b, -1)):
        node, la, lb = u, first, (b if first == a else a)
        for s in range(1, K + 1):
            nb = ball.adj[node][la]
            if nb is None:
                break
            v, perm = nb
            node, la, lb = v, perm[lb], perm[la]
            out[sgn * s] = node
    return out


def span_info(ball, u, a, b, i0, Kmax):
    """extend the chain only as far as it stays inside the ball (hosts outside are never derived),
    and at most Kmax steps each way."""
    w = ball.rep[u][0]
    wk = walk(ball, u, a, b, Kmax)
    kmin, kmax = min(wk), max(wk)
    ch = Chain(ball.B0, list(w), i0, a, b)
    ok, terms, conf = residual_hosts(ch)
    while not ok and (ch.hi < kmax or ch.lo > kmin):
        ch.extend_bounded(kmin, kmax)
        ok, terms, conf = residual_hosts(ch)
    return ok, terms, max(ch.hi, -ch.lo), ch


def residual_hosts(ch):
    terms = {}
    for k in range(ch.lo, ch.hi + 1):
        for h, c in ch.local(k).items():
            vv = []
            for v in ch.vals[k]:
                t = 1
                for i, e in enumerate(h):
                    t = t * pow(v[i], e % (P - 1), P) % P
                vv.append(t)
            kk = tuple(vv)
            if kk in terms:
                terms[kk][1].add(k)
                terms[kk][2][k] = h
            else:
                terms[kk] = [c, {k}, {k: h}]
    ok = True
    for j in range(len(ch.pts)):
        s = 0
        for h, c in ch.xW.items():
            t = c
            for i, e in enumerate(h):
                t = t * pow(ch.pts[j][i], e % (P - 1), P) % P
            s += t
        for kk, (c, ks, h) in terms.items():
            s -= c * kk[j]
        if s % P:
            ok = False
    return ok, terms, 0


def closure(B0, R, i0, label, Kmax=6, show=6, ball=None):
    t0 = time.time()
    ball = ball or Ball(B0, R)
    n = ball.n
    N = len(ball.rep)
    ex = tuple(int(r == i0) for r in range(n))
    star = [u for u in range(N) if ex in cols(ball.rep[u][3])]
    delta = {u: 0 for u in star}
    dq = deque(star)
    while dq:
        u = dq.popleft()
        for nb in ball.adj[u]:
            if nb is not None and nb[0] not in delta:
                delta[nb[0]] = delta[u] + 1
                dq.append(nb[0])
    der = {u: ('contains x',) for u in star}
    # enumerate chains once: canonical representative = node of least distance from S0
    chains = {}
    for u in range(N):
        for a in range(n):
            for b in range(a + 1, n):
                wk = walk(ball, u, a, b, 2 * R + 2)
                key = frozenset(wk.values())
                if key not in chains or ball.dist[u] < ball.dist[chains[key][0]]:
                    chains[key] = (u, a, b)
    info = {}
    nspan = nfail = 0
    changed, rounds = True, 0
    while changed:
        changed = False
        rounds += 1
        for key, (u, a, b) in chains.items():
            if all(v in der for v in key):
                continue
            if key not in info:
                ok, terms, K, ch = span_info(ball, u, a, b, i0, Kmax)
                wk = walk(ball, u, a, b, max(K, 1) + 1)
                hosts = []
                for (c, ks, hd) in terms.values():
                    hs = {wk.get(k) for k in ks} - {None}
                    vert = None
                    if VERTEX:
                        for k in sorted(ks, key=abs):
                            xi = vertex_cert(ch.x[k], hd[k])
                            if xi is not None:
                                vert = (k, hd[k], xi)
                                break
                    hosts.append((c, hs, vert))
                info[key] = (ok, hosts, K)
                nspan += ok
                nfail += (not ok)
            ok, hosts, K = info[key]
            if not ok:
                continue
            if all(vert is not None or any(v in der for v in hs) for c, hs, vert in hosts):
                for v in key:
                    if v not in der:
                        der[v] = ('span', u, a, b)
                        changed = True
    byd = defaultdict(lambda: [0, 0])
    und = []
    for u in range(N):
        byd[ball.dist[u]][0] += 1
        if u in der:
            byd[ball.dist[u]][1] += 1
        else:
            und.append(u)
    print(f'{label}; x = x_{i0}(S0); radius {R}: {N} seeds; chains {len(chains)} (span tested {len(info)}: '
          f'{nspan} in span, {nfail} not within K={Kmax}); rounds {rounds}; {time.time() - t0:.1f}s', flush=True)
    print('   by distance from S0 (seeds, derived):', {d: tuple(v) for d, v in sorted(byd.items())}, flush=True)
    if und:
        und.sort(key=lambda u: (ball.dist[u], delta.get(u, 99)))
        print(f'   underived: {len(und)}; examples:', [(ball.rep[u][0], delta.get(u)) for u in und[:show]], flush=True)
    return ball, der, info, chains


if __name__ == '__main__':
    args = [s for s in sys.argv[1:] if not s.startswith('--')]
    R = int(args[0])
    Kmax = int(args[1])
    names = args[2:]
    for nm in names:
        for k in [k for k in CLASSES if k.startswith(nm)]:
            B, d = CLASSES[k]
            assert skew_ok(B, d)
            ball = Ball(B, R)
            for i0 in range(len(B)):
                closure(B, R, i0, k, Kmax, ball=ball)
