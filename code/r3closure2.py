"""Round three: fast closure of the span-vertex calculus (Theorem F', general3.md).  Same rules as
r3closure.py, but x is expanded ONCE in every seed of the ball (exact, by substitution along the BFS
tree of representative words) and cluster values at random points modulo 2^61-1 are propagated
numerically.  Classical coefficient-free screen.

Rules (x = x_{i0}(S0)):
  start : seeds containing x;
  span  : chain C = P_ab(u) (inside the ball): x = sum of C-monomials read from the local parts of x
          at the chain seeds (residual tested at 3 random points); each monomial needs a derived host,
          or a host where it is a vertex of the Newton polytope of x (exact integer certificate).
Options: --novertex (span rule without the vertex clause).
"""
import sys, time, random
from collections import defaultdict, deque
from sc16 import Ball, cols
from sc12 import CLASSES, skew_ok
from r3span2 import substitute, P
from r3closure import vertex_cert


def chain_nodes(ball, u, a, b):
    """ordered list of (node, la, lb) along the chain through u, inside the ball (stops at the boundary
    or when the chain closes up)."""
    fwd, bwd = [], []
    seen = {(u, a, b), (u, b, a)}
    for first, out in ((a, fwd), (b, bwd)):
        node, la, lb = u, first, (b if first == a else a)
        while True:
            nb = ball.adj[node][la]
            if nb is None:
                break
            v, perm = nb
            node, la, lb = v, perm[lb], perm[la]
            if (node, la, lb) in seen or (node, lb, la) in seen:
                break
            seen.add((node, la, lb))
            out.append((node, la, lb))
    return list(reversed(bwd)) + [(u, a, b)] + fwd


def run(B0, R, i0, label, vertex=True, ball=None, show=6, npts=3):
    t0 = time.time()
    ball = ball or Ball(B0, R)
    n = ball.n
    N = len(ball.rep)
    widx = {tuple(ball.rep[u][0]): u for u in range(N)}
    rng = random.Random(99)
    pts = [[rng.randrange(2, P - 1) for _ in range(n)] for _ in range(npts)]
    XX = {0: {tuple(int(j == i0) for j in range(n)): 1}}
    V = [None] * N
    V[0] = [list(p) for p in pts]

    class Lazy:
        def __getitem__(self, u):
            if u not in XX:
                w = ball.rep[u][0]
                par = widx[tuple(w[:-1])]
                XX[u] = substitute(self[par], ball.rep[par][1], w[-1])
            return XX[u]
    X = Lazy()
    for u in range(1, N):
        w = ball.rep[u][0]
        par = widx[tuple(w[:-1])]
        k = w[-1]
        Bp = ball.rep[par][1]
        vals = []
        for v in V[par]:
            pp = mm = 1
            for i in range(n):
                if Bp[i][k] > 0:
                    pp = pp * pow(v[i], Bp[i][k], P) % P
                elif Bp[i][k] < 0:
                    mm = mm * pow(v[i], -Bp[i][k], P) % P
            v2 = list(v)
            v2[k] = (pp + mm) * pow(v[k], P - 2, P) % P
            vals.append(v2)
        V[u] = vals
    tx = time.time() - t0
    xval = [p[i0] for p in pts]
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
    chains = {}
    for u in range(N):
        for a in range(n):
            for b in range(a + 1, n):
                cn = chain_nodes(ball, u, a, b)
                key = frozenset(c[0] for c in cn)
                if key not in chains:
                    chains[key] = cn
    der = {u: ('contains x', None, 0) for u in star}
    stepno = [0]
    info = {}
    stat = defaultdict(int)

    def analyse(cn):
        """adaptive: start at the chain node closest to S0, add neighbours outward until the residual
        vanishes (or the chain inside the ball is exhausted)."""
        i_min = min(range(len(cn)), key=lambda i: ball.dist[cn[i][0]])
        lo = hi = i_min
        terms = {}

        def add(i):
            node, la, lb = cn[i]
            for h, c in X[node].items():
                if h[la] >= 0 and h[lb] >= 0:
                    vv = []
                    for v in V[node]:
                        t = 1
                        for ii, e in enumerate(h):
                            if e:
                                t = t * pow(v[ii], e % (P - 1), P) % P
                        vv.append(t)
                    vv = tuple(vv)
                    if vv in terms:
                        terms[vv][1].append((node, h))
                    else:
                        terms[vv] = [c, [(node, h)]]

        def resid_ok():
            return all((sum(c * vv[j] for vv, (c, _) in terms.items()) - xval[j]) % P == 0 for j in range(npts))
        add(i_min)
        ok = resid_ok()
        while not ok and (lo > 0 or hi < len(cn) - 1):
            if lo > 0:
                lo -= 1
                add(lo)
            if hi < len(cn) - 1:
                hi += 1
                add(hi)
            ok = resid_ok()
        hosts = [[c, hl, 'unknown'] for vv, (c, hl) in terms.items()]
        return ok, hosts

    def satisfied(hent):
        c, hl, vert = hent
        if any(nd in der for nd, h in hl):
            return True
        if not vertex:
            return False
        if vert == 'unknown':
            vert = None
            for node, h in hl:
                xi = vertex_cert(X[node], h, tries=150)
                if xi is not None:
                    vert = (node, h, xi)
                    break
            hent[2] = vert
            stat['vertex checks'] += 1
        return vert is not None

    changed, rounds = True, 0
    while changed:
        changed = False
        rounds += 1
        for key, cn in chains.items():
            if all(v in der for v in key):
                continue
            if key not in info:
                info[key] = analyse(cn)
                stat['in span' if info[key][0] else 'not in span'] += 1
            ok, hosts = info[key]
            if not ok:
                continue
            if all(satisfied(he) for he in hosts):
                stepno[0] += 1
                for v in key:
                    if v not in der:
                        der[v] = ('span', key, stepno[0])
                        changed = True
    byd = defaultdict(lambda: [0, 0])
    und = []
    for u in range(N):
        byd[ball.dist[u]][0] += 1
        if u in der:
            byd[ball.dist[u]][1] += 1
        else:
            und.append(u)
    print(f'{label}; x = x_{i0}(S0); radius {R}: {N} seeds; chains {len(chains)} ({dict(stat)}); vertex rule {vertex}; '
          f'rounds {rounds}; expansions {tx:.1f}s, total {time.time() - t0:.1f}s; expanded in {len(XX)} seeds, max |x_u| = {max(len(f) for f in XX.values())}', flush=True)
    print('   by distance from S0 (seeds, derived):', {d: tuple(v) for d, v in sorted(byd.items())}, flush=True)
    if und:
        und.sort(key=lambda u: (ball.dist[u], delta.get(u, 99)))
        print(f'   underived: {len(und)}; examples:', [(ball.rep[u][0], delta.get(u)) for u in und[:show]], flush=True)
    return ball, der, info, chains, X


if __name__ == '__main__':
    args = [s for s in sys.argv[1:] if not s.startswith('--')]
    R = int(args[0])
    names = args[1:]
    vertex = '--novertex' not in sys.argv
    xs = None
    for a in sys.argv:
        if a.startswith('--x='):
            xs = [int(t) for t in a[4:].split(',')]
    for nm in names:
        for k in [k for k in CLASSES if k.startswith(nm)]:
            B, d = CLASSES[k]
            assert skew_ok(B, d)
            ball = Ball(B, R)
            for i0 in (xs if xs is not None else range(len(B))):
                run(B, R, i0, k, vertex, ball=ball)
