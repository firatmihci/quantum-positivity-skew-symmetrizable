"""Round three: how often does the span condition (Lemma F) fail?  For every chain inside the ball
of radius R and every initial cluster variable x, decide (classical screen, adaptive extension inside
the ball) whether x is a combination of chain cluster monomials.  Failures are listed with the chain
type (b_ab * b_ba at the base node and the widths d_a, d_b).  A failure 'inside the ball' can also mean
that the decomposition needs chain seeds outside the ball; such chains are reported separately when
the chain is cut by the ball boundary on a side where it was not exhausted."""
import sys, random
from collections import defaultdict
from sc12 import CLASSES, skew_ok
from sc16 import Ball
from r3span2 import substitute, P
from r3closure2 import chain_nodes
from r3extra import EXTRA


def stat(B, D, R, label):
    ball = Ball(B, R)
    n, N = ball.n, len(ball.rep)
    widx = {tuple(ball.rep[u][0]): u for u in range(N)}
    rng = random.Random(5)
    pts = [[rng.randrange(2, P - 1) for _ in range(n)] for _ in range(3)]
    V = [None] * N
    V[0] = [list(p) for p in pts]
    for u in range(1, N):
        w = ball.rep[u][0]; par = widx[tuple(w[:-1])]; k = w[-1]; Bp = ball.rep[par][1]
        vals = []
        for v in V[par]:
            pp = mm = 1
            for i in range(n):
                if Bp[i][k] > 0: pp = pp * pow(v[i], Bp[i][k], P) % P
                elif Bp[i][k] < 0: mm = mm * pow(v[i], -Bp[i][k], P) % P
            v2 = list(v); v2[k] = (pp + mm) * pow(v[k], P - 2, P) % P
            vals.append(v2)
        V[u] = vals
    chains = {}
    for u in range(N):
        for a in range(n):
            for b in range(a + 1, n):
                cn = chain_nodes(ball, u, a, b)
                chains.setdefault(frozenset(c[0] for c in cn), cn)
    for i0 in range(n):
        XX = {0: {tuple(int(j == i0) for j in range(n)): 1}}

        def X(u):
            if u not in XX:
                w = ball.rep[u][0]; par = widx[tuple(w[:-1])]
                XX[u] = substitute(X(par), ball.rep[par][1], w[-1])
            return XX[u]
        xval = [p[i0] for p in pts]
        cnt = defaultdict(int)
        fails = []
        for key, cn in chains.items():
            if max(ball.dist[c[0]] for c in cn) > R - 1 and len(cn) < 3:
                cnt['skipped (boundary)'] += 1
                continue
            i_min = min(range(len(cn)), key=lambda i: ball.dist[cn[i][0]])
            lo = hi = i_min
            terms = {}

            def add(i):
                node, la, lb = cn[i]
                for h, c in X(node).items():
                    if h[la] >= 0 and h[lb] >= 0:
                        vv = []
                        for v in V[node]:
                            t = 1
                            for ii, e in enumerate(h):
                                if e: t = t * pow(v[ii], e % (P - 1), P) % P
                            vv.append(t)
                        terms.setdefault(tuple(vv), c)

            def ok():
                return all((sum(c * vv[j] for vv, c in terms.items()) - xval[j]) % P == 0 for j in range(3))
            add(i_min)
            good = ok()
            while not good and (lo > 0 or hi < len(cn) - 1):
                if lo > 0: lo -= 1; add(lo)
                if hi < len(cn) - 1: hi += 1; add(hi)
                good = ok()
            if good:
                cnt['in span'] += 1
            else:
                u, la, lb = cn[i_min]
                Bu = ball.rep[u][1]
                closed = len(cn) > 1 and cn[0][0] == cn[-1][0]
                cnt['not in span'] += 1
                fails.append((ball.rep[u][0], la, lb, Bu[la][lb] * Bu[lb][la], (D[la], D[lb]), len(cn)))
        print(f'{label}; x_{i0}; radius {R}: {dict(cnt)}', flush=True)
        for f in fails[:8]:
            print(f'    not in span: base {f[0]} labels {f[1]},{f[2]}; b_ab*b_ba = {f[3]}; widths {f[4]}; '
                  f'chain nodes in ball {f[5]}', flush=True)


if __name__ == '__main__':
    R = int(sys.argv[1])
    allc = dict(CLASSES); allc.update(EXTRA)
    for nm in sys.argv[2:]:
        for k in [k for k in allc if k.startswith(nm)]:
            B, d = allc[k]
            stat(B, d, R, k)
