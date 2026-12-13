"""Round three: QUANTUM certification of the whole span-vertex closure inside a ball.
Every chain used by the classical closure (r3closure2), in derivation order, is re-checked exactly in
the quantum pattern with principal coefficients at S0 (r3qspan.qspan): exact identity, and each monomial
has a host certified at an earlier step or an exact vertex certificate in the full lattice.
Output: the number of seeds certified per distance from S0, for every initial x.
Usage: python3 r3qcertall.py R class-prefix [--x=i,j]"""
import sys, time
from collections import defaultdict
from sc12 import CLASSES
from r3extra import EXTRA
from sc16 import Ball
from r3closure2 import run as closure
from r3qspan import qspan
from r3qcert import walk_k


def certall(B, D, R, i0, label, ball, Kq=4):
    t0 = time.time()
    ball, der, info, chains, X = closure(B, R, i0, label, ball=ball)
    steps = sorted({(der[u][2], der[u][1]) for u in der if der[u][0] == 'span'}, key=lambda t: t[0])
    cert = {u: 0 for u in der if der[u][0] == 'contains x'}
    failed = []
    for st, key in steps:
        if all(v in cert for v in key):
            continue
        cn = chains[key]
        i_min = min(range(len(cn)), key=lambda i: ball.dist[cn[i][0]])
        u, la, lb = cn[i_min]
        p = list(ball.rep[u][0])
        res = None
        for K in range(1, Kq + 1):
            res = qspan(B, D, i0, p, la, lb, K, verbose=False)
            if res[0]:
                break
        ok, terms, vert, xs = res
        wk = walk_k(ball, u, la, lb, K)
        good = ok
        for (c, M, hd), (cv, ks, vk) in zip(terms.values(), vert):
            hostnodes = [wk.get(k) for k in hd]
            if any(h is not None and h in cert for h in hostnodes):
                if not all(x > 0 for x in c.values()):
                    good = False
                continue
            if vk is None:
                good = False
        if good:
            for v in key:
                cert.setdefault(v, st)
        else:
            failed.append((tuple(p), la, lb, ok))
    byd = defaultdict(lambda: [0, 0])
    for v in range(len(ball.rep)):
        byd[ball.dist[v]][0] += 1
        if v in cert:
            byd[ball.dist[v]][1] += 1
    print(f'QUANTUM {label}; x_{i0}; radius {R}: certified (seeds, certified) by distance '
          f'{ {d: tuple(c) for d, c in sorted(byd.items())} }; chains failed {failed[:4]} ({time.time() - t0:.1f}s)',
          flush=True)


if __name__ == '__main__':
    R = int(sys.argv[1]); nm = sys.argv[2]
    allc = dict(CLASSES); allc.update(EXTRA)
    xs = None
    for a in sys.argv:
        if a.startswith('--x='):
            xs = [int(t) for t in a[4:].split(',')]
    for k in [k for k in allc if k.startswith(nm)]:
        B, D = allc[k]
        ball = Ball(B, R)
        for i0 in (xs if xs is not None else range(len(B))):
            certall(B, D, R, i0, k, ball)
