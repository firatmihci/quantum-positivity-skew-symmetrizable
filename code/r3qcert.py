"""Round three: QUANTUM certificate of a span-vertex derivation (Theorem F', general3.md).

1. Classical closure (r3closure2) finds a derivation of the target seed T for x = x_{i0}(S0).
2. The chains used (the derivation tree of T, in derivation order) are re-checked in the quantum
   pattern with principal coefficients at S0: exact quantum identity x = sum c_j Z_j along each chain
   (r3qspan.qspan), and for every monomial Z_j a host that was certified earlier, or a vertex
   certificate in the full exponent lattice (Lemma V).
Every quantum identity is exact (Laurent polynomials over Z[v^+-1]); nothing is screened modulo p.
"""
import sys, ast, time
from sc12 import CLASSES
from r3closure2 import run as closure, chain_nodes
from r3qspan import qspan


def walk_k(ball, u, a, b, K):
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


def certify(cls, R, i0, Tword, Kq=4):
    from r3extra import EXTRA
    allc = dict(CLASSES); allc.update(EXTRA)
    B, D = allc[[k for k in allc if k.startswith(cls)][0]]
    ball, der, info, chains, X = closure(B, R, i0, cls)
    T = next(u for u in range(len(ball.rep)) if tuple(ball.rep[u][0]) == tuple(Tword))
    assert T in der, 'target not derived classically'
    # derivation tree in step order
    need, todo = set(), [T]
    used = []
    while todo:
        u = todo.pop()
        tag, key, st = der[u]
        if tag == 'contains x' or key in need:
            continue
        need.add(key)
        used.append((st, key))
        ok, hosts = info[key]
        for c, hl, vert in hosts:
            cand = [nd for nd, h in hl if nd in der and der[nd][2] < st]
            if cand:
                todo.append(min(cand, key=lambda nd: der[nd][2]))
    used.sort(key=lambda t: t[0])
    print(f'derivation tree of T={tuple(Tword)}: {len(used)} chains', flush=True)
    cert = {u: 0 for u in der if der[u][0] == 'contains x'}
    for st, key in used:
        cn = chains[key]
        i_min = min(range(len(cn)), key=lambda i: ball.dist[cn[i][0]])
        u, la, lb = cn[i_min]
        p = list(ball.rep[u][0])
        t0 = time.time()
        res = None
        for K in range(1, Kq + 1):
            res = qspan(B, D, i0, p, la, lb, K, verbose=False)
            if res[0]:
                break
        ok, terms, vert, xs = res
        wk = walk_k(ball, u, la, lb, K)
        good = ok
        nvert = 0
        for (c, M, hd), (cv, ks, vk) in zip(terms.values(), vert):
            hostnodes = [wk.get(k) for k in hd]
            if any(h is not None and h in cert and cert[h] < st for h in hostnodes):
                if not all(x > 0 for x in c.values()):
                    good = False
                continue
            if vk is not None:
                nvert += 1
                continue
            good = False
        print(f'  step {st}: chain at {tuple(p)} labels {la},{lb}: quantum identity {ok} (K={K}), '
              f'{len(terms)} monomials, {nvert} by vertex certificates: {"CERTIFIED" if good else "FAILED"} '
              f'({time.time() - t0:.1f}s)', flush=True)
        if not good:
            return False
        for v in key:
            cert.setdefault(v, st)
    print(f'T = {tuple(Tword)} certified: {T in cert}', flush=True)
    return T in cert


if __name__ == '__main__':
    certify(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), ast.literal_eval(sys.argv[4]))
