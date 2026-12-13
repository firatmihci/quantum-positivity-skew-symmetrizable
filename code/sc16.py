"""Round two (continuation): the derivation calculus of Theorem 4' (general2.md section 6), finished.

Supersedes the unfinished sc14.py (same rules, faster: label permutations between neighbouring
seeds are precomputed, so rank-two chains are walked on the adjacency structure).

Fix the base seed S0 and x = x_{i0}(S0).  Nodes: unlabelled seeds at exchange-graph distance <= R from
S0, identified by their g-vector sets with respect to S0 (each node keeps one labelled representative,
reached by a reduced word from S0).
Rules:
  base : seeds containing x, and every seed of a rank-two chain P_ab(S) through such a seed S;
  move : if W, W[a], W[b] are derived and NN(W; a, b) holds (no monomial of x in W with h_a < 0 and
         h_b < 0), then every seed of the chain P_ab(W) is derived.
Optional rule (flag --rank3, depends on Tang arXiv:2609.30387, unrefereed):
  base3: every seed of a rank-three pattern P_abc(S) through a seed S containing x.
Chains are followed only inside the ball, so the computed set is a subset of the true derived set.
For every derived node a certificate (the rule that derived it) is stored; derive_cert() prints it.
"""
import sys, time
from collections import defaultdict, deque
from sc12 import mutate_matrix, NN, CLASSES, stats, skew_ok


def gstep(B0, B, C, G, k):
    n = len(B0)
    gk = [-G[r][k] + sum(max(B[i][k], 0) * G[r][i] for i in range(n))
          - sum(max(C[j][k], 0) * B0[r][j] for j in range(n)) for r in range(n)]
    G2 = [row[:] for row in G]
    for r in range(n):
        G2[r][k] = gk[r]
    C2 = [[-C[i][j] if j == k else
           C[i][j] + max(C[i][k], 0) * max(B[k][j], 0) - max(-C[i][k], 0) * max(-B[k][j], 0)
           for j in range(n)] for i in range(n)]
    return mutate_matrix(B, k), C2, G2


def cols(G):
    n = len(G)
    return [tuple(G[r][j] for r in range(n)) for j in range(n)]


class Ball:
    def __init__(self, B0, R):
        self.B0, self.R, self.n = B0, R, len(B0)
        n = self.n
        I = [[int(i == j) for j in range(n)] for i in range(n)]
        self.rep = []              # node -> (word, B, C, G)
        self.index = {}
        self.dist = []
        self._add((), B0, I, I, 0)
        frontier = [0]
        self.adj = {}
        for depth in range(1, R + 1):
            nf = []
            for u in frontier:
                w, B, C, G = self.rep[u]
                for k in range(n):
                    B2, C2, G2 = gstep(B0, B, C, G, k)
                    kk = frozenset(cols(G2))
                    if kk not in self.index:
                        v = self._add(w + (k,), B2, C2, G2, depth)
                        nf.append(v)
            frontier = nf
        # adjacency with label permutations
        for u in range(len(self.rep)):
            w, B, C, G = self.rep[u]
            row = []
            for k in range(n):
                B2, C2, G2 = gstep(B0, B, C, G, k)
                kk = frozenset(cols(G2))
                v = self.index.get(kk)
                if v is None:
                    row.append(None)
                    continue
                rc = cols(self.rep[v][3])
                pos = {c: j for j, c in enumerate(rc)}
                perm = tuple(pos[c] for c in cols(G2))
                row.append((v, perm))
            self.adj[u] = row

    def _add(self, w, B, C, G, d):
        u = len(self.rep)
        self.rep.append((w, B, C, G))
        self.index[frozenset(cols(G))] = u
        self.dist.append(d)
        return u

    OUT = 12      # a chain may leave the ball and come back (finite-type chains); walk this far outside

    def chain(self, u, a, b):
        """nodes of the rank-two chain P_ab through u (labels a, b in u's representative labelling) that lie
        in the ball.  Outside the ball the chain is followed for up to OUT steps with explicit g-vector
        mutation, so finite-type chains crossing the boundary are complete (sc16reentry.py: in the tested
        balls every re-entry happens after 2 or 4 outside steps; none after 5 to 40)."""
        out = [u]
        seen = {(u, a, b), (u, b, a)}
        for first in (a, b):
            node, la, lb = u, first, (b if first == a else a)
            while True:
                nb = self.adj[node][la]
                if nb is None:
                    # walk outside
                    w, Bm, C, G = self.rep[node]
                    st = gstep(self.B0, Bm, C, G, la)
                    la, lb = lb, la
                    back = None
                    for _ in range(self.OUT):
                        st = gstep(self.B0, st[0], st[1], st[2], la)
                        la, lb = lb, la
                        v = self.index.get(frozenset(cols(st[2])))
                        if v is not None:
                            rc = cols(self.rep[v][3])
                            pos = {c: j for j, c in enumerate(rc)}
                            perm = [pos[c] for c in cols(st[2])]
                            back = (v, perm[la], perm[lb])
                            break
                    if back is None:
                        break
                    node, la, lb = back
                else:
                    v, perm = nb
                    node, la, lb = v, perm[lb], perm[la]      # next step uses the other label
                if (node, la, lb) in seen or (node, lb, la) in seen:
                    break
                seen.add((node, la, lb))
                out.append(node)
        return out

    def chain3(self, u, labels):
        """nodes of the rank-three pattern through u in the given three labels (inside the ball)."""
        out = {u}
        dq = deque([(u, labels)])
        seen = {(u, frozenset(labels))}
        while dq:
            node, labs = dq.popleft()
            for i, l in enumerate(labs):
                nb = self.adj[node][l]
                if nb is None:
                    continue
                v, perm = nb
                labs2 = tuple(perm[t] for t in labs)
                key = (v, frozenset(labs2))
                if key in seen:
                    continue
                seen.add(key)
                out.add(v)
                dq.append((v, labs2))
        return out


def analyse(ball, i0, label, rank3=False, show=3, quiet=False, optimistic=False):
    """optimistic=True treats undecided NN (size cap) as true: the result is then a SUPERSET of the
    true derived set inside the ball, so 'underived' becomes a rigorous statement."""
    t0 = time.time()
    n = ball.n
    N = len(ball.rep)
    ex = tuple(int(r == i0) for r in range(n))
    star = [u for u in range(N) if ex in cols(ball.rep[u][3])]
    # distance to the star of x inside the ball
    delta = {u: 0 for u in star}
    dq = deque(star)
    while dq:
        u = dq.popleft()
        for nb in ball.adj[u]:
            if nb is not None and nb[0] not in delta:
                delta[nb[0]] = delta[u] + 1
                dq.append(nb[0])
    cert = {}
    for u in star:
        cert[u] = ('contains x',)
    pairs = [(a, b) for a in range(n) for b in range(a + 1, n)]
    for u in star:
        for a, b in pairs:
            for v in ball.chain(u, a, b):
                cert.setdefault(v, ('base chain', u, a, b))
        if rank3:
            for t in range(n):
                labs = tuple(l for l in range(n) if l != t) if n == 4 else None
            import itertools
            for labs in itertools.combinations(range(n), 3):
                for v in ball.chain3(u, labs):
                    cert.setdefault(v, ('base3', u, labs))
    nnc = {}

    def nn(u, a, b):
        if (u, a, b) not in nnc:
            w, B, C, G = ball.rep[u]
            r = NN(B, list(reversed(w)), i0, a, b)[0]
            nnc[(u, a, b)] = (True if (r is None and optimistic) else r)
        return nnc[(u, a, b)]
    changed, rounds = True, 0
    while changed:
        changed = False
        rounds += 1
        for u in range(N):
            if u not in cert:
                continue
            for a, b in pairs:
                na, nb_ = ball.adj[u][a], ball.adj[u][b]
                if na is None or nb_ is None or na[0] not in cert or nb_[0] not in cert:
                    continue
                ch = ball.chain(u, a, b)
                if all(v in cert for v in ch):
                    continue
                if nn(u, a, b) is True:
                    for v in ch:
                        if v not in cert:
                            cert[v] = ('move', u, a, b)
                            changed = True
    by = defaultdict(lambda: [0, 0])
    und = defaultdict(list)
    for u in range(N):
        dl = delta.get(u)
        by[(ball.dist[u], dl)][0] += 1
        if u in cert:
            by[(ball.dist[u], dl)][1] += 1
        else:
            und[(ball.dist[u], dl)].append(u)
    # summary by distance from S0
    byd = defaultdict(lambda: [0, 0])
    for (d0, dl), (s, dv) in by.items():
        byd[d0][0] += s
        byd[d0][1] += dv
    nund = sum(len(v) for v in und.values())
    if not quiet:
        print(f'{label}; x = x_{i0}(S0); radius {ball.R}: {N} seeds; rounds {rounds}; rank3 rule {rank3}; optimistic {optimistic}; '
              f'{time.time() - t0:.1f}s', flush=True)
        print('   by distance from S0 (seeds, derived):', {d: tuple(v) for d, v in sorted(byd.items())}, flush=True)
        if nund:
            ks = sorted(und, key=lambda t: (t[0], t[1] if t[1] is not None else 99))
            ex_ = [(ball.rep[u][0], k[1]) for k in ks for u in und[k]][:show]
            print(f'   underived: {nund}; first examples (word S0->T, distance to star(x)):', ex_, flush=True)
    return cert, und, delta


def derive_cert(ball, cert, u, depth=0, seen=None):
    seen = set() if seen is None else seen
    if u in seen:
        return
    seen.add(u)
    c = cert[u]
    print('   ' * depth + f'{ball.rep[u][0]}: {c[0]}' + (f' from {ball.rep[c[1]][0]} labels {c[2:]}' if len(c) > 1 else ''))
    if c[0] == 'move':
        W, a, b = c[1], c[2], c[3]
        for v in (W, ball.adj[W][a][0], ball.adj[W][b][0]):
            derive_cert(ball, cert, v, depth + 1, seen)


if __name__ == '__main__':
    args = [s for s in sys.argv[1:] if not s.startswith('--')]
    rank3 = '--rank3' in sys.argv
    R = int(args[0]) if args else 6
    names = args[1:] or list(CLASSES)
    for nm in names:
        for k in [k for k in CLASSES if k.startswith(nm)]:
            B, d = CLASSES[k]
            assert skew_ok(B, d)
            t0 = time.time()
            ball = Ball(B, R)
            print(f'== {k}: ball of radius {R} built, {len(ball.rep)} seeds, {time.time() - t0:.1f}s', flush=True)
            for i0 in range(len(B)):
                analyse(ball, i0, k, rank3)
