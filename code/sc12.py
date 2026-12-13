"""Round two: fast exact test of (SC*) per pair (x, T), classical, coefficient free.

New in round two (general2.md, Lemma A): for a seed W and directions a != b,
    SC_a in W[a]  <=>  SC_b in W[b]  <=>  NN(W; a, b):
    "no monomial of x in W has h_a < 0 and h_b < 0".
So the inductive step of Tang's scheme at (W, a, b) is decided by the expansion of x in W alone.

Method (all exact):
  * cluster variables are identified by their g-vectors with respect to the base seed T
    (Fomin-Zelevinsky IV, Prop. 6.6 with the C-matrix recursion), so no big Laurent
    polynomials are needed for the distance function;
  * NN(W; a, b) is decided on the projection of supp_W(x) to the (a, b) exponents, with all
    other cluster variables of W set to 1.  By classical positivity (Lee-Schiffler /
    Gross-Hacking-Keel-Kontsevich) no cancellation occurs, so the projected support is exact.
    Step 1: tropical certificates (max-plus evaluation, lexicographic weights) decide most cases.
    Step 2: otherwise a Kronecker substitution x_a = 2^K, x_b = 2^(K*M) with rigorous bounds
            (coefficient sum from the evaluation at 1, exponent ranges from tropical evaluation)
            and exact dyadic arithmetic; the decoded digits are checked against the sum at 1.

Words u are read T -> S0 (as in sc5/sc6).  x = new variable at the end of u.
"""
import sys, time
from collections import defaultdict
from itertools import product


def mutate_matrix(B, k):
    n = len(B)
    return [[-B[i][j] if i == k or j == k else
             B[i][j] + max(B[i][k], 0) * max(B[k][j], 0) - max(-B[i][k], 0) * max(-B[k][j], 0)
             for j in range(n)] for i in range(n)]


def seedmat(B, word):
    for k in word:
        B = mutate_matrix(B, k)
    return B


# ---------------------------------------------------------------- g-vectors
def gvec_words(B0, Lmax):
    """All reduced words from the base seed up to length Lmax with the g-vector of the new variable.
    Returns dict word -> g-vector (tuple) of the last mutated variable, and first-appearance depth."""
    n = len(B0)
    I = [[int(i == j) for j in range(n)] for i in range(n)]
    # state: B, C (columns c_j), G (columns g_j) stored as row-major matrices
    start = (B0, I, I)
    out = {}
    dist = {}
    for j in range(n):
        dist[tuple(I[i][j] for i in range(n))] = 0
    frontier = [((), start)]
    for depth in range(1, Lmax + 1):
        nf = []
        for w, (B, C, G) in frontier:
            for k in range(n):
                if w and w[-1] == k:
                    continue
                # new g-vector (FZ IV (6.13)):  g'_k = -g_k + sum_i [b_ik]_+ g_i - sum_j [c_jk]_+ b0_j
                gk = [-G[r][k] + sum(max(B[i][k], 0) * G[r][i] for i in range(n))
                      - sum(max(C[j][k], 0) * B0[r][j] for j in range(n)) for r in range(n)]
                G2 = [row[:] for row in G]
                for r in range(n):
                    G2[r][k] = gk[r]
                # C-matrix mutation
                C2 = [[-C[i][j] if j == k else
                       C[i][j] + max(C[i][k], 0) * max(B[k][j], 0) - max(-C[i][k], 0) * max(-B[k][j], 0)
                       for j in range(n)] for i in range(n)]
                B2 = mutate_matrix(B, k)
                w2 = w + (k,)
                g = tuple(gk)
                out[w2] = g
                dist.setdefault(g, depth)
                nf.append((w2, (B2, C2, G2)))
        frontier = nf
    return out, dist


# ---------------------------------------------------------------- generic path evaluation
def run_generic(B, path, X, mul, add, div, pw, one):
    n = len(B)
    X = list(X)
    for k in path:
        p, m = one, one
        for i in range(n):
            if B[i][k] > 0:
                p = mul(p, pw(X[i], B[i][k]))
            elif B[i][k] < 0:
                m = mul(m, pw(X[i], -B[i][k]))
        X[k] = div(add(p, m), X[k])
        B = mutate_matrix(B, k)
    return X


def trop_eval(B, path, w, last):
    """max over supp of <w, h>; w is a list of numbers or of equal-length tuples (lexicographic)."""
    if isinstance(w[0], tuple):
        z = tuple(0 for _ in w[0])
        mul = lambda x, y: tuple(a + b for a, b in zip(x, y))
        div = lambda x, y: tuple(a - b for a, b in zip(x, y))
        pw = lambda x, e: tuple(a * e for a in x)
    else:
        z = 0
        mul = lambda x, y: x + y
        div = lambda x, y: x - y
        pw = lambda x, e: x * e
    X = run_generic(B, path, w, mul, max, div, pw, z)
    return X[last]


def ones_eval(B, path, last):
    n = len(B)

    def div(x, y):
        q, r = divmod(x, y)
        assert r == 0
        return q
    X = run_generic(B, path, [1] * n, lambda x, y: x * y, lambda x, y: x + y, div, pow, 1)
    return X[last]


class Dy:
    """dyadic rational m * 2^e, exact."""
    __slots__ = ('m', 'e')

    def __init__(self, m, e=0):
        self.m, self.e = m, e


def dy_mul(x, y):
    return Dy(x.m * y.m, x.e + y.e)


def dy_add(x, y):
    if x.e <= y.e:
        return Dy(x.m + (y.m << (y.e - x.e)), x.e)
    return Dy((x.m << (x.e - y.e)) + y.m, y.e)


def dy_div(x, y):
    m, e = y.m, y.e
    tz = (m & -m).bit_length() - 1
    m >>= tz
    e += tz
    q, r = divmod(x.m, m)
    assert r == 0, 'non-dyadic quotient'
    return Dy(q, x.e - e)


def dy_pow(x, k):
    return Dy(x.m ** k, x.e * k)


BITCAP = 3 * 10 ** 8
stats = defaultdict(int)


def proj_support(BW, path, last, a, b):
    """Exact projected support {(h_a, h_b): coefficient} of x in W with the other variables = 1."""
    n = len(BW)
    ea = [int(i == a) for i in range(n)]
    eb = [int(i == b) for i in range(n)]
    amax = trop_eval(BW, path, ea, last)
    amin = -trop_eval(BW, path, [-t for t in ea], last)
    bmax = trop_eval(BW, path, eb, last)
    bmin = -trop_eval(BW, path, [-t for t in eb], last)
    C = ones_eval(BW, path, last)
    K = C.bit_length() + 1
    M = amax - amin + 2
    bits = K * M * (bmax - bmin + 2)
    if bits > BITCAP:
        return None
    X = [Dy(1, 0)] * n
    X[a] = Dy(1, K)
    X[b] = Dy(1, K * M)
    X = run_generic(BW, path, X, dy_mul, dy_add, dy_div, dy_pow, Dy(1, 0))
    v = X[last]
    shift = v.e - K * (amin + M * bmin)
    assert shift >= 0
    N = v.m << shift
    supp = {}
    mask = (1 << K) - 1
    idx = 0
    tot = 0
    while N:
        c = N & mask
        if c:
            i, j = idx % M, idx // M
            supp[(i + amin, j + bmin)] = c
            tot += c
        N >>= K
        idx += 1
    assert tot == C, 'decoding check failed'
    assert all(amin <= i <= amax and bmin <= j <= bmax for i, j in supp)
    return supp


LEX = [(1, 1), (1, 2), (2, 1), (1, 3), (3, 1), (2, 3), (3, 2), (1, 4), (4, 1), (1, 6), (6, 1), (3, 4), (4, 3)]


def NN(BW, path, last, a, b):
    """True iff x has no monomial in W with h_a < 0 and h_b < 0.  Returns (bool or None, method)."""
    n = len(BW)
    # d-vector shortcut
    da = trop_eval(BW, path, [-int(i == a) for i in range(n)], last)
    db = trop_eval(BW, path, [-int(i == b) for i in range(n)], last)
    if da <= 0 or db <= 0:
        stats['trivial'] += 1
        return True, 'd'
    for al, be in LEX:
        # primary weight -(al h_a + be h_b), ties broken by -h_a then by +h_a: two lexicographic runs
        for s in (1, -1):
            w = [(0, 0)] * n
            w[a] = (-al, -s)
            w[b] = (-be, 0)
            val, t = trop_eval(BW, path, w, last)
            if val < al + be:
                stats['tropical true'] += 1
                return True, 'trop'
            ha = -s * t                      # the extreme vertex has h_a = ha, al*ha + be*hb = -val
            num = -val - al * ha
            assert num % be == 0
            hb = num // be
            if ha < 0 and hb < 0:
                stats['tropical false'] += 1
                return False, 'vertex'
    supp = proj_support(BW, path, last, a, b)
    if supp is None:
        stats['skipped (size)'] += 1
        return None, 'skip'
    stats['exact'] += 1
    return (not any(i < 0 and j < 0 for i, j in supp)), 'exact'


# ---------------------------------------------------------------- (SC*) per pair
def test(B, Lmax, label, verbose=True):
    t0 = time.time()
    n = len(B)
    gw, dist = gvec_words(B, Lmax)
    groups = defaultdict(list)
    for u, g in gw.items():
        N = len(u)
        if N < 3 or len(set(u)) < 3:
            continue
        if dist[g] < N:
            continue
        groups[g].append(u)
    blocked, partial, unknown = [], 0, 0
    nwords = nfail = 0
    fail_info = []
    for g, us in groups.items():
        res = []
        for u in us:
            N = len(u)
            pair = {u[0], u[1]}
            l = 2
            while l < N and u[l] in pair:
                l += 1
            a = u[l - 1]
            b = (pair - {a}).pop()
            BW = seedmat(B, u[:l])
            ok, how = NN(BW, list(u[l:]), u[-1], a, b)
            res.append(ok)
            nwords += 1
            if ok is False:
                nfail += 1
                c = u[l]
                fail_info.append((list(reversed(u)), l, (BW[a][b], BW[a][c], BW[b][c])))
        if any(r is True for r in res):
            if not all(r is True for r in res):
                partial += 1
        elif any(r is None for r in res):
            unknown += 1
        else:
            blocked.append([list(reversed(u)) for u in us])
    print(f'{label} L<={Lmax}: pairs (x,T) {len(groups)}; geodesic words {nwords}, failing words {nfail}; '
          f'pairs with a failing word but a good one {partial}; undecided pairs (size cap) {unknown}; '
          f'BLOCKED pairs {len(blocked)}; first blocked (S0->T words): {blocked[0] if blocked else None}; '
          f'{time.time() - t0:.1f}s', flush=True)
    if verbose and fail_info:
        print('   failing words (S0->T, l, (b_ab, b_ac, b_bc) at W):', fail_info[:6], flush=True)
    return blocked


def skew_ok(B, d):
    n = len(B)
    return all(d[i] * B[i][j] == -d[j] * B[j][i] for i in range(n) for j in range(n))


CLASSES = {
  # round-one classes (validation: expect 2 rescued pairs and no blocked pair at L<=5 for the 2nd and 3rd)
  'Markov + isolated 3': ([[0, 2, -2, 0], [-2, 0, 2, 0], [2, -2, 0, 0], [0, 0, 0, 0]], [1, 1, 1, 1]),
  'Markov + 3->0': ([[0, 2, -2, -1], [-2, 0, 2, 0], [2, -2, 0, 0], [1, 0, 0, 0]], [1, 1, 1, 1]),
  'Markov + 0->3->1': ([[0, 2, -2, 1], [-2, 0, 2, -1], [2, -2, 0, 0], [-1, 1, 0, 0]], [1, 1, 1, 1]),
  'Markov + 0->3, 1->3': ([[0, 2, -2, 1], [-2, 0, 2, 1], [2, -2, 0, 0], [-1, -1, 0, 0]], [1, 1, 1, 1]),
  'valued 3-cycle d=(1,1,2) + 3->0': ([[0, 2, -2, -1], [-2, 0, 2, 0], [1, -1, 0, 0], [1, 0, 0, 0]], [1, 1, 2, 1]),
  # mutation-cyclic with incomparable widths (sc10)
  'Markov D=2 + vertex D=3, 0->3': ([[0, 2, -2, 3], [-2, 0, 2, 0], [2, -2, 0, 0], [-2, 0, 0, 0]], [2, 2, 2, 3]),
  'Markov D=2 + vertex D=3, 3->0': ([[0, 2, -2, -3], [-2, 0, 2, 0], [2, -2, 0, 0], [2, 0, 0, 0]], [2, 2, 2, 3]),
  'Markov D=3 + vertex D=2, 0->3': ([[0, 2, -2, 2], [-2, 0, 2, 0], [2, -2, 0, 0], [-3, 0, 0, 0]], [3, 3, 3, 2]),
  'Markov D=2 + vertex D=3, 0->3->1': ([[0, 2, -2, 3], [-2, 0, 2, -3], [2, -2, 0, 0], [-2, 2, 0, 0]], [2, 2, 2, 3]),
  # (2,3,6) cyclic core, rank 4 extensions (sc8, unfinished in round one)
  'cyclic D=(2,3,6) rank 3': ([[0, 3, -6], [-2, 0, 4], [2, -2, 0]], [2, 3, 6]),
  'cyclic D=(2,3,6) + 3 (D_3=1), 3->0': ([[0, 3, -6, -1], [-2, 0, 4, 0], [2, -2, 0, 0], [2, 0, 0, 0]], [2, 3, 6, 1]),
  'cyclic D=(2,3,6) + 3 (D_3=3), 1->3': ([[0, 3, -6, 0], [-2, 0, 4, 1], [2, -2, 0, 0], [0, -1, 0, 0]], [2, 3, 6, 3]),
  # D=(2,3,1,1) classes (sc7)
  'cycle D=(2,3,1) + 3, D=(2,3,1,1), 3->2': ([[0, 3, -1, 0], [-2, 0, 1, 0], [2, -3, 0, -1], [0, 0, 1, 0]], [2, 3, 1, 1]),
  'cycle D=(2,3,1) + 3, D=(2,3,1,2), 0->3': ([[0, 3, -1, 1], [-2, 0, 1, 0], [2, -3, 0, 0], [-1, 0, 0, 0]], [2, 3, 1, 2]),
  'cycle D=(2,3,1) + 3, D=(2,3,1,3), 3->1': ([[0, 3, -1, 0], [-2, 0, 1, -1], [2, -3, 0, 0], [0, 1, 0, 0]], [2, 3, 1, 3]),
  # D=(2,3,5,1): 4-cycle 0->1->2->3->0 with pairwise incomparable widths 2,3,5 and a width-1 vertex
  'D=(2,3,5,1) cycle 0->1->2->0 (weights 6,15,10) + 3->0': (
      [[0, 3, -5, -1], [-2, 0, 5, 0], [2, -3, 0, 0], [2, 0, 0, 0]], [2, 3, 5, 1]),
  'D=(2,3,5,1) cycle + 3 joined to 0 and 1': (
      [[0, 3, -5, 1], [-2, 0, 5, -1], [2, -3, 0, 0], [-2, 3, 0, 0]], [2, 3, 5, 1]),
  # skew-symmetric rank 4, mutation-cyclic or surface type
  'dreaded torus (two triangles on a double arrow)': (
      [[0, 2, -1, -1], [-2, 0, 1, 1], [1, -1, 0, 0], [1, -1, 0, 0]], [1, 1, 1, 1]),
  'oriented 4-cycle with all double arrows': (
      [[0, 2, 0, -2], [-2, 0, 2, 0], [0, -2, 0, 2], [2, 0, -2, 0]], [1, 1, 1, 1]),
  'oriented 4-cycle, single arrows (type D4)': (
      [[0, 1, 0, -1], [-1, 0, 1, 0], [0, -1, 0, 1], [1, 0, -1, 0]], [1, 1, 1, 1]),
  'A~3 non-oriented 4-cycle': ([[0, 1, 0, 1], [-1, 0, 1, 0], [0, -1, 0, -1], [-1, 0, 1, 0]], [1, 1, 1, 1]),
  'K4-type: Markov + 3 with double arrows 0=>3=>1': (
      [[0, 2, -2, 2], [-2, 0, 2, -2], [2, -2, 0, 0], [-2, 2, 0, 0]], [1, 1, 1, 1]),
  # rank 5
  'rank 5: Markov + path 0->3->4': (
      [[0, 2, -2, 1, 0], [-2, 0, 2, 0, 0], [2, -2, 0, 0, 0], [-1, 0, 0, 0, 1], [0, 0, 0, -1, 0]], [1] * 5),
  'rank 5: Markov D=2 + 3 (D=3) + 4 (D=1)': (
      [[0, 2, -2, 3, 0], [-2, 0, 2, 0, 0], [2, -2, 0, 0, 0], [-2, 0, 0, 0, 1], [0, 0, 0, -3, 0]], [2, 2, 2, 3, 1]),
}

if __name__ == '__main__':
    Lmax = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    names = sys.argv[2:] or list(CLASSES)
    for nm in names:
        keys = [k for k in CLASSES if k.startswith(nm)] or [nm]
        for k in keys:
            B, d = CLASSES[k]
            assert skew_ok(B, d), k
            stats.clear()
            test(B, Lmax, k)
            print('   decision methods:', dict(stats), flush=True)
