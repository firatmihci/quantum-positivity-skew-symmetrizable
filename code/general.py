"""Checks for general.md: incomparable widths in the two-wall product.

Part 1. First-order coefficient P(d,e,K,sigma) and the numerical-semigroup criterion.
Part 2. Exact ray factorization of A_d(Z_a) A_e(Z_b) over Q(v), any widths, and
        reconstruction of the double-string packets predicted in general.md, Theorem 2.
Part 3. Positivity of every ray action F_sigma for sigma in the ray semigroup, and
        explicit negative coefficients at gaps.
All arithmetic is exact (integers, or the Q(v) field in qfrac.py).
"""
import sys
from math import gcd, lcm
from itertools import product
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import atoms  # integral adjoint action of allowed factors, from prime.md
from qfrac import Q

ONE = Q.const(1)
ZERO = Q.const(0)


def vp(n):
    return Q.vpow(n)


# ---------------------------------------------------------------- Part 1

def semigroup(gens, upto):
    S = {0}
    for n in range(1, upto + 1):
        if any(n - g in S for g in gens if g <= n):
            S.add(n)
    return S


def lpoly_q(n, x):
    """(v^{nx}-v^{-nx}) as dict."""
    if n == 0:
        return {}
    return {n * x: 1, -n * x: -1}


def mul(f, g):
    h = {}
    for i, a in f.items():
        for j, b in g.items():
            h[i + j] = h.get(i + j, 0) + a * b
    return {k: c for k, c in h.items() if c}


def exact_div(f, g):
    """Divide Laurent polynomials exactly; return None if g does not divide f."""
    if not f:
        return {}
    f = dict(f)
    q = {}
    gm, gl = max(g), min(g)
    lo = min(f) - gl
    while f:
        s = max(f) - gm
        if s < lo:
            return None
        c = f[max(f)]
        if c % g[gm]:
            return None
        q[s] = c // g[gm]
        for j, b in g.items():
            f[j + s] = f.get(j + s, 0) - q[s] * b
            if not f[j + s]:
                del f[j + s]
    return q


def P(d, e, K, s):
    num = mul(lpoly_q(1, K), lpoly_q(1, s))
    den = mul(lpoly_q(1, d), lpoly_q(1, e))
    return exact_div(num, den)


def part1():
    cases = laurentfail = 0
    neg_examples = []
    for d, e in product(range(1, 13), repeat=2):
        g = gcd(d, e)
        X, Y = d // g, e // g
        L = lcm(d, e)
        S = semigroup([X, Y], 80)
        for kk in (1, 2, 3):
            K = kk * L
            for s in range(1, 61):
                if s % g:
                    continue
                p = P(d, e, K, s)
                cases += 1
                if p is None:
                    laurentfail += 1
                    continue
                pos = min(p.values()) >= 0
                assert pos == ((s // g) in S), (d, e, K, s, p)
                if not pos and len(neg_examples) < 4 and kk == 1:
                    neg_examples.append((d, e, K, s, min(p.values())))
    assert laurentfail == 0
    print('Part 1: P(d,e,K,sigma) Laurent and positive iff sigma/g in <d/g,e/g>:',
          cases, 'cases, d,e<=12, K in lcm*{1,2,3}, 0<sigma<=60')
    print('  sample negative cases (d,e,K,sigma,min coeff):', neg_examples)


def part1_adjoint():
    """P agrees with the (1,1) coefficient computed by the integral adjoint code."""
    n = 0
    for d, e in [(2, 3), (3, 2), (2, 5), (4, 6), (6, 4), (3, 4), (1, 2), (2, 2), (6, 10)]:
        L = lcm(d, e)
        for kk in (1, 2):
            K = kk * L
            for s1, s2 in product(range(-3, 4), repeat=2):
                X, Y = d * s1, e * s2
                left = [(1, 0, d, 1, {0: 1}), (0, 1, e, 1, {0: 1})]
                right = left[::-1]
                ex = atoms.action(left, X, Y, K, 2).get((1, 1), {})
                rt = atoms.action(right, X, Y, K, 2).get((1, 1), {})
                diff = atoms.add(dict(ex), rt, 0, -1)
                s = X + Y
                p = P(d, e, K, abs(s)) if s else {}
                # middle wall acts by M(m) -> sign(s) P(|s|) M(m+a+b) at first order
                want = {k: (1 if s > 0 else -1) * c for k, c in p.items()}
                assert diff == want, (d, e, K, s1, s2, diff, want)
                n += 1
    print('Part 1b: first-order middle coefficient equals sign(sigma)P(d,e,K,|sigma|) '
          'in the integral adjoint computation:', n, 'test exponents')


# ---------------------------------------------------------------- Part 2

class Torus:
    def __init__(self, K, H):
        self.K, self.H = K, H

    def mul(self, x, y):
        out = {}
        K, H = self.K, self.H
        for p, a in x.items():
            for q, b in y.items():
                r = (p[0] + q[0], p[1] + q[1])
                if r[0] + r[1] > H:
                    continue
                c = a * b * vp(K * (p[0] * q[1] - p[1] * q[0]))
                out[r] = out.get(r, ZERO) + c
        return {r: c for r, c in out.items() if c}

    def exp(self, X):
        out = {(0, 0): ONE}
        term = {(0, 0): ONE}
        for n in range(1, self.H + 1):
            term = self.mul(term, X)
            term = {r: c / n for r, c in term.items()}
            if not term:
                break
            for r, c in term.items():
                out[r] = out.get(r, ZERO) + c
        return {r: c for r, c in out.items() if c}


def dilog_log(u, w, eps, H):
    out = {}
    l = 1
    while l * (u[0] + u[1]) <= H:
        sign = (-1)**((l - 1) * eps)
        out[(l * u[0], l * u[1])] = Q.const(sign) / (Q.const(l) * (vp(w * l) - vp(-w * l)))
        l += 1
    return out


def factor(d, e, K, ea, eb, H):
    T = Torus(K, H)
    g = T.mul(T.exp(dilog_log((1, 0), d, ea, H)), T.exp(dilog_log((0, 1), e, eb, H)))
    rays = {}  # primitive -> {k: coeff}

    def key(u0):
        return u0[0] / (u0[0] + u0[1])

    for h in range(1, H + 1):
        inv = {(0, 0): ONE}
        for u0 in sorted(rays, key=key, reverse=True):
            X = {(k * u0[0], k * u0[1]): -c for k, c in rays[u0].items()}
            inv = T.mul(inv, T.exp(X))
        Y = T.mul(inv, g)
        for r, c in Y.items():
            if r == (0, 0):
                continue
            if r[0] + r[1] < h:
                assert not c, (r, c)
            if r[0] + r[1] == h and c:
                k = gcd(*r)
                u0 = (r[0] // k, r[1] // k)
                rays.setdefault(u0, {})
                rays[u0][k] = rays[u0].get(k, ZERO) + c
    return rays


def string(n, x):
    """[n]_{v^x} as a field element."""
    return sum((vp(x * (2 * i + 1 - n)) for i in range(n)), ZERO)


def part2(d, e, kk, ea, eb, H, log):
    L = lcm(d, e)
    K = kk * L
    r, s = L // d, L // e
    rays = factor(d, e, K, ea, eb, H)
    packets = {}
    for u0, ks in rays.items():
        if u0 in ((1, 0), (0, 1)):
            continue
        for k in sorted(ks):
            a, b = k * u0[0], k * u0[1]
            x = d * gcd(r, a)
            y = e * gcd(s, b)
            c = ks[k]
            # subtract Adams powers of lower packets on the same ray
            for j in range(1, k):
                if k % j:
                    continue
                l = k // j
                Pj, xj, yj, ej = packets[(j * u0[0], j * u0[1])]
                sign = (-1)**((l - 1) * ej)
                c -= Q.const(sign) * Pj.adams(l) * string(L // xj, l * xj) * \
                    string(L // yj, l * yj) / (Q.const(l) * (vp(L * l) - vp(-L * l)))
            Pu = c * (vp(L) - vp(-L)) / (string(L // x, x) * string(L // y, y))
            lp = Pu.laurent()
            assert lp is not None, ('not Laurent', d, e, kk, ea, eb, a, b)
            assert min(lp.values(), default=0) >= 0, ('negative packet', d, e, kk, a, b, lp)
            assert lp == {-i: c2 for i, c2 in lp.items()}, ('not bar invariant', lp)
            eps = (kk * a * b + a * ea + b * eb) % 2
            packets[(a, b)] = (Pu, x, y, eps)
    return rays, packets


# ---------------------------------------------------------------- Part 3

def ray_action(ks, sigma, H, u0):
    """Normalized F_sigma(z) = exp(sum_k L_k (v^{k sigma}-v^{-k sigma}) z^k), truncated."""
    kmax = H // (u0[0] + u0[1])
    lg = [ZERO] * (kmax + 1)
    for k, c in ks.items():
        if k <= kmax:
            lg[k] = c * (vp(k * sigma) - vp(-k * sigma))
    # exp of a power series with zero constant term
    out = [ONE] + [ZERO] * kmax
    for n in range(1, kmax + 1):
        # n a_n = sum_{k=1}^n k lg_k a_{n-k}
        acc = ZERO
        for k in range(1, n + 1):
            acc += Q.const(k) * lg[k] * out[n - k]
        out[n] = acc / Q.const(n)
    return out[1:]


def part3(d, e, rays, H, smax):
    checked = negs = 0
    witness = None
    for u0, ks in rays.items():
        if u0 in ((1, 0), (0, 1)):
            continue
        a0, b0 = u0
        gens = [a0 * d, b0 * e]
        lat = gcd(*gens)
        S = semigroup(gens, smax)
        for sigma in range(lat, smax + 1, lat):
            co = ray_action(ks, sigma, H, u0)
            lps = [c.laurent() for c in co]
            assert all(lp is not None for lp in lps), ('not Laurent', u0, sigma)
            pos = all(min(lp.values(), default=0) >= 0 for lp in lps)
            if sigma in S:
                assert pos, ('negative inside semigroup', d, e, u0, sigma)
                checked += 1
            elif not pos:
                negs += 1
                if witness is None:
                    k = next(i for i, lp in enumerate(lps) if min(lp.values(), default=0) < 0)
                    witness = (u0, sigma, k + 1, dict(sorted(lps[k].items())))
    return checked, negs, witness


if __name__ == '__main__':
    assert __debug__
    part1()
    part1_adjoint()
    H = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    cases = [(2, 3), (3, 2), (2, 5), (4, 6), (3, 4), (6, 10), (6, 15), (4, 10), (1, 6), (2, 4), (6, 1), (5, 3)]
    tot_rays = tot_pk = tot_chk = tot_neg = 0
    for d, e in cases:
        for kk, ea, eb in product((1, 2), (0, 1), (0, 1)):
            if kk == 2 and (ea, eb) != (1, 1):
                continue
            rays, packets = part2(d, e, kk, ea, eb, H, None)
            chk, neg, wit = part3(d, e, rays, H, 40)
            tot_rays += len(rays) - 2
            tot_pk += len(packets)
            tot_chk += chk
            tot_neg += neg
            if (ea, eb) == (1, 1) and kk == 1:
                print(f'widths {d},{e} K={kk*lcm(d,e)}: rays {len(rays)-2}, packets {len(packets)}, '
                      f'semigroup sigmas positive {chk}, gap sigmas with a negative coefficient {neg}; '
                      f'first gap witness {wit}', flush=True)
    print(f'Part 2/3 through height {H}: {tot_rays} interior rays, {tot_pk} packets reconstructed as '
          f'bar-invariant positive double strings; {tot_chk} (ray, sigma) pairs in the ray semigroup '
          f'all positive; {tot_neg} gap pairs with a negative coefficient.')
