"""Exact check, in rank two with principal coefficients, that theta functions computed by broken lines
satisfy the quantum cluster relations of Berenstein and Zelevinsky, and of the slab bound of the paper.

For a skew-symmetrizable B with symmetrizer D and Lambda = [[0,-D],[D,-DB]]:
  1. build the consistent quantum scattering diagram by ordered factorization, in exact rational
     arithmetic at a fixed rational value of v;
  2. check the slab bound on every ray;
  3. compute the theta functions of the labels of cluster variables by tracing broken lines backwards;
  4. check the quasi-commutation and exchange relations along 1,2,1,2,..., modulo charge height > H;
  5. negative control: with swapped widths the relations must fail.
"""
from fractions import Fraction as Fr
from math import gcd
import itertools, sys

def run(B, D, V, H, nsteps, widths=None, Q=(Fr(7316, 10000), Fr(2189, 10000)), verbose=True):
    widths = widths or D
    b12, b21 = B[0][1], B[1][0]
    assert D[0]*b12 == -D[1]*b21
    n = 2
    # extended exchange matrix p = [B; I] (4x2), Lambda (4x4)
    P = [[B[0][0], B[0][1]], [B[1][0], B[1][1]], [1, 0], [0, 1]]
    DB = [[D[i]*B[i][j] for j in range(2)] for i in range(2)]
    Lam = [[0, 0, -D[0], 0], [0, 0, 0, -D[1]], [D[0], 0, -DB[0][0], -DB[0][1]], [0, D[1], -DB[1][0], -DB[1][1]]]
    # compatibility check
    for i in range(2):
        for j in range(4):
            s = sum(P[r][i]*Lam[r][j] for r in range(4))
            assert s == (D[i] if j == i else 0), (i, j, s)
    def lam(x, y):
        return sum(x[i]*Lam[i][j]*y[j] for i in range(4) for j in range(4))
    def pa(a):
        return tuple(sum(P[r][i]*a[i] for i in range(2)) for r in range(4))
    def addv(x, y): return tuple(i+j for i, j in zip(x, y))
    def subv(x, y): return tuple(i-j for i, j in zip(x, y))
    def scal(c, x): return tuple(c*i for i in x)
    def vp(e):
        return V**e if e >= 0 else Fr(1)/V**(-e)
    def height(x):  # frozen degree
        return x[2]+x[3]
    def mul(A, Bm):
        out = {}
        for x, c in A.items():
            for y, d in Bm.items():
                z = addv(x, y)
                if height(z) > H: continue
                out[z] = out.get(z, 0) + c*d*vp(lam(x, y))
        return {k: c for k, c in out.items() if c != 0}
    # charge-graded elements stored as torus elements with exponents p a
    def psi(d, a):  # Psi_d(X^{pa}) as series
        # log = sum_l (-1)^{l-1} Z^l/(l(v^{dl}-v^{-dl})); Z^l = X^{l pa}; exp in commutative variable
        L = H  # max power
        logc = [Fr(0)]*(L+1)
        for l in range(1, L+1):
            logc[l] = Fr((-1)**(l-1), l) / (vp(d*l) - vp(-d*l))
        ex = [Fr(0)]*(L+1); ex[0] = Fr(1)
        # exp via ex' = log' ex
        for k in range(1, L+1):
            ex[k] = sum(l*logc[l]*ex[k-l] for l in range(1, k+1)) / k
        out = {}
        for l in range(L+1):
            x = pa((l*a[0], l*a[1]))
            if height(x) <= H and ex[l] != 0:
                out[x] = ex[l]
        return out
    def inv(A):
        # A = 1 + N
        Nn = {k: c for k, c in A.items() if k != (0, 0, 0, 0)}
        assert A.get((0, 0, 0, 0)) == 1
        out = {(0, 0, 0, 0): Fr(1)}; term = {(0, 0, 0, 0): Fr(1)}
        negN = {k: -c for k, c in Nn.items()}
        for _ in range(H):
            term = mul(term, negN)
            if not term: break
            for k, c in term.items(): out[k] = out.get(k, 0) + c
        return {k: c for k, c in out.items() if c != 0}
    f1 = psi(widths[0], (1, 0)); f2 = psi(widths[1], (0, 1))
    G = mul(mul(mul(inv(f2), f1), f2), inv(f1))
    # charge of exponent p a: frozen part is a
    def charge(x): return (x[2], x[3])
    def prim(a):
        g = gcd(a[0], a[1]); return (a[0]//g, a[1]//g)
    rays = {}  # primitive -> element
    def product_rays():
        keys = sorted(rays, key=lambda r: Fr(r[1], r[0]) if r[0] else Fr(10**9), reverse=True)
        out = {(0, 0, 0, 0): Fr(1)}
        for r in keys:
            out = mul(out, rays[r])
        return out
    for h in range(1, H+1):
        Pr = product_rays()
        for x in set(G) | set(Pr):
            a = charge(x)
            if a[0]+a[1] != h: continue
            dlt = G.get(x, 0) - Pr.get(x, 0)
            if dlt != 0:
                r = prim(a)
                rays.setdefault(r, {(0, 0, 0, 0): Fr(1)})
                rays[r][x] = rays[r].get(x, 0) + dlt
    Pr = product_rays()
    assert all(G.get(x, 0) == Pr.get(x, 0) for x in set(G) | set(Pr)), "factorization failed"
    # slab bound
    bound_ok = True; nray_terms = 0
    for r, el in rays.items():
        for x, c in el.items():
            a = charge(x)
            if a == (0, 0): continue
            nray_terms += 1
            if not (a[1] <= max(-b21, 0)*a[0] and a[0] <= max(b12, 0)*a[1]):
                bound_ok = False
                if verbose: print("  slab bound violated at charge", a)
    if any(r[0] == 0 or r[1] == 0 for r in rays):
        bound_ok = False
        if verbose: print("  ray on an axis?", [r for r in rays if r[0] == 0 or r[1] == 0])
    # walls for broken lines: (kind, data, primitive charge, element)
    walls = [("line", 0, (1, 0), f1), ("line", 1, (0, 1), f2)]
    for r, el in rays.items():
        w = (-(B[0][0]*r[0]+B[0][1]*r[1]), -(B[1][0]*r[0]+B[1][1]*r[1]))  # mutable proj of -p r
        walls.append(("ray", w, r, el))
    def nu(a, x): return D[0]*a[0]*x[0] + D[1]*a[1]*x[1]
    def ad_coeff(el, a0, xprime, nmult, sign):
        # coefficient of X^{x' + nmult p a0} in Ad_{el^sign}(X^{x'})
        g = el if sign > 0 else inv(el)
        gi = inv(g)
        nuv = nu(a0, xprime)
        def c_of(E, j):
            return E.get(pa((j*a0[0], j*a0[1])), 0)
        return sum(c_of(g, j)*c_of(gi, nmult-j)*vp((2*j-nmult)*nuv) for j in range(nmult+1)) * 1
        # derivation: g X^x = sum c_j v^{j nu} X^{x+j pa}; X^{x+j pa} X^{l pa} = v^{-l nu} X^{..}
    # note: the formula above gives v^{(j-l) nu} with l = nmult-j, i.e. v^{(2j-nmult) nu}
    def hit(Pt, x, wall):
        xm = (x[0], x[1])
        kind = wall[0]
        if kind == "line":
            i = wall[1]
            if xm[i] == 0: return None
            t = -Pt[i]/xm[i]
            if t <= 0: return None
            return t
        w = wall[1]
        det = xm[0]*(-w[1]) - (-w[0])*xm[1]  # solve Pt + t xm = s w
        if det == 0: return None
        rx, ry = -Pt[0], -Pt[1]
        t = (rx*(-w[1]) - (-w[0])*ry)/det
        s = (xm[0]*ry - xm[1]*rx)/det
        if t <= 0 or s <= 0: return None
        return t
    def theta(m):
        res = {}
        def dfs(Pt, x, rem, coef, skip):
            if rem == (0, 0):
                res[xfinal[0]] = res.get(xfinal[0], 0) + coef; return
            best = None
            for idx, wl in enumerate(walls):
                if idx == skip: continue
                t = hit(Pt, x, wl)
                if t is not None and (best is None or t < best[0]):
                    best = (t, idx)
            if best is None: return  # reaches infinity with wrong exponent
            t, idx = best
            wl = walls[idx]
            Pn = (Pt[0]+t*x[0], Pt[1]+t*x[1])
            # straight
            dfs(Pn, x, rem, coef, idx)
            a0 = wl[2]
            k = 1
            while rem[0]-k*a0[0] >= 0 and rem[1]-k*a0[1] >= 0:
                xp = subv(x, pa((k*a0[0], k*a0[1])))
                nv = nu(a0, xp)
                if nv != 0:
                    c = ad_coeff(wl[3], a0, xp, k, 1 if nv > 0 else -1)
                    if c != 0:
                        dfs(Pn, xp, (rem[0]-k*a0[0], rem[1]-k*a0[1]), coef*c, idx)
                k += 1
        for a1 in range(H+1):
            for a2 in range(H+1-a1):
                x = addv(m, pa((a1, a2)))
                xfinal = [x]
                dfs(Q, x, (a1, a2), Fr(1), -1)
        return {k: c for k, c in res.items() if c != 0}
    # seeds along 1,2,1,2,...
    def matmul(A, Bm): return [[sum(A[i][r]*Bm[r][j] for r in range(len(Bm))) for j in range(len(Bm[0]))] for i in range(len(A))]
    def transpose(A): return [list(r) for r in zip(*A)]
    Bt = [row[:] for row in P]; Lt = [row[:] for row in Lam]
    gv = {0: (1, 0, 0, 0), 1: (0, 1, 0, 0)}  # extended g-vectors of current cluster variables
    th = {0: theta(gv[0]), 1: theta(gv[1])}
    frozen = {2: {(0, 0, 1, 0): Fr(1)}, 3: {(0, 0, 0, 1): Fr(1)}}
    ok_all = True; checks = 0
    def elem(i): return th[i] if i < 2 else frozen[i]
    def power(A, e):
        out = {(0, 0, 0, 0): Fr(1)}
        for _ in range(e): out = mul(out, A)
        return out
    def Mt(b):  # normalized monomial in seed t, b >= 0
        e = sum(b[i]*b[j]*Lt[i][j] for i in range(4) for j in range(i+1, 4))
        out = {(0, 0, 0, 0): vp(-e)}
        for i in range(4):
            out = mul(out, power(elem(i), b[i]))
        return out
    def eq(A, Bm):
        return all(A.get(x, 0) == Bm.get(x, 0) for x in set(A) | set(Bm))
    def scale(A, c): return {k: c*v for k, v in A.items()}
    def addd(A, Bm):
        out = dict(A)
        for k, c in Bm.items(): out[k] = out.get(k, 0)+c
        return {k: c for k, c in out.items() if c != 0}
    # initial check: theta_{e_i} = X^{e_i}
    for i in range(2):
        if th[i] != {gv[i]: Fr(1)}:
            ok_all = False
            if verbose: print("  theta of initial variable is not a monomial", i)
    for step in range(nsteps):
        k = step % 2
        # quasi-commutation
        lhs = mul(th[0], th[1]); rhs = scale(mul(th[1], th[0]), vp(2*Lt[0][1]))
        c1 = eq(lhs, rhs); checks += 1
        col = [Bt[r][k] for r in range(4)]
        bp = tuple(max(c, 0) for c in col); bm = tuple(max(-c, 0) for c in col)
        # g-vector of new variable: G_t(-e_k + b_+/-) with zero frozen part
        Gt = [[gv[0][r], gv[1][r], 1 if r == 2 else 0, 1 if r == 3 else 0] for r in range(4)]
        cands = []
        for bb in (bp, bm):
            vec = list(bb); vec[k] -= 1
            cands.append(tuple(sum(Gt[r][j]*vec[j] for j in range(4)) for r in range(4)))
        newg = [c for c in cands if c[2] == 0 and c[3] == 0]
        assert len(newg) >= 1, cands
        newg = newg[0]
        thn = theta(newg)
        ek = [0]*4; ek[k] = 1
        def lamt(x, y): return sum(x[i]*Lt[i][j]*y[j] for i in range(4) for j in range(4))
        rhs2 = addd(scale(Mt(bp), vp(lamt(bp, ek))), scale(Mt(bm), vp(lamt(bm, ek))))
        lhs2 = mul(thn, th[k])
        c2 = eq(lhs2, rhs2); checks += 1
        if verbose:
            print(f"  step {step+1}: mutate at {k+1}, new g = {newg[:2]}, terms {len(thn)}, quasi-comm {c1}, exchange {c2}")
        ok_all &= c1 and c2
        # mutate seed data (BZ): E with k-th column -e_k + [-b_k]_+, F
        E = [[1 if i == j else 0 for j in range(4)] for i in range(4)]
        for i in range(4): E[i][k] = (max(-Bt[i][k], 0) if i != k else -1)
        F = [[1 if i == j else 0 for j in range(2)] for i in range(2)]
        for j in range(2): F[k][j] = (max(Bt[k][j], 0) if j != k else -1)
        Bt = matmul(matmul(E, Bt), F)
        Lt = matmul(matmul(transpose(E), Lt), E)
        gv[k] = newg; th[k] = thn
    return ok_all, bound_ok, len(rays), nray_terms, checks

if __name__ == "__main__":
    cases = [
        ("B2  D=(1,2)", [[0, 2], [-1, 0]], (1, 2), 8, 7),
        ("G2  D=(1,3)", [[0, 3], [-1, 0]], (1, 3), 8, 9),
        ("wild bc=8 D=(1,2)", [[0, 4], [-2, 0]], (1, 2), 9, 4),
    ]
    summary = []
    for V in (Fr(2), Fr(3, 2)):
        for name, B, D, H, ns in cases:
            print(f"{name}, v={V}, H={H}")
            ok, bnd, nr, nt, nc = run(B, D, V, H, ns)
            print(f"  -> identities OK: {ok}; slab bound OK: {bnd}; rays {nr}, ray terms {nt}, checks {nc}")
            summary.append((name, str(V), ok, bnd))
    print("negative control (widths swapped in the initial walls), B2, v=2:")
    ok, bnd, nr, nt, nc = run([[0, 2], [-1, 0]], (1, 2), Fr(2), 7, 4, widths=(2, 1))
    print(f"  -> identities OK: {ok} (expected False)")
    summary.append(("negative control", "2", ok, bnd))
    print("SUMMARY", summary)
