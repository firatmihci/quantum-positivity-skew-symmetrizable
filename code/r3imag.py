"""Round three: is the quantum imaginary element G = M(1,-1) + M(-1,-1) + M(-1,2) of the rank-two
pattern with B = [[0,-2],[3,0]], D = (3,2) (the element found in the rank-five chain decomposition,
r3rank5q.py) positive in every seed of the chain?  Coefficient-free (B invertible), exact.
G is expanded in t_k as N * Y^{-1} with N = G*M(1,1) (a polynomial in the cluster of W) and
Y = M(1,1), by exact right division."""
import sys
from qr2 import compatible_lambda, mutate_B, mutate_L
from r3q import QTorus, run, based_monomial, positive, seed_after
from r3qspan import chain_word

B = [[0, -2], [3, 0]]
D = [3, 2]
L, N = compatible_lambda([r[:] for r in B], D)
print('Lambda', L, 'scale', N)
T = QTorus(L)
G = {}
for h in [(1, -1), (-1, -1), (-1, 2)]:
    G = T.add(G, {h: {0: 1}})
# bar-invariant normalisation: based monomials are bar-invariant, so G is bar-invariant.
Y = {(1, 1): {0: 1}}
Nn = T.mul(G, Y)
print('N = G*M(1,1) =', Nn)
Kmax = int(sys.argv[1]) if len(sys.argv) > 1 else 6
for k in sorted(range(-Kmax, Kmax + 1), key=abs):
    cw = chain_word(0, 1, k)
    Bk, Lk = seed_after(B, L, cw)
    # cluster of W expanded in t_k: run from t_k back to W
    XW, _, LWk = run(Bk, Lk, list(reversed(cw)))
    Tk = QTorus(Lk)
    Nk = {}
    for h, c in Nn.items():
        Nk = Tk.add(Nk, Tk.mul({(0, 0): c}, based_monomial(Tk, XW, LWk, h)))
    Yk = based_monomial(Tk, XW, LWk, (1, 1))
    Top = QTorus([[-x for x in r] for r in Lk])
    Gk = Top.ldiv(Yk, Nk)          # Gk * Yk = Nk in the original torus
    chk = Tk.add(Tk.mul(Gk, Yk), {h: {e: -v for e, v in c.items()} for h, c in Nk.items()})
    assert not chk
    neg = [(h, c) for h, c in Gk.items() if any(v < 0 for v in c.values())]
    print(f'k={k:+d}: |G| = {len(Gk)}, positive: {not neg}', ('NEG ' + str(neg[:4])) if neg else '', flush=True)
