"""Round three: d-vectors (denominators) of the quantum imaginary element G (type (2,3), r3imag.py) in the
chain seeds t_k, and positivity, to compare with the Lee-Li-Rupel-Zelevinsky nonpositive greedy element
X[3,4] of type (2,3)."""
import sys
from qr2 import compatible_lambda
from r3q import QTorus, run, based_monomial, seed_after
from r3qspan import chain_word
B = [[0, -2], [3, 0]]
D = [3, 2]
L, N = compatible_lambda([r[:] for r in B], D)
T = QTorus(L)
G = {}
for h in [(1, -1), (-1, -1), (-1, 2)]:
    G = T.add(G, {h: {0: 1}})
Nn = T.mul(G, {(1, 1): {0: 1}})
Kmax = int(sys.argv[1]) if len(sys.argv) > 1 else 5
for k in sorted(range(-Kmax, Kmax + 1), key=abs):
    cw = chain_word(0, 1, k)
    Bk, Lk = seed_after(B, L, cw)
    XW, _, LWk = run(Bk, Lk, list(reversed(cw)))
    Tk = QTorus(Lk)
    Nk = {}
    for h, c in Nn.items():
        Nk = Tk.add(Nk, Tk.mul({(0, 0): c}, based_monomial(Tk, XW, LWk, h)))
    Yk = based_monomial(Tk, XW, LWk, (1, 1))
    Gk = QTorus([[-x for x in r] for r in Lk]).ldiv(Yk, Nk)
    d = tuple(max(0, -min(h[i] for h in Gk)) for i in range(2))
    neg = [(h, c) for h, c in Gk.items() if any(v < 0 for v in c.values())]
    print(f'k={k:+d}: B_t = {Bk}, d-vector of G in t_k = {d}, |G| = {len(Gk)}, positive: {not neg}', flush=True)
