"""Round three: a rank-three imaginary component.  Class 'acyclic core of cycle D=(2,3,1)'
(B = [[0,3,-1],[-2,0,1],[2,-3,0]], mutation-acyclic), x = x_2(S0), W = S0(2,0,1,2), chain {0,1}
(b_01 b_10 = -6 at W, widths 2 and 3).  Exact classical and quantum (principal coefficients)
span decomposition; prints x in W, the chain monomials and the residual; then checks positivity of
quantum x in the chain seeds |k| <= K directly."""
import sys
from r3extra import EXTRA
from r3span import span_test
from r3qspan import qspan, chain_word
from r3q import principal, seed_after, QTorus, run, positive
B, D = EXTRA['acyclic core of cycle D=(2,3,1)']
p, i0, a, b = [2, 0, 1, 2], 2, 0, 1
ok, seeds, res, xW = span_test(B, p, i0, a, b, 5)
print('classical x in W:', sorted(xW.items()))
print('classical residual:', sorted(res.items()))
okq, terms, vert, xs = qspan(B, D, i0, p, a, b, 4)
Bt, L = principal(B, D)
BW, LW = seed_after(Bt, L, p)
TW = QTorus(LW, [0] * 3 + [1] * 3)
y = {}
for c, M, hd in terms.values():
    y = TW.add(y, TW.mul({(0,) * 6: c}, M))
r = TW.add(xs[0][0], {h: {e: -v for e, v in co.items()} for h, co in y.items()})
print('quantum x in W:', sorted(xs[0][0].items()))
print('quantum chain monomials (coefficient, hosts):', [(c, sorted(hd)) for c, M, hd in terms.values()])
print('quantum residual:', sorted(r.items()))
print('B~_W:', BW)
K = int(sys.argv[1]) if len(sys.argv) > 1 else 6
for k in sorted(range(-K, K + 1), key=abs):
    cw = chain_word(a, b, k)
    Bk, Lk = seed_after(BW, LW, cw)
    X, _, _ = run(Bk, Lk, list(reversed(cw)) + list(reversed(p)), weight=[0] * 3 + [1] * 3)
    print(f'  k={k:+d}: |x| = {len(X[i0])}, positive: {positive(X[i0])}', flush=True)
