"""Round three: direct quantum positivity check of x along the rank-five wild chain P_{30}(W)
(W = S0(0,3,4), matrices as in general2.md §3 line 8), where x has the imaginary component
[6]_v * G (r3rank5q.py).  Principal coefficients at S0.  For k = 0, +-1, +-2, ... prints |x_{t_k}|
and whether all coefficients lie in N[v^+-1]."""
import sys, time
from sc15 import CASES, mutate_matrix
from sc12 import CLASSES
from r3q import principal, seed_after, run, positive
from r3qspan import chain_word
lab, BT, w = CASES[-1]
B = BT
for k in reversed(w):
    B = mutate_matrix(B, k)
D = CLASSES[lab][1]
Bt, L = principal(B, D)
p, a, b, i0 = [0, 3, 4], 3, 0, w[0]
BW, LW = seed_after(Bt, L, p)
Kmax = int(sys.argv[1]) if len(sys.argv) > 1 else 5
for K in range(0, Kmax + 1):
    for k in ([K, -K] if K else [0]):
        t0 = time.time()
        cw = chain_word(a, b, k)
        Bk, Lk = seed_after(BW, LW, cw)
        X, _, _ = run(Bk, Lk, list(reversed(cw)) + list(reversed(p)), weight=[0] * 5 + [1] * 5)
        x = X[i0]
        neg = [(h, c) for h, c in x.items() if any(v < 0 for v in c.values())]
        print(f'k={k:+d}: |x| = {len(x)}, positive: {not neg}, {time.time() - t0:.1f}s', flush=True)
        if neg:
            print('   NEGATIVE:', neg[:5], flush=True)
