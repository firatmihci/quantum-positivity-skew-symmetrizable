"""direct exact quantum check of positivity of x = X_{i0;S0} in the seeds that the
earlier version of the calculus could not derive (unpublished notes §8), principal coefficients at S0, and
coefficient-free when B is invertible."""
import time
from sc12 import CLASSES
from r3q import principal, seed_after, run, positive
from qr2 import compatible_lambda
CASES = [
    ('K4-type', 0, (0, 3, 1, 0, 3)), ('K4-type', 0, (0, 3, 1, 3, 0)), ('K4-type', 0, (1, 0, 3, 2, 0, 3)),
    ('K4-type', 0, (0, 1, 2, 3, 0, 2)),
    ('Markov + 0->3, 1->3', 0, (0, 1, 2, 3, 2, 0)),
    ('oriented 4-cycle with all double arrows', 0, (0, 1, 2, 1, 0)),
    ('Markov D=2 + vertex D=3, 0->3->1', 0, (0, 3, 1, 0, 3)),
    ('Markov D=2 + vertex D=3, 0->3->1', 0, (1, 0, 3, 2, 0, 3)),
    ('Markov D=2 + vertex D=3, 0->3->1', 0, (0, 1, 2, 3, 0, 2)),
    ('cyclic D=(2,3,6) + 3 (D_3=1), 3->0', 0, (0, 2, 1, 3, 1, 0)),
]


def det(M):
    from fractions import Fraction
    A = [[Fraction(x) for x in r] for r in M]
    n = len(A); d = Fraction(1)
    for c in range(n):
        p = next((r for r in range(c, n) if A[r][c] != 0), None)
        if p is None:
            return 0
        if p != c:
            A[c], A[p] = A[p], A[c]; d = -d
        d *= A[c][c]
        for r in range(c + 1, n):
            f = A[r][c] / A[c][c]
            A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return d


for name, i0, T in CASES:
    k = [c for c in CLASSES if c.startswith(name)][0]
    B, D = CLASSES[k]
    n = len(B)
    for mode in ('principal', 'free'):
        if mode == 'free':
            if det(B) == 0:
                print(f'{k}; x_{i0}; T={T}: coefficient-free quantization not available (det B = 0)', flush=True)
                continue
            L, N = compatible_lambda([r[:] for r in B], D)
            Bt, w = [r[:] for r in B], None
        else:
            Bt, L = principal(B, D)
            w = [0] * n + [1] * n
        t0 = time.time()
        BT, LT = seed_after(Bt, L, list(T))
        X, _, _ = run(BT, LT, list(reversed(T)), weight=w)
        x = X[i0]
        print(f'{k}; x_{i0}; T={T}; {mode}: {len(x)} terms, all coefficients in N[v^+-1]: {positive(x)} '
              f'({time.time() - t0:.1f}s)', flush=True)
