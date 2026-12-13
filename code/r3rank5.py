"""Round three: the rank-five NN failure of general2.md §3 (matrix placed at T): exact residual of the
span decomposition along P_ab(W).  Classical, exact (r3span.span_test)."""
from sc15 import CASES, mutate_matrix
from r3span import span_test
lab, BT, w = CASES[-1]
B = BT
for k in reversed(w):
    B = mutate_matrix(B, k)
print(lab, 'matrix at S0:', B)
i0 = w[0]
p, a, b = [0, 3, 4], 3, 0
from r3span import matrix_after
BW = matrix_after(B, p)
print('B at W:', BW, ' b_ab, b_ba =', BW[a][b], BW[b][a])
for K in (2, 4, 6):
    ok, seeds, res, xW = span_test(B, p, i0, a, b, K)
    print('K', K, 'span', ok, 'seeds', seeds, 'residual terms', len(res))
    if res:
        print('  residual:', sorted(res.items())[:12])
