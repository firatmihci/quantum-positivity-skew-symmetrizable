"""Round two (continuation): derivation calculus (sc16, exact bivariate NN of sc17) on rank-three
mutation-acyclic classes, where general.md's (SC*) fails (sc15 line 7).  Usage: python3 sc18.py R"""
import sys, time
import sc16, sc17
from sc16 import Ball, analyse
from sc12 import skew_ok
import sc12
sc12.BITCAP = 2 * 10 ** 6
sc16.NN = sc17.NN_hybrid
R3 = {
  'acyclic core of cycle D=(2,3,1)': ([[0, 3, -1], [-2, 0, 1], [2, -3, 0]], [2, 3, 1]),
  'acyclic linear 0->1->2, D=(2,3,1), weights (3,2),(1,3)': ([[0, 3, 0], [-2, 0, 1], [0, -3, 0]], [2, 3, 1]),
  'acyclic triangle 0->1,0->2,1->2 skew-sym (2,2,2)': ([[0, 2, 2], [-2, 0, 2], [-2, -2, 0]], [1, 1, 1]),
  'acyclic triangle D=(1,2,3)': ([[0, 2, 3], [-1, 0, 3], [-1, -2, 0]], [1, 2, 3]),
  'cyclic D=(2,3,6) (control: mutation-cyclic)': ([[0, 3, -6], [-2, 0, 4], [2, -2, 0]], [2, 3, 6]),
  'Markov (control)': ([[0, 2, -2], [-2, 0, 2], [2, -2, 0]], [1, 1, 1]),
}
R = int(sys.argv[1]) if len(sys.argv) > 1 else 8
for k, (B, d) in R3.items():
    assert skew_ok(B, d), k
    ball = Ball(B, R)
    print(f'== {k}: radius {R}, {len(ball.rep)} seeds', flush=True)
    for i0 in range(3):
        analyse(ball, i0, k)
