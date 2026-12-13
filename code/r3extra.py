"""Round three: span-vertex closure (r3closure2) on extra classes: the rank-three classes of sc18.py
(where the round-two calculus was incomplete) and skew-symmetric classes with triple arrows (wild
chains with equal widths).  Usage: python3 r3extra.py R [name-prefix ...]"""
import sys
from sc12 import CLASSES, skew_ok
from sc16 import Ball
from r3closure2 import run
EXTRA = {
  'acyclic core of cycle D=(2,3,1)': ([[0, 3, -1], [-2, 0, 1], [2, -3, 0]], [2, 3, 1]),
  'acyclic linear 0->1->2, D=(2,3,1)': ([[0, 3, 0], [-2, 0, 1], [0, -3, 0]], [2, 3, 1]),
  'acyclic triangle skew-sym (2,2,2)': ([[0, 2, 2], [-2, 0, 2], [-2, -2, 0]], [1, 1, 1]),
  'acyclic triangle D=(1,2,3)': ([[0, 2, 3], [-1, 0, 3], [-1, -2, 0]], [1, 2, 3]),
  'triple 3-cycle (skew-sym, wild chains)': ([[0, 3, -3], [-3, 0, 3], [3, -3, 0]], [1, 1, 1]),
  'triple 3-cycle + 3->0': ([[0, 3, -3, -1], [-3, 0, 3, 0], [3, -3, 0, 0], [1, 0, 0, 0]], [1, 1, 1, 1]),
  'acyclic triple Kronecker + vertex 0->2': ([[0, 3, 1], [-3, 0, 0], [-1, 0, 0]], [1, 1, 1]),
  'wild (2,3)-edge D=(3,2,1) path': ([[0, 2, 0], [-3, 0, 1], [0, -2, 0]], [3, 2, 1]),
}
if __name__ == '__main__':
    R = int(sys.argv[1])
    names = sys.argv[2:] or list(EXTRA)
    for nm in names:
        for k in [k for k in EXTRA if k.startswith(nm)]:
            B, d = EXTRA[k]
            assert skew_ok(B, d), k
            ball = Ball(B, R)
            for i0 in range(len(B)):
                run(B, R, i0, k, ball=ball)
