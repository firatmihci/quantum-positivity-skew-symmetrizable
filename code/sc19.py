"""Round two (continuation): print and independently verify a derivation certificate (sc16) for a seed.
The NN condition at every move used is re-checked with full Laurent polynomials (sc15 code, no
tropical evaluation, no specialization).  Usage: python3 sc19.py R class-prefix i0 word(S0->T digits)"""
import sys
import sc12, sc16, sc17, sc15
from sc16 import Ball, analyse, CLASSES, derive_cert
sc12.BITCAP = 2 * 10 ** 6
sc16.NN = sc12.NN          # optimistic mode below: undecided counts as true (superset); moves re-verified exactly
args = [a for a in sys.argv[1:] if not a.startswith('--')]
R, pref, i0, word = int(args[0]), args[1], int(args[2]), tuple(int(c) for c in args[3])
k = [k for k in CLASSES if k.startswith(pref)][0]
B, d = CLASSES[k]
if '--from-T' in sys.argv:
    # the pair of sc12/sc15: the class matrix sits at T; S0 = T followed by the reversed word; x = x_{i0}(S0)
    u = list(reversed(word))
    for l in u:
        B = sc12.mutate_matrix(B, l)
    i0 = u[-1]
    print('base seed S0 = T', u, '; x = x_%d(S0)' % i0)
ball = Ball(B, R)
cert, und, delta = analyse(ball, i0, k, quiet=True, optimistic=True)
node, lab = 0, list(range(len(B)))
for l in word:
    v, perm = ball.adj[node][lab[l]]
    lab = [perm[t] for t in lab]
    node = v
print(k, f'x = x_{i0}(S0); T reached by {word}; representative word {ball.rep[node][0]}; '
      f'distance to star(x) {delta.get(node)}; derived: {node in cert}')
if node in cert:
    derive_cert(ball, cert, node)
    # verify every move with full Laurent polynomials
    todo, seen, ok = [node], set(), True
    while todo:
        u = todo.pop()
        if u in seen:
            continue
        seen.add(u)
        c = cert[u]
        if c[0] == 'move':
            W, a, b = c[1], c[2], c[3]
            w, BW, C, G = ball.rep[W]
            X, _ = sc15.run(BW, list(reversed(w)))
            x = X[i0]
            nn = not any(h[a] < 0 and h[b] < 0 for h in x)
            print(f'   move at {w} labels ({a},{b}): NN by full Laurent polynomial ({len(x)} monomials): {nn}')
            ok = ok and nn
            todo += [W, ball.adj[W][a][0], ball.adj[W][b][0]]
        elif c[0] == 'base chain':
            todo.append(c[1])
    print('   all moves verified:', ok)
