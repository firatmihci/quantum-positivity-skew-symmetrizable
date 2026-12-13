"""driver: python3 sc16run.py R bitcap [--rank3] class-prefixes...  (lower BITCAP => some NN undecided => conservative)"""
import sys, time
import sc12
from sc16 import Ball, analyse, CLASSES, skew_ok
args = [s for s in sys.argv[1:] if not s.startswith('--')]
rank3 = '--rank3' in sys.argv
opt = '--optimistic' in sys.argv
if '--hybrid' in sys.argv:
    import sc16, sc17
    sc16.NN = sc17.NN_hybrid       # sc12 certificates, exact bivariate fallback: every NN decided
if '--biv' in sys.argv:
    import sc16, sc17
    sc16.NN = sc17.NN_biv          # exact bivariate NN (independent of sc12's tropical/Kronecker code)
R = int(args[0]); sc12.BITCAP = int(float(args[1]))
for nm in args[2:]:
    for k in [k for k in CLASSES if k.startswith(nm)]:
        B, d = CLASSES[k]
        t0 = time.time(); ball = Ball(B, R)
        print(f'== {k}: radius {R}, {len(ball.rep)} seeds, BITCAP {sc12.BITCAP}', flush=True)
        for i0 in range(len(B)):
            sc12.stats.clear()
            analyse(ball, i0, k, rank3, optimistic=opt)
            print('   NN decisions:', dict(sc12.stats), flush=True)
