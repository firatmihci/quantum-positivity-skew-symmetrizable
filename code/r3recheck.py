"""Round three: re-check the 'not in span' chains of r3spanstat logs without the ball boundary
(r3span2.span, chain extended up to Kmax steps each way, classical screen)."""
import sys, re, ast
from sc12 import CLASSES
from r3extra import EXTRA
from r3span2 import span
allc = dict(CLASSES); allc.update(EXTRA)
Kmax = int(sys.argv[2]) if len(sys.argv) > 2 else 4
cls = None
for line in open(sys.argv[1]):
    m = re.match(r'^(.*); x_(\d+); radius', line)
    if m:
        cls, i0 = m.group(1), int(m.group(2))
        continue
    m = re.match(r'^\s+not in span: base (\(.*?\)) labels (\d+),(\d+); b_ab\*b_ba = (-?\d+); widths (\(.*?\))', line)
    if m:
        p = list(ast.literal_eval(m.group(1)))
        a, b = int(m.group(2)), int(m.group(3))
        B = allc[cls][0]
        print(f'{cls}; x_{i0}; b_ab*b_ba = {m.group(4)}; widths {m.group(5)}:', flush=True)
        span(B, p, i0, a, b, Kmax)
