# Contribución: el modo de la bipartición es invisible para la geometría (segundo orden), no para los datos.
# Con latentes de Rademacher, ¿cuánto de W = z·Z se puede leer del vector observado Y?
from itertools import product
from collections import defaultdict, Counter
from math import log2, sqrt
K33 = [(u, v) for u in range(3) for v in range(3, 6)]
z = [1, 1, 1, -1, -1, -1]
groups = defaultdict(Counter); HW = Counter()
for o in product((-1, 1), repeat=7):
    R, Z = o[0], o[1:]
    Y = tuple(R / 2 + sqrt(3 / 8) * (Z[u] + Z[v]) for u, v in K33)
    key = tuple(round(y, 9) for y in Y); W = sum(a * b for a, b in zip(z, Z))
    groups[key][W] += 1; HW[W] += 1
H = lambda c: -sum(n / sum(c.values()) * log2(n / sum(c.values())) for n in c.values())
HWgY = sum(sum(c.values()) / 128 * H(c) for c in groups.values())
det = sum(sum(c.values()) for c in groups.values() if len(c) == 1)
print(f'H(W) = {H(HW):.4f} bits; H(W|Y) = {HWgY:.4f} bits; I(W;Y) = {H(HW)-HWgY:.4f} bits')
print(f'resultados con W fijado por Y: {det}/128; los ambiguos son Z = ±z (W = ±6) con R libre')
print('con latentes gaussianas, (W, Y) conjuntamente gaussianas e incorreladas ⇒ independientes: I(W;Y) = 0')
