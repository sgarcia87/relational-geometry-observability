# Complementos: (a) observador grueso (i)+(ii) en n=4,5: multiconjunto de coeficientes único (vale para todo 1<t<2);
# (b) mínimo de aristas largas para ambigüedad, a t genérico; (c) las firmas que solo dejan de ser ambiguas en t=√2.
import sys; sys.path.insert(0, '.')
from census_xvi1 import all_triangulations, census, value
from collections import defaultdict
from itertools import combinations
from math import sqrt, degrees
T = {n: all_triangulations(n) for n in (4, 5, 6)}
tri = [('tetraedro', 4, T[4][0]), ('bipirámide', 5, T[5][0])] + \
      [(('octaedro' if sorted(sum(v in f for f in F) for v in range(6)) == [4]*6 else 'bip. subdividida'), 6, F) for F in T[6]]
tg = 1.3 + 1e-3*(sqrt(3)-1)
for name, n, F in tri:
    E, G, _ = census(n, F, tg)
    coarse = defaultdict(set)
    for (inc, sh, d), rows in G.items():
        for b, c in rows: coarse[(inc, sh)].add(tuple(sorted(c)))
    amb_coarse = sum(len(s) > 1 for s in coarse.values())
    mins = [min(sum(b1), sum(b2)) for rows in G.values() for (b1, c1), (b2, c2) in combinations(rows, 2) if sorted(c1) != sorted(c2)]
    print(f'{name:17s} firmas gruesas {len(coarse):5d}, ambiguas gruesas {amb_coarse:4d}; mín. aristas largas (t genérico): {min(mins) if mins else "—"}')
# (c)
name, n, F = tri[2] if tri[2][0] == 'bip. subdividida' else tri[3]
E, Gg, _ = census(n, F, tg); E2, Gs, _ = census(n, F, sqrt(2), exact_sqrt2=True)
lost = [k for k in Gg if len({tuple(sorted(c)) for _, c in Gg[k]}) > 1 and len({tuple(sorted(c)) for _, c in Gs[k]}) == 1]
print(f'\nbip. subdividida: firmas ambiguas a t genérico que dejan de serlo en √2: {len(lost)}')
k = lost[0]; rows = Gg[k]
seen = {}
for b, c in rows: seen.setdefault(tuple(sorted(c)), (b, c))
for u, (b, c) in list(seen.items())[:2]:
    longs = [e for e, x in zip(E, b) if x]
    print('  largas', longs, ' coef.', c, ' grados en √2:', [round(degrees(value(x, sqrt(2))), 6) for x in c])
