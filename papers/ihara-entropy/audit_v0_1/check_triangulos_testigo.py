# Comprueba la descripción añadida en la v0.2: triángulos, holonomías y q_e del testigo.
import itertools
E = [(0,1),(0,2),(0,5),(1,2),(1,3),(1,4),(2,5),(3,4),(3,5),(4,5)]
for name, s in (('A', (1,1,1,-1,1,1,-1,1,-1,-1)), ('B', (1,1,1,-1,1,1,1,-1,-1,1))):
    sg = dict(zip(E, s)); tri = [t for t in itertools.combinations(range(6), 3) if all(e in sg for e in itertools.combinations(t, 2))]
    h = {t: sg[(t[0],t[1])] * sg[(t[0],t[2])] * sg[(t[1],t[2])] for t in tri}
    q = {e: sum(h[t] for t in tri if set(e) <= set(t)) for e in E}
    print(name, 'triángulos', tri, 'holonomías', [h[t] for t in tri], 'q', {f'{a}{b}': v for (a, b), v in q.items()}, 'Σq² =', sum(v*v for v in q.values()))
