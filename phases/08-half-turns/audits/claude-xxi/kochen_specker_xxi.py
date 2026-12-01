# Contribución: la condición exacta de GPT (redes de semigiros planas en 3D ⟺ representación ortogonal en R⁴ por cuaterniones)
# va estrictamente más allá de la 4-coloración. Testigo: los 24 rayos de Peres (Kochen–Specker en R⁴).
import numpy as np, itertools, networkx as nx
from scipy.spatial.transform import Rotation as Rot
rays = set()
for p in itertools.permutations(range(4), 1):
    v = [0] * 4; v[p[0]] = 1; rays.add(tuple(v))
for i, j in itertools.combinations(range(4), 2):
    for s in (1, -1):
        v = [0] * 4; v[i] = 1; v[j] = s; rays.add(tuple(v))
for s in itertools.product((1, -1), repeat=3): rays.add((1,) + s)
rays = sorted(rays); n = len(rays)
G = nx.Graph(); G.add_nodes_from(range(n))
G.add_edges_from((i, j) for i, j in itertools.combinations(range(n), 2) if np.dot(rays[i], rays[j]) == 0)
bases = [c for c in nx.find_cliques(G) if len(c) == 4]
print(f'rayos: {n}; aristas de ortogonalidad: {G.number_of_edges()}; bases ortogonales (4-cliques): {len(bases)}')
# ¿4-coloreable? Búsqueda exacta con retroceso (orden DSATUR)
def colorable(G, k):
    col = {}
    def pick():
        best = None
        for v in G:
            if v in col: continue
            sat = len({col[u] for u in G[v] if u in col})
            key = (sat, G.degree(v))
            if best is None or key > best[0]: best = (key, v)
        return best[1] if best else None
    def rec():
        v = pick()
        if v is None: return True
        used = {col[u] for u in G[v] if u in col}
        for c in range(k):
            if c not in used:
                col[v] = c
                if rec(): return True
                del col[v]
        return False
    return rec()
print(f'¿4-coloreable? {colorable(G, 4)};  ¿5-coloreable? {colorable(G, 5)}')
# Marcos SO(3) desde los cuaterniones unitarios: la relación entre vecinos debe ser un semigiro (traza −1)
Q = [Rot.from_quat(np.array(r[1:] + r[:1], float) / np.linalg.norm(r)).as_matrix() for r in rays]  # scipy: (x,y,z,w)
tr = [np.trace(Q[i] @ Q[j].T) for i, j in G.edges()]
print(f'relaciones entre vecinos: {len(tr)}; todas semigiros (traza −1): {np.allclose(tr, -1)};  la red es plana por construcción (marcos absolutos)')
print('Conclusión: existe una red de semigiros plana en 3D sobre un grafo que NO es 4-coloreable;')
print('la condición exacta es la dimensión ortogonal ≤ 4 (cuaterniones), no la 4-coloración.')
