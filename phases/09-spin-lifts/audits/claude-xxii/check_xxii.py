# Auditoría independiente de la fase XXII (levantamientos de espín en el grafo de Peres) — Claude. Código propio.
import numpy as np, networkx as nx, itertools, math
from collections import Counter

def gf2_rank(rows):
    rows = [int(''.join(map(str, r)), 2) if not isinstance(r, int) else r for r in rows]; basis = []
    for r in rows:
        for b in basis: r = min(r, r ^ b)
        if r: basis.append(r)
    return len(basis), basis

rays = sorted({tuple(v) for v in
    [tuple(int(i == k) for i in range(4)) for k in range(4)] +
    [tuple((1 if t == i else (s if t == j else 0)) for t in range(4)) for i, j in itertools.combinations(range(4), 2) for s in (1, -1)] +
    [(1,) + s for s in itertools.product((1, -1), repeat=3)]})
n = len(rays)
E = [(i, j) for i, j in itertools.combinations(range(n), 2) if np.dot(rays[i], rays[j]) == 0]
eidx = {e: k for k, e in enumerate(E)}; m = len(E)
G = nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(E)
def evec(cyc):
    v = 0
    for a, b in zip(cyc, cyc[1:] + cyc[:1]): v |= 1 << eidx[(min(a, b), max(a, b))]
    return v
tri = [c for c in nx.simple_cycles(G, length_bound=3) if len(c) == 3]
sq = [c for c in nx.simple_cycles(G, length_bound=4) if len(c) == 4]
chordless = [c for c in sq if not G.has_edge(c[0], c[2]) and not G.has_edge(c[1], c[3])]
tet = [c for c in nx.find_cliques(G) if len(c) == 4]
print('1. Censo del grafo de Peres')
print(f'   vértices {n}, aristas {m}, triángulos {len(tri)}, 4-ciclos {len(sq)} (sin cuerda {len(chordless)}), tetraedros (bases) {len(tet)}')
rT, _ = gf2_rank([evec(c) for c in tri]); rTS, _ = gf2_rank([evec(c) for c in tri] + [evec(c) for c in sq])
cyc_dim = m - n + nx.number_connected_components(G)
print(f'   espacio de ciclos {cyc_dim}; rango GF(2) de triángulos {rT}; triángulos + cuadrados {rTS}; bits ocultos {cyc_dim - rT}')

print('\n2. Homología del complejo de cliques (2-esqueleto: triángulos; 3-celdas: bases) sobre GF(2) y sobre Q')
def boundary(cells_hi, cells_lo):
    idx = {tuple(sorted(c)): k for k, c in enumerate(cells_lo)}
    M = np.zeros((len(cells_lo), len(cells_hi)), dtype=np.int64)
    for j, c in enumerate(cells_hi):
        c = sorted(c)
        for k in range(len(c)):
            face = tuple(c[:k] + c[k + 1:]); M[idx[face], j] = (-1)**k
    return M
V = [(i,) for i in range(n)]; Ed = [tuple(e) for e in E]; T = [tuple(sorted(c)) for c in tri]; Q = [tuple(sorted(c)) for c in tet]
D1, D2, D3 = boundary(Ed, V), boundary(T, Ed), boundary(Q, T)
def rank_q(M): return np.linalg.matrix_rank(M.astype(float)) if M.size else 0
def rank_2(M): return gf2_rank([int(''.join(str(abs(x) % 2) for x in col), 2) for col in M.T])[0] if M.size else 0
for name, rk in (('Q', rank_q), ('GF(2)', rank_2)):
    r1, r2, r3 = rk(D1), rk(D2), rk(D3)
    b = [n - r1, m - r1 - r2, len(T) - r2 - r3, len(Q) - r3]
    print(f'   {name:6s}: rangos ∂1,∂2,∂3 = {r1},{r2},{r3};  Betti b0..b3 = {b};  χ = {n - m + len(T) - len(Q)}')

print('\n3. El código de cuadrados: estructura detrás de [504, 13, 48]')
# Espacio de signaturas planas en triángulos, módulo conmutación: árbol generador a +1; variables = cuerdas.
Tr = nx.minimum_spanning_tree(G); chords = [e for e in E if not Tr.has_edge(*e)]
# paridad de cada ciclo como función lineal de las cuerdas: holonomía de la cuerda = ciclo fundamental
cidx = {e: k for k, e in enumerate(chords)}
def cyc_chords(cyc):
    v = 0
    for a, b in zip(cyc, cyc[1:] + cyc[:1]):
        e = (min(a, b), max(a, b))
        if e in cidx: v ^= 1 << cidx[e]
    return v
tri_rows = [cyc_chords(c) for c in tri]
# núcleo de las restricciones triangulares: vectores x (sobre cuerdas) con <t, x> = 0 para todo triángulo t
k = len(chords)
def nullspace_gf2(rows, k):
    piv = {}; rows = list(rows)
    red = []
    for r in rows:
        for p, b in piv.items():
            if r >> p & 1: r ^= b
        if r:
            p = r.bit_length() - 1
            for q in list(piv):
                if piv[q] >> p & 1: piv[q] ^= r
            piv[p] = r
    free = [i for i in range(k) if i not in piv]; basis = []
    for f in free:
        x = 1 << f
        for p, b in piv.items():
            if bin(b & x).count('1') % 2: x |= 1 << p
        basis.append(x)
    return basis
null = nullspace_gf2(tri_rows, k)
assert all(bin(t & x).count('1') % 2 == 0 for t in tri_rows for x in null)
sq_rows = [cyc_chords(c) for c in sq]
gen = [[bin(s & x).count('1') % 2 for s in sq_rows] for x in null]   # 13 × 504
print(f'   dimensión del espacio plano en triángulos (módulo conmutación): {len(null)}')
cols = Counter(tuple(g[j] for g in gen) for j in range(len(sq)))
zero = cols.get(tuple([0] * len(null)), 0)
nonzero_cols = {c: mlt for c, mlt in cols.items() if any(c)}
print(f'   columnas nulas (cuadrados determinados por triángulos): {zero}; columnas no nulas distintas: {len(nonzero_cols)}; multiplicidades: {sorted(Counter(nonzero_cols.values()).items())}')
weights = Counter(); wred = Counter()
distinct = list(nonzero_cols)
for coeffs in itertools.product((0, 1), repeat=len(null)):
    if not any(coeffs): continue
    w = sum(mlt for c, mlt in nonzero_cols.items() if sum(a * b for a, b in zip(coeffs, c)) % 2)
    wr = sum(1 for c in distinct if sum(a * b for a, b in zip(coeffs, c)) % 2)
    weights[w] += 1; wred[wr] += 1
print(f'   código completo: distancia mínima {min(weights)} (palabras de peso mínimo: {weights[min(weights)]}); distribución {sorted(weights.items())[:6]} …')
print(f'   código reducido (una copia de cada columna distinta): longitud {len(distinct)}, dimensión {len(null)}, distancia mínima {min(wred)}; distribución {sorted(wred.items())}')
print(f'   ¿todas las columnas distintas tienen la misma multiplicidad? {len(set(nonzero_cols.values())) == 1}')
