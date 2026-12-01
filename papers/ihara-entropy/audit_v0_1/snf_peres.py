# Homología entera del complejo de cliques de Peres con forma normal de Smith propia (sin sympy).
import itertools, networkx as nx
def snf_diagonal(M):
    A = [row[:] for row in M]; r, c = len(A), len(A[0]); diag = []; t = 0
    while t < min(r, c):
        piv = None
        for i in range(t, r):
            for j in range(t, c):
                if A[i][j] != 0 and (piv is None or abs(A[i][j]) < abs(A[piv[0]][piv[1]])): piv = (i, j)
        if piv is None: break
        i, j = piv; A[t], A[i] = A[i], A[t]
        for row in A: row[t], row[j] = row[j], row[t]
        while True:
            changed = False
            for i in range(t + 1, r):
                if A[i][t]:
                    q = A[i][t] // A[t][t]; A[i] = [x - q * y for x, y in zip(A[i], A[t])]
                    if A[i][t]: A[t], A[i] = A[i], A[t]; changed = True
            for j in range(t + 1, c):
                if A[t][j]:
                    q = A[t][j] // A[t][t]
                    for row in A: row[j] -= q * row[t]
                    if A[t][j]:
                        for row in A: row[t], row[j] = row[j], row[t]
                        changed = True
            if not changed:
                bad = next(((i, j) for i in range(t + 1, r) for j in range(t + 1, c) if A[i][j] % A[t][t]), None)
                if bad is None: break
                A[t] = [x + y for x, y in zip(A[t], A[bad[0]])]
        diag.append(abs(A[t][t])); t += 1
    return diag
rays = sorted({tuple(int(i == k) for i in range(4)) for k in range(4)} |
              {tuple(1 if k == i else (s if k == j else 0) for k in range(4)) for i, j in itertools.combinations(range(4), 2) for s in (1, -1)} |
              {(1,) + s for s in itertools.product((1, -1), repeat=3)})
E = [(i, j) for i, j in itertools.combinations(range(24), 2) if sum(a * b for a, b in zip(rays[i], rays[j])) == 0]
idx = {e: k for k, e in enumerate(E)}
G = nx.Graph(E)
T = [c for c in itertools.combinations(range(24), 3) if all(G.has_edge(*e) for e in itertools.combinations(c, 2))]
Q = [c for c in itertools.combinations(range(24), 4) if all(G.has_edge(*e) for e in itertools.combinations(c, 2))]
def bd(cells, faces):
    fi = {f: k for k, f in enumerate(faces)}; M = [[0] * len(cells) for _ in faces]
    for j, c in enumerate(cells):
        for k in range(len(c)): M[fi[c[:k] + c[k + 1:]]][j] = (-1)**k
    return M
V = [(v,) for v in range(24)]
d1, d2, d3 = bd(E, V), bd(T, E), bd(Q, T)
for name, M in (('∂1', d1), ('∂2', d2), ('∂3', d3)):
    D = snf_diagonal(M); nz = [x for x in D if x]
    print(f'{name}: {len(M)}×{len(M[0])}, rango {len(nz)}, factores invariantes ≠ 1: {[x for x in nz if x != 1]}')
r1, r2, r3 = (len([x for x in snf_diagonal(M) if x]) for M in (d1, d2, d3))
print(f'H0 = Z^{24 - r1}, H1 = Z^{len(E) - r1 - r2}, H2 = Z^{len(T) - r2 - r3}, H3 = Z^{len(Q) - r3}; sin torsión si todos los factores son 1')
