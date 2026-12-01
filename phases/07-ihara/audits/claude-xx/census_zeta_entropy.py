# Contribución: ¿con qué frecuencia la zeta de Ihara con signo deja indeterminada la entropía de máxima información?
# Todos los grafos conexos con ciclos de hasta 6 vértices (atlas de networkx), todas las signaturas módulo conmutación
# (aristas de un árbol generador fijadas a +1). Clave de zeta: det(I − uB_s) evaluado exactamente en 2m+1 enteros (Ihara–Bass).
import numpy as np, networkx as nx, math, sys, importlib.util, warnings
warnings.filterwarnings('ignore')
from fractions import Fraction as Fr
from itertools import product
from collections import defaultdict
spec = importlib.util.spec_from_file_location('c', 'check_xx.py')
src = open('check_xx.py').read(); ns = {}
exec(src[:src.index("print('1.")], ns)
maxent_logdet, q_and_g = ns['maxent_logdet'], ns['q_and_g']
def bareiss(M):
    M = [r[:] for r in M]; n = len(M); sign = 1; prev = 1
    for k in range(n - 1):
        if M[k][k] == 0:
            p = next((i for i in range(k + 1, n) if M[i][k] != 0), None)
            if p is None: return 0
            M[k], M[p] = M[p], M[k]; sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n): M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
    return sign * M[n - 1][n - 1]
def zeta_key(n, E, s):
    m = len(E); A = [[0] * n for _ in range(n)]
    for (i, j), x in zip(E, s): A[i][j] = A[j][i] = x
    d = [sum(abs(v) for v in r) for r in A]; vals = []
    for u in range(2, 2 * m + 3):
        M = [[(1 if i == j else 0) - u * A[i][j] + (u * u * (d[i] - 1) if i == j else 0) for j in range(n)] for i in range(n)]
        vals.append((1 - u * u)**(m - n) * bareiss(M))   # det(I − uB_s) por Ihara–Bass (entero; (1−u²)^(m−n) racional si m<n no ocurre con ciclos)
    return (m, tuple(vals))
rho = 0.05; classes = defaultdict(list); tested = 0
for G in nx.graph_atlas_g():
    n = G.number_of_nodes()
    if n < 3 or n > 6 or not nx.is_connected(G) or G.number_of_edges() < n: continue
    E = [tuple(sorted(e)) for e in G.edges()]
    T = {tuple(sorted(e)) for e in nx.minimum_spanning_tree(G).edges()}
    free = [k for k, e in enumerate(E) if e not in T]
    canon_graph = nx.weisfeiler_lehman_graph_hash(G)
    core = nx.k_core(G, 2); core_hash = (core.number_of_nodes(), core.number_of_edges(), nx.weisfeiler_lehman_graph_hash(core))
    for ss in product((-1, 1), repeat=len(free)):
        s = [1] * len(E)
        for k, v in zip(free, ss): s[k] = v
        key = zeta_key(n, E, s); F = maxent_logdet(n, E, [rho * x for x in s]); g, q = q_and_g(n, E, s)
        classes[key].append((round(F, 11), sum(x * x for x in q), canon_graph, n, E, s, core_hash)); tested += 1
amb = [(k, v) for k, v in classes.items() if len({x[0] for x in v}) > 1]
cross = [(k, v) for k, v in classes.items() if len({x[2] for x in v}) > 1]
print(f'signaturas probadas (módulo conmutación): {tested}; clases de zeta con signo: {len(classes)}')
print(f'clases de zeta con ≥ 2 valores de entropía (ρ = 0,05): {len(amb)}')
for k, v in sorted(amb, key=lambda kv: (kv[1][0][3], kv[0][0]))[:6]:
    Fs = sorted({x[0] for x in v}); qs = sorted({x[1] for x in v})
    print(f'   n={v[0][3]}, m={k[0]}: {len(v)} signaturas, entropías distintas {len(Fs)}, Σq² distintos {qs}, ΔF máx = {Fs[-1]-Fs[0]:.3e}')
by_n = defaultdict(int)
for k, v in amb: by_n[v[0][3]] += 1
print(f'por número de vértices: {dict(by_n)}')
print(f'clases de zeta compartidas por grafos subyacentes distintos (hash WL): {len(cross)}')
cross_core = [(k, v) for k, v in classes.items() if len({x[6] for x in v}) > 1]
print(f'   de ellas, con 2-núcleos distintos (no solo árboles colgantes recolocados): {len(cross_core)}')
for k, v in cross_core[:5]: print('     ', sorted({x[6][:2] for x in v}), 'entropías', sorted({x[0] for x in v}))
same_q_diff_F = sum(1 for k, v in amb if len({x[1] for x in v}) == 1)
print(f'clases ambiguas en las que Σq² coincide pero la entropía no (la diferencia aparece después del orden 2g−2): {same_q_diff_F}')
