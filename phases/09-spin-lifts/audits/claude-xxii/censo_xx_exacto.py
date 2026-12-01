# Mejora EXACTA del censo de XX (respuesta a la objeción de GPT): misma zeta con signo frente a equivalencia
# por isomorfismo + conmutación, decidida combinatoriamente (no por entropía en coma flotante ni hash WL).
# Para las clases con signaturas no equivalentes, la entropía se compara con series de Taylor exactas.
import numpy as np, networkx as nx, itertools, warnings
from fractions import Fraction as Fr
from collections import defaultdict
warnings.filterwarnings('ignore')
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
        vals.append((1 - u * u)**(m - n) * bareiss(M))
    return (m, tuple(vals))
def cycle_holonomies(G, sign):
    return [np.prod([sign[(min(a, b), max(a, b))] for a, b in zip(c, c[1:] + c[:1])]) for c in nx.cycle_basis(G)]
def equivalent(G1, s1, G2, s2):
    # ¿existe un isomorfismo φ: G1 → G2 con holonomías de una base de ciclos iguales? (⇔ conmutación tras reetiquetar)
    basis = nx.cycle_basis(G1)
    h1 = [np.prod([s1[(min(a, b), max(a, b))] for a, b in zip(c, c[1:] + c[:1])]) for c in basis]
    for phi in nx.vf2pp_all_isomorphisms(G1, G2):
        h2 = [np.prod([s2[(min(phi[a], phi[b]), max(phi[a], phi[b]))] for a, b in zip(c, c[1:] + c[:1])]) for c in basis]
        if h1 == h2: return True
    return False
def series_F(n, signs, order):
    A = np.zeros((n, n), dtype=object)
    for (i, j), s in signs.items(): A[i, j] = A[j, i] = s
    fixed = np.eye(n, dtype=bool)
    for i, j in signs: fixed[i, j] = fixed[j, i] = True
    I = np.eye(n, dtype=object); Z = np.zeros((n, n), dtype=object); S = [I, A.copy()]; K = [I, -A]
    for k in range(2, order + 1):
        Q = Z.copy()
        for i in range(1, k): Q = Q + S[i] @ K[k - i]
        Sk = -Q; Sk[fixed] = 0; S.append(Sk); K.append(-Q - Sk)
    return [Fr(0)] + [Fr(sum(i * int(np.trace(S[i] @ K[k - i])) for i in range(1, k + 1)), k) for k in range(1, order + 1)]
classes = defaultdict(list); total = 0
for G in nx.graph_atlas_g():
    n = G.number_of_nodes()
    if n < 3 or n > 6 or not nx.is_connected(G) or G.number_of_edges() < n: continue
    E = [tuple(sorted(e)) for e in G.edges()]
    T = {tuple(sorted(e)) for e in nx.minimum_spanning_tree(G).edges()}; free = [k for k, e in enumerate(E) if e not in T]
    for ss in itertools.product((-1, 1), repeat=len(free)):
        s = [1] * len(E)
        for k, v in zip(free, ss): s[k] = v
        classes[zeta_key(n, E, s)].append((G, dict(zip(E, s)), n)); total += 1
print(f'signaturas (módulo conmutación, por grafo etiquetado del atlas): {total}; clases de zeta: {len(classes)}')
nontrivial = []
for key, mem in classes.items():
    reps = []
    for G, s, n in mem:
        if not any(nx.faster_could_be_isomorphic(G, H) and equivalent(G, s, H, t) for H, t, _ in reps): reps.append((G, s, n))
    if len(reps) > 1: nontrivial.append((key, reps))
print(f'clases de zeta con ≥ 2 signaturas NO equivalentes (isomorfismo + conmutación, exacto): {len(nontrivial)}')
for key, reps in nontrivial:
    n = reps[0][2]; core = {nx.weisfeiler_lehman_graph_hash(nx.k_core(G, 2)) for G, _, _ in reps}
    Fs = [series_F(n, s, 10) for _, s, _ in reps]
    first = None
    for k in range(1, 11):
        if len({F[k] for F in Fs}) > 1: first = k; break
    iso_graphs = all(nx.is_isomorphic(reps[0][0], G) for G, _, _ in reps)
    print(f'   n={n}, m={key[0]}: {len(reps)} clases no equivalentes; mismo grafo subyacente: {iso_graphs}; '
          f'primer orden en que difiere F: {first}' + (f' (coeficientes {[str(F[first]) for F in Fs]})' if first else ' (iguales hasta orden 10)'))
