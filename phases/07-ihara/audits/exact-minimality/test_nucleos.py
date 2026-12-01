# Test exacto de minimalidad y unicidad del testigo de XX (hasta 6 vértices):
# toda clase de zeta con signaturas no equivalentes, ¿tiene 2-núcleos con signo equivalentes (árboles recolocados)?
# Si es así, F coincide EXACTAMENTE (a todos los órdenes): las aristas de árbol contribuyen log(1−ρ²) cada una (factorización de Markov).
import networkx as nx, warnings
warnings.filterwarnings('ignore')
src = open('censo_xx_exacto.py').read(); ns = {}
exec(src[:src.index("print(f'signaturas")], ns)
classes, equivalent, series_F = ns['classes'], ns['equivalent'], ns['series_F']
def core(G, s):
    C = nx.k_core(G, 2); C = nx.convert_node_labels_to_integers(C, label_attribute='old')
    old = nx.get_node_attributes(C, 'old')
    sc = {(min(u, v), max(u, v)): s[(min(old[u], old[v]), max(old[u], old[v]))] for u, v in C.edges()}
    return C, sc
tot = triv = 0; other = []
for key, mem in classes.items():
    reps = []
    for G, s, n in mem:
        if not any(nx.faster_could_be_isomorphic(G, H) and equivalent(G, s, H, t) for H, t, _ in reps): reps.append((G, s, n))
    if len(reps) < 2: continue
    tot += 1
    cores = [core(G, s) for G, s, _ in reps]
    same = all(nx.is_isomorphic(cores[0][0], C) and equivalent(cores[0][0], cores[0][1], C, sc) for C, sc in cores[1:])
    if same: triv += 1
    else:
        n = reps[0][2]; other.append((n, key[0], [str(series_F(n, s, 4)[4]) for _, s, _ in reps]))
print(f'clases de zeta con signaturas no equivalentes: {tot}')
print(f'   explicadas por árboles recolocados (2-núcleos con signo equivalentes ⇒ F idéntica a todos los órdenes): {triv}')
print(f'   no explicadas: {len(other)} → {other}')
