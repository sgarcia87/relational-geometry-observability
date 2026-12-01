# Test: ¿explica la descomponibilidad (grafos cordales) las clases con signaturas no equivalentes y entropía igual?
# En un grafo cordal la máxima entropía factoriza exactamente: log det Σ = Σ_cliques log det Σ_C − Σ_separadores log det Σ_S,
# y cada Σ_C está totalmente prescrita. F depende solo del multiconjunto de cliques con signo (módulo conmutación).
import numpy as np, networkx as nx, itertools, warnings
from fractions import Fraction as Fr
from collections import Counter
warnings.filterwarnings('ignore')
src = open('censo_xx_exacto.py').read(); ns = {}
exec(src[:src.index("print(f'signaturas")], ns)
classes, equivalent, series_F = ns['classes'], ns['equivalent'], ns['series_F']
def clique_tree_logdet_series(G, s, order):
    # serie exacta de Σ_C log det Σ_C − Σ_S log det Σ_S con un árbol de cliques (junction tree)
    cl = [tuple(sorted(c)) for c in nx.chordal_graph_cliques(G)]
    JT = nx.Graph(); JT.add_nodes_from(cl)
    for a, b in itertools.combinations(cl, 2):
        w = len(set(a) & set(b))
        if w: JT.add_edge(a, b, weight=w)
    T = nx.maximum_spanning_tree(JT)
    def logdet_series(nodes):
        k = len(nodes)
        if k <= 1: return [Fr(0)] * (order + 1)
        sub = {(min(u, v), max(u, v)): s[(min(u, v), max(u, v))] for u, v in itertools.combinations(nodes, 2)}
        idx = {v: i for i, v in enumerate(nodes)}
        return series_F(k, {(idx[u], idx[v]): x for (u, v), x in sub.items()}, order)
    tot = [Fr(0)] * (order + 1)
    for c in cl: tot = [a + b for a, b in zip(tot, logdet_series(c))]
    for a, b in T.edges():
        sep = tuple(sorted(set(a) & set(b))); tot = [x - y for x, y in zip(tot, logdet_series(sep))]
    return tot
print('Clases de zeta con signaturas no equivalentes sobre el MISMO grafo:')
for key, mem in classes.items():
    reps = []
    for G, s, n in mem:
        if not any(nx.faster_could_be_isomorphic(G, H) and equivalent(G, s, H, t) for H, t, _ in reps): reps.append((G, s, n))
    if len(reps) < 2 or not all(nx.is_isomorphic(reps[0][0], G) for G, _, _ in reps): continue
    G0 = reps[0][0]; chordal = nx.is_chordal(G0)
    line = f'   n={reps[0][2]}, m={key[0]}: cordal {chordal}'
    if chordal:
        ok = all(series_F(n, s, 10) == clique_tree_logdet_series(G, s, 10) for G, s, n in reps)
        # multiconjunto de holonomías de triángulos por clique (invariante local)
        sigs = []
        for G, s, n in reps:
            loc = Counter()
            for c in nx.chordal_graph_cliques(G):
                c = sorted(c); tri = [s[(a, b)] * s[(b, d)] * s[(a, d)] for a, b, d in itertools.combinations(c, 3)]
                loc[(len(c), tuple(sorted(tri)))] += 1
            sigs.append(tuple(sorted(loc.items())))
        line += f'; F = suma por cliques − separadores (exacto hasta orden 10): {ok}; mismo multiconjunto de cliques con signo: {len(set(sigs)) == 1}'
    print(line)

# Rigor: comparar también los separadores del árbol de cliques (tipos con signo módulo conmutación)
print('\nSeparadores:')
for key, mem in classes.items():
    reps = []
    for G, s, n in mem:
        if not any(nx.faster_could_be_isomorphic(G, H) and equivalent(G, s, H, t) for H, t, _ in reps): reps.append((G, s, n))
    if len(reps) < 2 or not all(nx.is_isomorphic(reps[0][0], G) for G, _, _ in reps) or not nx.is_chordal(reps[0][0]): continue
    seps = []
    for G, s, n in reps:
        cl = [tuple(sorted(c)) for c in nx.chordal_graph_cliques(G)]
        JT = nx.Graph(); JT.add_nodes_from(cl)
        for a, b in itertools.combinations(cl, 2):
            w = len(set(a) & set(b))
            if w: JT.add_edge(a, b, weight=w)
        T = nx.maximum_spanning_tree(JT); loc = Counter()
        for a, b in T.edges():
            sp = sorted(set(a) & set(b)); tri = [s[(x, y)] * s[(y, z)] * s[(x, z)] for x, y, z in itertools.combinations(sp, 3)]
            loc[(len(sp), tuple(sorted(tri)))] += 1
        seps.append(tuple(sorted(loc.items())))
    print(f'   n={reps[0][2]}, m={key[0]}: mismos separadores con signo: {len(set(seps)) == 1}  {seps[0]}')
