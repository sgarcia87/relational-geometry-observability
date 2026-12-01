# (1) ¿Es imprescindible cada arista para los 13 bits?  r(E∖{e}) para las 108 aristas.
# (2) Coberturas mínimas por bolas: órbitas bajo el grupo de automorfismos del grafo de Peres.
import itertools, networkx as nx
lines = open('peres.txt').read().split('\n'); m, nt = map(int, lines[0].split())
E = [tuple(map(int, lines[1 + k].split())) for k in range(m)]
tri = [list(map(int, lines[1 + m + k].split())) for k in range(nt)]
balls = [set(map(int, lines[1 + m + nt + v].split()[1:])) for v in range(24)]
def insert(B, x):
    for b in B:
        if x ^ b < x: x ^= b   # b con bit líder en x
    if x:
        B.append(x); B.sort(reverse=True)
        return 1
    return 0
def reduce_basis(vectors):
    basis = []
    for v in vectors:
        x = v
        for b in basis:
            if x & (1 << (b.bit_length() - 1)): x ^= b
        if x:
            # mantener forma escalonada con bit líder único
            hb = 1 << (x.bit_length() - 1)
            basis = [b ^ x if b & hb else b for b in basis]
            basis.append(x); basis.sort(reverse=True)
    return basis
Tvec = [(1 << a) | (1 << b) | (1 << c) for a, b, c in tri]
TB = reduce_basis(Tvec); print('rango(T) =', len(TB))
def rank_mod_T(edge_set):
    G = nx.Graph(); G.add_nodes_from(range(24)); G.add_edges_from((E[k][0], E[k][1], {'k': k}) for k in edge_set)
    cyc = []
    for c in nx.cycle_basis(G):
        v = 0
        for a, b in zip(c, c[1:] + c[:1]): v ^= 1 << G[a][b]['k']
        cyc.append(v)
    return len(reduce_basis(TB + cyc)) - len(TB)
print('r(E) =', rank_mod_T(range(m)))
drops = [rank_mod_T([k for k in range(m) if k != e]) for e in range(m)]
print(f'r(E∖{{e}}) para las 108 aristas: {sorted(set(drops))}  → cada arista es imprescindible: {max(drops) < 13}')
# coberturas mínimas: S cubre E si cada arista está en alguna bola
covers = [S for S in itertools.combinations(range(24), 7) if set().union(*(balls[v] for v in S)) == set(range(m))]
smaller = any(set().union(*(balls[v] for v in S)) == set(range(m)) for s in range(1, 7) for S in itertools.combinations(range(24), s))
print(f'coberturas de tamaño 7: {len(covers)}; ¿alguna menor? {smaller}')
G = nx.Graph(E)
auts = list(nx.algorithms.isomorphism.GraphMatcher(G, G).isomorphisms_iter())
print('|Aut(grafo de Peres)| =', len(auts))
seen, orbits = set(), []
for S in covers:
    if S in seen: continue
    orb = {tuple(sorted(a[v] for v in S)) for a in auts}; seen |= orb; orbits.append((S, len(orb)))
print('órbitas de las coberturas mínimas:', [(list(S), n) for S, n in orbits])
for S, n in orbits:
    H = G.subgraph(S)
    print(f'   representante {list(S)}: aristas internas {H.number_of_edges()}, grados internos {sorted(d for _, d in H.degree())}')

# (3) ¿Cuántas relaciones bastan en principio? Subconjuntos minimales de aristas con r = 13 (eliminación voraz, 20 órdenes aleatorios)
import random
rng = random.Random(23); sizes = []
for trial in range(20):
    cur = list(range(m)); order = cur[:]; rng.shuffle(order)
    for e in order:
        trial_set = [k for k in cur if k != e]
        if rank_mod_T(trial_set) == 13: cur = trial_set
    sizes.append(len(cur))
print(f'subconjuntos minimales de aristas que conservan los 13 bits (20 eliminaciones voraces): tamaños {sorted(sizes)}')
