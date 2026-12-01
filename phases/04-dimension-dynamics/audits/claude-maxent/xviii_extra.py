# Complementos de XVIII: (a) grafos con muchos ciclos cortos (bloques K6,6), (b) escala ρ⁴·(4-ciclos),
# (c) ¿recupera el observador el grafo G solo con las correlaciones etiquetadas? (6 socios más correlacionados)
import importlib.util, numpy as np, networkx as nx
spec = importlib.util.spec_from_file_location('x', 'xviii_maxent.py'); x = importlib.util.module_from_spec(spec); spec.loader.exec_module(x)
m, k = 216, 6
def k66_blocks(ring=False):
    E = set()
    for blk in range(m // 12):
        o = 12 * blk
        E |= {(o + i, o + 6 + j) for i in range(6) for j in range(6)}
    if ring:  # quita la arista (o+0, o+6) de cada bloque y une bloques en anillo: (o+0) – (o'+6)
        nb = m // 12
        for blk in range(nb):
            o, o2 = 12 * blk, 12 * ((blk + 1) % nb)
            E.discard((o, o + 6)); E.add((o, o2 + 6))
    return m, sorted(E)
G = {
 '1D  circulante C216(1,3,5)': (m, sorted({(min(i, (i + s) % m), max(i, (i + s) % m)) for i in range(m) for s in (1, 3, 5)})),
 '3D  toro 6x6x6': x.torus((6, 6, 6), [(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)]),
 'expansor bipartito #0': x.random_bipartite_regular(m, k, 100),
 '18 bloques K6,6 disjuntos (dim 0)': k66_blocks(False),
 'anillo de 18 bloques K6,6 (conexo)': k66_blocks(True),
}
for name, (n, E) in G.items():
    g = nx.Graph(); g.add_nodes_from(range(n)); g.add_edges_from(E)
    assert all(d == k for _, d in g.degree()) and nx.is_bipartite(g)
print('(a) entropía por sitio h a ρ fijo (6-regulares, bipartitos, 216 nodos)')
for rho in (0.10, 0.15):
    for name, (n, E) in G.items():
        S, K, h, err, it = x.maxent(n, E, rho)
        g = nx.Graph(); g.add_nodes_from(range(n)); g.add_edges_from(E)
        print(f'  ρ={rho}  {name:36s} h = {h:+.7f}  4-ciclos/vértice {x.four_cycles_per_node(n, E):6.2f}  conexo {nx.is_connected(g)}  err {err:.0e}')
print('\n(b) Δh frente a ρ⁴·Δ(4-ciclos/vértice), respecto del expansor')
for rho in (0.01, 0.02, 0.04):
    hs = {nm: x.maxent(n, E, rho)[2] for nm, (n, E) in G.items() if not nm.startswith('18')}
    c4 = {nm: x.four_cycles_per_node(n, E) for nm, (n, E) in G.items()}
    ref = 'expansor bipartito #0'
    print(f'  ρ={rho}: ' + '; '.join(f'{nm.split()[0]} {(hs[nm]-hs[ref])/(rho**4*(c4[nm]-c4[ref])):.4f}' for nm in hs if nm != ref))
print('\n(c) recuperación de G desde las correlaciones etiquetadas (6 socios con mayor Σ_ij), ρ = 0.15')
for name, (n, E) in G.items():
    S = x.maxent(n, E, 0.15)[0]; Es = set(E); hit = 0
    for i in range(n):
        order = np.argsort(-S[i]); top = [j for j in order if j != i][:6]
        hit += sum((min(i, j), max(i, j)) in Es for j in top)
    print(f'  {name:36s} aciertos {hit}/{6*n}; segunda correlación máxima fuera de G = {max(S[i,j] for i in range(n) for j in range(i+1,n) if (i,j) not in Es):.4f}')
