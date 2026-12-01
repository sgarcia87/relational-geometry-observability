# Fase XVIII (Claude): ¿selecciona la información una dimensión?
# Máxima entropía gaussiana con restricciones locales (Dempster 1972, selección de covarianza):
#   Σ_ii = 1, Σ_ij = ρ en las aristas de un grafo G; el resto libre. La solución tiene precisión K = Σ⁻¹ con soporte en G.
# Preguntas:
#   (1) ¿Qué dimensión tiene la geometría de correlaciones resultante? (rango de Schoenberg frente a dimensión de escala)
#   (2) Si además se deja que la entropía elija G entre grafos 6-regulares bipartitos de igual tamaño,
#       ¿prefiere una dimensión finita (1D, 2D, 3D) o un expansor (dimensión infinita)?
import numpy as np, networkx as nx, json
from itertools import product

def torus(shape, jumps):
    nodes = list(product(*[range(L) for L in shape])); idx = {v: i for i, v in enumerate(nodes)}
    E = set()
    for v in nodes:
        for s in jumps:
            w = tuple((p + q) % L for p, q, L in zip(v, s, shape))
            i, j = idx[v], idx[w]
            if i != j: E.add((min(i, j), max(i, j)))
    return len(nodes), sorted(E)

def random_bipartite_regular(m, k, seed, swaps_per_edge=30):
    # parte de un grafo bipartito circulante y aplica intercambios dobles que conservan grados y bipartición
    rng = np.random.default_rng(seed); h = m // 2
    E = {(p, h + (p + j) % h) for p in range(h) for j in range(k)}; El = sorted(E)
    for _ in range(swaps_per_edge * len(El)):
        x, y = rng.integers(len(El), size=2)
        (a1, b1), (a2, b2) = El[x], El[y]
        if a1 == a2 or b1 == b2 or (a1, b2) in E or (a2, b1) in E: continue
        E -= {(a1, b1), (a2, b2)}; E |= {(a1, b2), (a2, b1)}; El[x] = (a1, b2); El[y] = (a2, b1)
    return m, sorted(E)

def maxent(m, E, rho, tol=1e-12, maxit=100):
    # Newton sobre el dual: min_K −log det K + tr(K S0), con K soportada en la diagonal y en G.
    a = np.array(list(range(m)) + [i for i, j in E]); b = np.array(list(range(m)) + [j for i, j in E])
    w = np.array([0.5] * m + [1.0] * len(E)); s0 = np.array([1.0] * m + [rho] * len(E))
    def build(th):
        K = np.zeros((m, m)); K[a[m:], b[m:]] = th[m:]; K[b[m:], a[m:]] = th[m:]; K[a[:m], a[:m]] = th[:m]; return K
    def f(K): return -np.linalg.slogdet(K)[1] + np.trace(K) + 2 * rho * K[a[m:], b[m:]].sum()
    th = np.concatenate([np.ones(m), np.zeros(len(E))])
    for it in range(maxit):
        K = build(th); S = np.linalg.inv(K)
        err = np.abs(S[a, b] - s0).max()
        if err < tol: break
        g = 2 * w * (s0 - S[a, b])
        H = 2 * np.outer(w, w) * (S[np.ix_(a, a)] * S[np.ix_(b, b)] + S[np.ix_(a, b)] * S[np.ix_(b, a)])
        step = np.linalg.solve(H, -g); t = 1.0; f0 = f(K)
        while t > 1e-12:
            Kn = build(th + t * step)
            try:
                np.linalg.cholesky(Kn)
                if f(Kn) <= f0 + 1e-4 * t * (g @ step): break
            except np.linalg.LinAlgError: pass
            t /= 2
        th = th + t * step
    K = build(th); S = np.linalg.inv(K)
    err = np.abs(S[a, b] - s0).max()
    sign, logdet = np.linalg.slogdet(S); assert sign > 0
    return S, K, logdet / (2 * m), err, it + 1

def ball_growth(m, E, rmax=4):
    G = nx.Graph(); G.add_nodes_from(range(m)); G.add_edges_from(E)
    d = nx.single_source_shortest_path_length(G, 0)
    return [sum(1 for v in d.values() if v <= r) for r in range(1, rmax + 1)]

def four_cycles_per_node(m, E):
    A = np.zeros((m, m))
    for i, j in E: A[i, j] = A[j, i] = 1
    A2 = A @ A; k = A.sum(1)
    c4 = (np.trace(A2 @ A2) - 2 * (k**2).sum() + k.sum()) / 8   # caminos cerrados de 4 = 8·C4 + 2Σk² − Σk
    return 4 * c4 / m

def rank_B(S, tol=1e-9):
    m = len(S); J = np.eye(m) - np.ones((m, m)) / m
    return int((np.linalg.eigvalsh(J @ S @ J) > tol).sum())

if __name__ == '__main__':
    m = 216; k = 6
    graphs = {
        '1D  circulante C216(1,3,5)': (m, sorted({(min(i, (i + s) % m), max(i, (i + s) % m)) for i in range(m) for s in (1, 3, 5)})),
        '2D  toro 12x18, saltos (1,0),(0,1),(2,1)': torus((12, 18), [(1, 0), (-1, 0), (0, 1), (0, -1), (2, 1), (-2, -1)]),
        '3D  toro 6x6x6 cubico': torus((6, 6, 6), [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]),
    }
    for s in range(4): graphs[f'exp aleatorio bipartito 6-regular #{s}'] = random_bipartite_regular(m, k, 100 + s)
    res = {}
    for rho in (0.05, 0.10, 0.15):
        print(f'\nrho = {rho}')
        for name, (n, E) in graphs.items():
            G = nx.Graph(); G.add_edges_from(E)
            assert n == m and len(E) == m * k // 2 and all(d == k for _, d in G.degree()) and nx.is_bipartite(G) and nx.is_connected(G)
            S, K, h, err, it = maxent(m, E, rho)
            row = dict(h=h, err=err, it=it, rankB=rank_B(S), balls=ball_growth(m, E), c4=four_cycles_per_node(m, E))
            res[(rho, name)] = row
            print(f'  {name:42s} h = {h:+.10f}  4-ciclos/vertice {row["c4"]:5.2f}  bolas N(1..4) {row["balls"]}  '
                  f'rango B {row["rankB"]}  err {err:.1e}  iter {it}', flush=True)
    # comprobación cruzada: ansatz simétrico K = αI − βA en el toro 3D (vértice- y arista-transitivo)
    n, E = graphs['3D  toro 6x6x6 cubico']; A = np.zeros((n, n))
    for i, j in E: A[i, j] = A[j, i] = 1
    lam = np.linalg.eigvalsh(A)
    def eqs(p, rho):
        al, be = p; g = 1 / (al - be * lam)
        return np.array([g.mean() - 1, (lam * g).mean() / k - rho])
    for rho in (0.05, 0.10, 0.15):
        p = np.array([1.0, rho])
        for _ in range(60):
            fv = eqs(p, rho); Jm = np.zeros((2, 2)); hh = 1e-7
            for t in range(2):
                q = p.copy(); q[t] += hh; Jm[:, t] = (eqs(q, rho) - fv) / hh
            p = p - np.linalg.solve(Jm, fv)
        h_sym = -np.log(p[0] - p[1] * lam).sum() / (2 * n)
        print(f'  ansatz simetrico 3D, rho={rho}: h = {h_sym:+.10f}  (Newton general: {res[(rho, "3D  toro 6x6x6 cubico")]["h"]:+.10f})')
    json.dump({f'{r}|{nm}': v for (r, nm), v in res.items()}, open('results_xviii.json', 'w'), indent=1, default=float)
