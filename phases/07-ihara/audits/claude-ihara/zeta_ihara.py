# Exploración: entropía de máxima información (XVIII–XIX) frente a la función zeta de Ihara del grafo.
# Identidad conocida (Ihara–Bass multivariante; Watanabe–Fukumizu 2009): con K_B = I + D̂ − Â, Â_ij = ρ/(1−ρ²), D̂_ii = d_i ρ²/(1−ρ²),
#   −log det K_B = m·log(1 − ρ²) + log ζ_G(ρ),   log ζ_G(u) = −log det(I − u·B_Hashimoto) = Σ_ℓ N_ℓ u^ℓ / ℓ.
# K_B es la precisión «de Bethe» (exacta en árboles). La máxima entropía de Dempster NO es K_B en grafos con ciclos.
# Aquí se mide cuánto difieren y a qué orden.
import numpy as np, networkx as nx, sys, math, importlib.util
from itertools import combinations
spec = importlib.util.spec_from_file_location('x', sys.argv[1]); X = importlib.util.module_from_spec(spec); spec.loader.exec_module(X)

def hashimoto(n, E):
    arcs = [(u, v) for u, v in E] + [(v, u) for u, v in E]; idx = {a: i for i, a in enumerate(arcs)}
    B = np.zeros((len(arcs), len(arcs)))
    for (u, v), i in idx.items():
        for w in range(n):
            if (v, w) in idx and w != u: B[i, idx[(v, w)]] = 1
    return B
def log_zeta(B, u): return -np.linalg.slogdet(np.eye(len(B)) - u * B)[1]
def ihara_bass(n, E, u):
    A = np.zeros((n, n))
    for i, j in E: A[i, j] = A[j, i] = 1
    D = np.diag(A.sum(1)); m = len(E)
    return -((m - n) * math.log(1 - u * u) + np.linalg.slogdet(np.eye(n) - u * A + u * u * (D - np.eye(n)))[1])
def maxent_logdet(n, E, rho):  # Newton primal (pequeños) o dual (grandes)
    if n <= 20:
        Es = {tuple(sorted(e)) for e in E}; free = [(i, j) for i, j in combinations(range(n), 2) if (i, j) not in Es]
        S = np.eye(n)
        for i, j in Es: S[i, j] = S[j, i] = rho
        for _ in range(60):
            K = np.linalg.inv(S); F = np.array([K[i, j] for i, j in free]) if free else np.zeros(0)
            if not free or np.abs(F).max() < 1e-17: break
            Jm = np.array([[-(K[i, k] * K[l, j] + K[i, l] * K[k, j]) for (k, l) in free] for (i, j) in free])
            dx = np.linalg.solve(Jm, -F)
            for (i, j), d in zip(free, dx): S[i, j] += d; S[j, i] += d
        return np.linalg.slogdet(S)[1]
    return 2 * n * X.maxent(n, E, rho)[2]

def edges_of(G): return [tuple(sorted(e)) for e in G.edges()]
small = {
    'C4': nx.cycle_graph(4), 'C6': nx.cycle_graph(6), 'C8': nx.cycle_graph(8), 'triángulo C3': nx.cycle_graph(3),
    'K2,3 (theta)': nx.complete_bipartite_graph(2, 3), 'K3,3': nx.complete_bipartite_graph(3, 3),
    'cubo Q3': nx.hypercube_graph(3), 'Petersen (cintura 5)': nx.petersen_graph(),
}
print('1. Comprobación de Ihara–Bass: −log det(I − uB) frente a la fórmula de determinante n×n (u = 0,15)')
for name, G in small.items():
    G = nx.convert_node_labels_to_integers(G); n = G.number_of_nodes(); E = edges_of(G); B = hashimoto(n, E)
    print(f'   {name:22s} |diferencia| = {abs(log_zeta(B, 0.15) - ihara_bass(n, E, 0.15)):.1e}')

print('\n2. R(ρ) = log det Σ_maxent − [m log(1−ρ²) + log ζ(ρ)]: ¿a qué orden empieza la discrepancia?')
for name, G in small.items():
    G = nx.convert_node_labels_to_integers(G); n = G.number_of_nodes(); E = edges_of(G); m = len(E); B = hashimoto(n, E)
    rows = []
    for rho in (0.08, 0.04, 0.02):
        R = maxent_logdet(n, E, rho) - (m * math.log(1 - rho * rho) + log_zeta(B, rho)); rows.append((rho, R))
    (r1, R1), (r2, R2), (r3, R3) = rows
    order = math.log(abs(R2 / R3)) / math.log(r2 / r3) if R3 != 0 else float('nan')
    girth = nx.girth(G)
    zl = log_zeta(B, 0.02)
    print(f'   {name:22s} cintura {girth}: R(0,02) = {R3:+.3e}  (log ζ(0,02) = {zl:.3e});  orden aparente de R ≈ {order:.2f};  R/ρ^(2g−2) = {R3/0.02**(2*girth-2):+.3f}')

print('\n3. Familia de XVIII (216 nodos, 6-regulares, bipartitos), ρ = 0,15 y 0,10: entropía por sitio exacta frente a la de Bethe–zeta')
m, k = 216, 6
fam = {
    '1D circulante': (m, sorted({(min(i, (i + s) % m), max(i, (i + s) % m)) for i in range(m) for s in (1, 3, 5)})),
    '2D toro': X.torus((12, 18), [(1, 0), (-1, 0), (0, 1), (0, -1), (2, 1), (-2, -1)]),
    '3D toro': X.torus((6, 6, 6), [(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)]),
    'expansor #0': X.random_bipartite_regular(m, k, 100),
}
for rho in (0.10, 0.15):
    for name, (n, E) in fam.items():
        B = hashimoto(n, E); hz = (len(E) * math.log(1 - rho**2) + log_zeta(B, rho)) / (2 * n); hm = maxent_logdet(n, E, rho) / (2 * n)
        print(f'   ρ={rho}  {name:14s} h_maxent = {hm:+.7f}   h_Bethe-zeta = {hz:+.7f}   diferencia {hm-hz:+.2e}')
print('\n4. Primos del grafo (ciclos primitivos no retrocedentes, con orientación) por vértice, y segundo autovalor')
def mobius(n):
    r, p, x = 1, 2, n
    while p * p <= x:
        if x % p == 0:
            x //= p
            if x % p == 0: return 0
            r = -r
        p += 1
    return -r if x > 1 else r
for name, (n, E) in fam.items():
    B = hashimoto(n, E); N = {}; P = np.eye(len(B))
    for l in range(1, 9): P = P @ B; N[l] = np.trace(P)
    primes = {l: sum(mobius(l // d) * N[d] for d in range(1, l + 1) if l % d == 0) / l for l in (4, 6, 8)}
    A = nx.to_numpy_array(nx.Graph(E)); ev = np.sort(np.abs(np.linalg.eigvalsh(A)))[::-1]
    lam2 = ev[2] if abs(ev[1] - k) < 1e-9 else ev[1]   # bipartito: se excluyen ±k
    print(f'   {name:14s} primos/vértice de longitud 4, 6, 8: {primes[4]/n:.2f}, {primes[6]/n:.2f}, {primes[8]/n:.2f};  '
          f'|λ| no trivial máx = {lam2:.3f} (cota de Ramanujan 2√5 = {2*math.sqrt(5):.3f})')
