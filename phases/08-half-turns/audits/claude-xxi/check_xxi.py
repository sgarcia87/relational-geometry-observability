# Auditoría independiente de la fase XXI (semigiros, holonomía matricial) — Claude. Código propio.
import numpy as np, networkx as nx, math, itertools
from scipy.spatial.transform import Rotation as Rot

def half_turn(v):
    v = np.asarray(v, float); v = v / np.linalg.norm(v); return 2 * np.outer(v, v) - np.eye(3)
def is_planar_half_turn(M, tol=1e-9):
    ev = np.sort(np.linalg.eigvalsh((M + M.T) / 2))
    return np.allclose(M, M.T, atol=tol) and np.allclose(M @ M, np.eye(len(M)), atol=tol) and abs(np.trace(M) - (len(M) - 4)) < tol

# ---------- máxima entropía por bloques: Newton dual con soporte arbitrario ----------
def maxent_block(N, spec, tol=1e-12, maxit=200):
    """spec: dict {(a,b): valor} con a ≤ b (posiciones escalares prescritas, incluida la diagonal).
    Devuelve (log det Σ, Σ, convergió)."""
    pos = sorted(spec); a = np.array([p[0] for p in pos]); b = np.array([p[1] for p in pos])
    diag = a == b; w = np.where(diag, 0.5, 1.0); s0 = np.array([spec[p] for p in pos])
    def build(th):
        K = np.zeros((N, N)); K[a, b] = th; K[b, a] = th; return K
    th = np.where(diag, 1.0, 0.0)
    def f(K): return -np.linalg.slogdet(K)[1] + np.sum(w * 2 * th_of(K) * s0)
    def th_of(K): return K[a, b]
    for it in range(maxit):
        K = build(th); S = np.linalg.inv(K); r = S[a, b] - s0
        if np.abs(r).max() < tol: return np.linalg.slogdet(S)[1], S, True
        g = 2 * w * (s0 - S[a, b])
        H = 2 * np.outer(w, w) * (S[np.ix_(a, a)] * S[np.ix_(b, b)] + S[np.ix_(a, b)] * S[np.ix_(b, a)])
        step = np.linalg.solve(H, -g); t = 1.0; f0 = -np.linalg.slogdet(K)[1] + np.sum(2 * w * th * s0)
        while t > 1e-14:
            Kn = build(th + t * step)
            try:
                np.linalg.cholesky(Kn)
                if -np.linalg.slogdet(Kn)[1] + np.sum(2 * w * (th + t * step) * s0) <= f0 + 1e-4 * t * (g @ step): break
            except np.linalg.LinAlgError: pass
            t /= 2
        if t <= 1e-14:
            return (np.linalg.slogdet(S)[1], S, True) if np.abs(r).max() < 1e-10 else (None, None, False)
        th = th + t * step
    K = build(th); S = np.linalg.inv(K); r = S[a, b] - s0
    return (np.linalg.slogdet(S)[1], S, True) if np.abs(r).max() < 1e-10 else (None, None, False)

def block_spec(n, d, E, U, rho):
    spec = {}
    for i in range(n):
        for p in range(d):
            for q in range(p, d): spec[(i*d+p, i*d+q)] = 1.0 if p == q else 0.0
    for (i, j), M in zip(E, U):
        if i > j: i, j, M = j, i, M.T
        for p in range(d):
            for q in range(d): spec[(i*d+p, j*d+q)] = rho * M[p, q]
    return spec

print('1. Teorema M(d): búsqueda exhaustiva de familias de 2-subconjuntos que se cortan en exactamente un elemento')
for d in range(2, 9):
    subs = list(itertools.combinations(range(d), 2)); best = 0
    # clique máxima en el grafo «se cortan en un elemento» (exacto con networkx)
    G = nx.Graph(); G.add_nodes_from(subs)
    G.add_edges_from((s, t) for s, t in itertools.combinations(subs, 2) if len(set(s) & set(t)) == 1)
    best = max((len(c) for c in nx.find_cliques(G)), default=1) if subs else 0
    print(f'   d={d}: M(d) = {best + 1}' + ('   ← única dimensión con M(d) > d' if best + 1 > d else ''))

print('\n2. Producto de tres semigiros: tr H = 4·det Gram(a,b,c) − 1, y la ambigüedad es el signo de (a·b)(b·c)(c·a)')
rng = np.random.default_rng(3); err = 0
for _ in range(2000):
    a, b, c = (v / np.linalg.norm(v) for v in rng.normal(size=(3, 3)))
    H = half_turn(c) @ half_turn(b) @ half_turn(a); G = np.array([a, b, c]) @ np.array([a, b, c]).T
    err = max(err, abs(np.trace(H) - (4 * np.linalg.det(G) - 1)))
    cab, cbc, cca = a @ b, b @ c, c @ a
    err = max(err, abs(np.linalg.det(G) - (1 - cab**2 - cbc**2 - cca**2 + 2 * cab * cbc * cca)))
print(f'   2000 ternas aleatorias: error máximo {err:.1e} (det Gram = 1 − Σcos² + 2·cos·cos·cos)')
a, b, cp, cm = (1, 1, 0), (1, 0, 1), (0, 1, 1), (0, 1, -1)
for name, c in (('c₊', cp), ('c₋', cm)):
    u = [np.array(v) / np.linalg.norm(v) for v in (a, b, c)]
    H = half_turn(c) @ half_turn(b) @ half_turn(a); ang = math.degrees(math.acos(max(-1, min(1, (np.trace(H) - 1) / 2))))
    sgn = np.sign((u[0] @ u[1]) * (u[1] @ u[2]) * (u[2] @ u[0]))
    print(f'   terna con {name}: |cosenos| = {[round(abs(x),3) for x in (u[0]@u[1], u[1]@u[2], u[2]@u[0])]}, signo del producto {int(sgn):+d}, '
          f'tr(R_iR_j) = {[round(np.trace(half_turn(x) @ half_turn(y)), 6) for x, y in ((a, b), (b, c), (c, a))]}, holonomía {ang:.1f}°')
# enumeración de GPT (9 ejes): ¿el signo del producto de cosenos separa exactamente la firma ambigua?
axes = [(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,-1,0),(1,0,1),(1,0,-1),(0,1,1),(0,1,-1)]
sig = {}
for x, y, z in itertools.product(axes, repeat=3):
    u = [np.array(v) / np.linalg.norm(v) for v in (x, y, z)]
    H = half_turn(z) @ half_turn(y) @ half_turn(x)
    key = tuple(round(np.trace(half_turn(p) @ half_turn(q)), 9) for p, q in ((x, y), (y, z), (z, x)))
    sgn = int(np.sign(round((u[0]@u[1]) * (u[1]@u[2]) * (u[2]@u[0]), 12)))
    sig.setdefault(key, set()).add((round(np.trace(H), 9), sgn))
amb = {k: v for k, v in sig.items() if len({t for t, _ in v}) > 1}
print(f'   729 ternas: {len(sig)} firmas de trazas por pares; ambiguas: {list(amb)} → (tr H, signo): {sorted(next(iter(amb.values())))}')

print('\n3. Umbral ρ_max = cos(π/n)/cos((π−θ)/n) en ciclos de transportes SO(3) con calibración NO uniforme (máxima entropía por bloques)')
def cycle_with_holonomy(n, theta, rng):
    U = [Rot.random(random_state=rng.integers(1e9)).as_matrix() for _ in range(n - 1)]
    P = np.eye(3)
    for M in U: P = P @ M
    target = Rot.from_rotvec(theta * np.array([0.3, -0.5, 0.81]) / np.linalg.norm([0.3, -0.5, 0.81])).as_matrix()
    U.append(P.T @ target)  # producto ordenado = target
    return U
for n in (3, 4, 5, 7):
    for theta_deg in (0, 60, 120, 180):
        th = math.radians(theta_deg); rmax = math.cos(math.pi / n) / math.cos((math.pi - th) / n)
        E = [(i, (i + 1) % n) for i in range(n)]; U = cycle_with_holonomy(n, th, rng)
        res = []
        for fac in (0.995, 1.005):
            r = fac * rmax
            if r >= 1: res.append('—'); continue
            ld, S, ok = maxent_block(3 * n, block_spec(n, 3, E, U, r))
            res.append('factible' if ok and np.linalg.eigvalsh(S).min() > 0 else 'no factible')
        print(f'   n={n}, θ={theta_deg:3d}°: ρ_max = {rmax:.6f}; 0,995·ρ_max: {res[0]}; 1,005·ρ_max: {res[1]}')

print('\n4. Corrección matricial F − Z = −ρ^(2g−2)·Σ‖S_e‖²_F con rotaciones aleatorias')
def Z_matrix(n, d, E, U, rho):
    arcs = [(i, j, M) for (i, j), M in zip(E, U)] + [(j, i, M.T) for (i, j), M in zip(E, U)]
    N = len(arcs) * d; B = np.zeros((N, N))
    for p, (a_, b_, _) in enumerate(arcs):
        for q, (c_, e_, M) in enumerate(arcs):
            if c_ == b_ and e_ != a_: B[p*d:(p+1)*d, q*d:(q+1)*d] = M
    return len(E) * d * math.log(1 - rho * rho) - np.linalg.slogdet(np.eye(N) - rho * B)[1]
def S_norms(n, E, U, g):
    trans = {}
    for (i, j), M in zip(E, U): trans[(i, j)] = M; trans[(j, i)] = M.T
    G = nx.Graph(); G.add_edges_from(E); tot = 0.0
    for (i, j) in E:
        H = G.copy(); H.remove_edge(i, j); S = np.zeros((3, 3))
        for path in nx.all_simple_paths(H, i, j, cutoff=g - 1):
            if len(path) - 1 != g - 1: continue
            P = np.eye(3)
            for x, y in zip(path, path[1:]): P = P @ trans[(x, y)]
            S += P
        tot += np.sum(S * S)
    return tot
for name, G in (('triángulo', nx.cycle_graph(3)), ('K4', nx.complete_graph(4)), ('C4', nx.cycle_graph(4)), ('K2,3', nx.complete_bipartite_graph(2, 3))):
    G = nx.convert_node_labels_to_integers(G); n = G.number_of_nodes(); E = list(G.edges()); g = nx.girth(G)
    U = [Rot.random(random_state=rng.integers(1e9)).as_matrix() for _ in E]
    pred = -S_norms(n, E, U, g); vals = []
    for r in (0.02, 0.01):
        ld, S, ok = maxent_block(3 * n, block_spec(n, 3, E, U, r)); assert ok
        vals.append((ld - Z_matrix(n, 3, E, U, r)) / r**(2 * g - 2))
    print(f'   {name:9s} g={g}: predicho {pred:9.4f};  medido ρ=0,02: {vals[0]:9.4f}, ρ=0,01: {vals[1]:9.4f}')
# triángulo: fórmula cerrada del determinante
th = 1.1; Ht = Rot.from_rotvec([0, 0, th]).as_matrix(); r = 0.3
Sig = np.block([[np.eye(3), r*np.eye(3), r*Ht.T], [r*np.eye(3), np.eye(3), r*np.eye(3)], [r*Ht, r*np.eye(3), np.eye(3)]])
print(f'   triángulo, det cerrado (1−3ρ²+2ρ³)(1−3ρ²+2ρ³cosθ)²: |diferencia| = {abs(np.linalg.det(Sig) - (1-3*r*r+2*r**3)*(1-3*r*r+2*r**3*math.cos(th))**2):.1e}')
