# Auditoría independiente de la fase XX (zeta de Ihara con signo y máxima entropía) — Claude. Código propio.
import numpy as np, networkx as nx, math, random
from fractions import Fraction as Fr
from itertools import combinations, permutations, product
from collections import defaultdict

def maxent_logdet(n, E, x, iters=80):
    Es = {tuple(sorted(e)): v for e, v in zip(E, x)}
    free = [(i, j) for i, j in combinations(range(n), 2) if (i, j) not in Es]
    S = np.eye(n)
    for (i, j), v in Es.items(): S[i, j] = S[j, i] = v
    for _ in range(iters):
        K = np.linalg.inv(S)
        if not free: break
        F = np.array([K[i, j] for i, j in free])
        if np.abs(F).max() < 1e-17: break
        Jm = np.array([[-(K[i, k] * K[l, j] + K[i, l] * K[k, j]) for (k, l) in free] for (i, j) in free])
        dx = np.linalg.solve(Jm, -F)
        for (i, j), d in zip(free, dx): S[i, j] += d; S[j, i] += d
    assert np.linalg.eigvalsh(S).min() > 0
    return np.linalg.slogdet(S)[1]

def nb_matrix(n, E, s, dtype=float):
    arcs = [(u, v, x) for (u, v), x in zip(E, s)] + [(v, u, x) for (u, v), x in zip(E, s)]
    B = np.zeros((len(arcs), len(arcs)), dtype=dtype)
    for i, (a, b, _) in enumerate(arcs):
        for j, (c, d, x) in enumerate(arcs):
            if c == b and d != a: B[i, j] = x
    return B

def Z_of(n, E, s, rho):
    B = nb_matrix(n, E, s)
    return len(E) * math.log(1 - rho * rho) - np.linalg.slogdet(np.eye(len(B)) - rho * B)[1]

def q_and_g(n, E, s):
    # q_e: suma de holonomías de los ciclos simples de longitud mínima que contienen e (enumeración directa con networkx)
    G = nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(E)
    sign = {tuple(sorted(e)): x for e, x in zip(E, s)}
    try: g = nx.girth(G)
    except Exception: g = None
    if g is None or g == math.inf: return None, [0] * len(E)
    q = defaultdict(int)
    for cyc in nx.simple_cycles(G, length_bound=g):
        if len(cyc) != g: continue
        es = [tuple(sorted((cyc[k], cyc[(k + 1) % g]))) for k in range(g)]
        h = math.prod(sign[e] for e in es)
        for e in es: q[e] += h
    return g, [q[tuple(sorted(e))] for e in E]

print('1. Teorema F − Z = −ρ^(2g−2)·Σ q_e² + O(ρ^(2g−1)): grafos con nombre y grafos aleatorios con signo')
cases = {'triángulo': nx.cycle_graph(3), 'diamante': nx.Graph([(0,1),(0,2),(1,2),(1,3),(2,3)]), 'C4': nx.cycle_graph(4),
         'K2,3': nx.complete_bipartite_graph(2, 3), 'K3,3': nx.complete_bipartite_graph(3, 3), 'cubo': nx.hypercube_graph(3),
         'Petersen': nx.petersen_graph(), 'C5': nx.cycle_graph(5)}
rng = random.Random(7)
for k in range(6):
    while True:
        G = nx.gnm_random_graph(8, 12, seed=rng.randrange(10**6))
        if nx.is_connected(G): break
    cases[f'aleatorio con signo #{k}'] = G
for name, G in cases.items():
    G = nx.convert_node_labels_to_integers(G); n = G.number_of_nodes(); E = [tuple(sorted(e)) for e in G.edges()]
    s = [rng.choice((-1, 1)) for _ in E] if 'signo' in name else [1] * len(E)
    g, q = q_and_g(n, E, s); pred = -sum(x * x for x in q)
    r1, r2 = 0.02, 0.01
    c1 = (maxent_logdet(n, E, [r1 * x for x in s]) - Z_of(n, E, s, r1)) / r1**(2 * g - 2)
    c2 = (maxent_logdet(n, E, [r2 * x for x in s]) - Z_of(n, E, s, r2)) / r2**(2 * g - 2)
    print(f'   {name:22s} g={g}: predicho {pred:5d};  medido ρ=0,02: {c1:9.3f}, ρ=0,01: {c2:9.3f}')

print('\n2. Contraejemplo: misma zeta con signo, distinta máxima entropía')
E = [(0,1),(0,2),(0,5),(1,2),(1,3),(1,4),(2,5),(3,4),(3,5),(4,5)]
sA = [1,1,1,-1,1,1,-1,1,-1,-1]; sB = [1,1,1,-1,1,1,1,-1,-1,1]
BA, BB = nb_matrix(6, E, sA, object), nb_matrix(6, E, sB, object)
PA, PB = np.eye(20, dtype=object), np.eye(20, dtype=object); same = True; trA = []
for k in range(1, 21):
    PA, PB = PA @ BA, PB @ BB; same &= int(np.trace(PA)) == int(np.trace(PB)); trA.append(int(np.trace(PA)))
# polinomio det(I − uB) por identidades de Newton con las trazas
e = [Fr(1)]
for k in range(1, 21): e.append(sum((-1)**(i - 1) * e[k - i] * trA[i - 1] for i in range(1, k + 1)) / k)
poly = [((-1)**k) * e[k] for k in range(21)]
stated = {0: 1, 4: 4, 6: -8, 8: 30, 10: -56, 12: 4, 14: -120, 16: 457, 18: -456, 20: 144}
print(f'   trazas de B_s^k iguales para k = 1..20: {same};  polinomio recíproco = el de GPT: {all(poly[k] == stated.get(k, 0) for k in range(21))}')
gA, qA = q_and_g(6, E, sA); gB, qB = q_and_g(6, E, sB)
print(f'   g = {gA}; Σq² A = {sum(x*x for x in qA)}, B = {sum(x*x for x in qB)}')
for r in (0.08, 0.04, 0.02):
    d = maxent_logdet(6, E, [r * x for x in sA]) - maxent_logdet(6, E, [r * x for x in sB])
    print(f'   ρ={r}: (F_A − F_B + 8ρ⁴)/ρ⁶ = {(d + 8*r**4)/r**6:.3f}  (GPT: −40)')
# equivalencia por reetiquetado + conmutación: búsqueda exhaustiva
eq = False; Eset = {e: x for e, x in zip(E, sB)}
for p in permutations(range(6)):
    img = {tuple(sorted((p[u], p[v]))): x for (u, v), x in zip(E, sA)}
    if set(img) != set(Eset): continue
    for g_ in product((-1, 1), repeat=6):
        if all(g_[u] * x * g_[v] == Eset[(u, v)] for (u, v), x in img.items()): eq = True; break
    if eq: break
print(f'   ¿A y B equivalentes por reetiquetado y conmutación? {eq}')

print('\n3. Octaedro con cancelación: todas las q_e = 0, primer residuo −108ρ⁶')
Eo = [(i, j) for i, j in combinations(range(6), 2) if (i, j) not in ((0, 1), (2, 3), (4, 5))]
so = [-1,-1,-1,-1,-1,-1,1,1,-1,1,1,-1]
go, qo = q_and_g(6, Eo, so)
for r in (0.04, 0.02, 0.01):
    print(f'   q = {set(qo)}; ρ={r}: (F − Z)/ρ⁶ = {(maxent_logdet(6, Eo, [r*x for x in so]) - Z_of(6, Eo, so, r))/r**6:.3f}')

print('\n4. Anillo: solución paramétrica de GPT frente a la máxima entropía numérica, y su serie exacta')
for n in (4, 5, 7):
    E = [(i, (i + 1) % n) for i in range(n)]
    for h in (1, -1):
        for t in (0.1, 0.25):
            rho = (t + h * t**(n - 1)) / (1 + h * t**n)
            Fp = n * math.log(1 - t*t) + (n - 2) * math.log(1 - h * t**n) - n * math.log(1 + h * t**n)
            s = [1] * (n - 1) + [h]
            print(f'   n={n}, h={h:+d}, t={t}: ρ={rho:.6f}; |F_paramétrica − F_maxent| = {abs(Fp - maxent_logdet(n, E, [rho*x for x in s])):.1e}')
# serie exacta: invertir ρ(t) y componer, con aritmética de series en Fraction (independiente de la serie matricial de GPT)
def ser_mul(a, b, N): return [sum(a[i] * b[k - i] for i in range(k + 1)) for k in range(N + 1)]
def ser_inv(a, N):  # 1/a, a[0] ≠ 0
    out = [Fr(1) / a[0]] + [Fr(0)] * N
    for k in range(1, N + 1): out[k] = -sum(a[i] * out[k - i] for i in range(1, k + 1)) / a[0]
    return out
def ser_log1p(a, N):  # log(1 + a), a[0] = 0
    out = [Fr(0)] * (N + 1); p = [Fr(1)] + [Fr(0)] * N
    for k in range(1, N + 1):
        p = ser_mul(p, a, N); out = [o + Fr((-1)**(k + 1), k) * x for o, x in zip(out, p)]
    return out
def compose(f, g, N):  # f(g(ρ)), g[0] = 0
    out = [Fr(0)] * (N + 1); p = [Fr(1)] + [Fr(0)] * N
    for k in range(N + 1):
        out = [o + f[k] * x for o, x in zip(out, p)]; p = ser_mul(p, g, N)
    return out
def revert(r, N):  # serie inversa de ρ = r(t), r[1] ≠ 0, por iteración de punto fijo
    t = [Fr(0), Fr(1) / r[1]] + [Fr(0)] * (N - 1)
    for _ in range(N + 1):
        rt = compose(r, t, N); t = [ti + (x - rx) / r[1] for ti, x, rx in zip(t, [Fr(0), Fr(1)] + [Fr(0)] * (N - 1), rt)]
    return t
for n in (4, 5, 6, 7):
    N = 3 * n + 1; Fh = {}
    for h in (1, -1):
        num = [Fr(0)] * (N + 1); num[1] = Fr(1); num[n - 1] += h
        den = [Fr(0)] * (N + 1); den[0] = Fr(1); den[n] += h
        r = ser_mul(num, ser_inv(den, N), N); t = revert(r, N)
        a1 = [Fr(0)] * (N + 1); a1[2] = Fr(-1)                      # log(1 − t²)
        an = [Fr(0)] * (N + 1); an[n] = Fr(-h)                      # log(1 − h tⁿ)
        bn = [Fr(0)] * (N + 1); bn[n] = Fr(h)                       # log(1 + h tⁿ)
        Ft = [n * x + (n - 2) * y - n * z for x, y, z in zip(ser_log1p(a1, N), ser_log1p(an, N), ser_log1p(bn, N))]
        Fh[h] = compose(Ft, t, N)
    d = [x - y for x, y in zip(Fh[1], Fh[-1])]
    print(f'   n={n}: coeficientes no nulos de F₊ − F₋ hasta orden {N}: {[(k, str(c)) for k, c in enumerate(d) if c != 0]}')
