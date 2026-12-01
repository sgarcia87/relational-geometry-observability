# Auditoría independiente de la fase XIX (GPT) y contribución — Claude. Código propio.
import numpy as np, networkx as nx, sys, math, importlib.util
from itertools import combinations, product
from collections import Counter
from scipy.special import ive
spec = importlib.util.spec_from_file_location('x', sys.argv[1]); X = importlib.util.module_from_spec(spec); spec.loader.exec_module(X)


def maxent_primal(n, E, rho, iters=50):
    # Newton primal sobre las entradas libres de Σ (pares no adyacentes): condición de Dempster (Σ⁻¹)_ij = 0
    Es = {tuple(sorted(e)) for e in E}
    free = [(i, j) for i, j in combinations(range(n), 2) if (i, j) not in Es]
    S = np.eye(n)
    for i, j in Es: S[i, j] = S[j, i] = rho
    for _ in range(iters):
        K = np.linalg.inv(S)
        F = np.array([K[i, j] for i, j in free])
        if not free or np.abs(F).max() < 1e-17: break
        Jm = np.array([[-(K[i, k] * K[l, j] + K[i, l] * K[k, j]) for (k, l) in free] for (i, j) in free])
        dx = np.linalg.solve(Jm, -F)
        for (i, j), d in zip(free, dx): S[i, j] += d; S[j, i] += d
    return np.linalg.slogdet(S)[1], (np.abs(F).max() if free else 0.0)

def c4_brute(n, E):
    Es = set(E) | {(j, i) for i, j in E}; cnt = 0
    for S in combinations(range(n), 4):
        a, b, c, d = S
        for cyc in ((a, b, c, d), (a, b, d, c), (a, c, b, d)):
            if all((cyc[k], cyc[(k + 1) % 4]) in Es for k in range(4)): cnt += 1
    return cnt

print('1. log det Σ = −mρ² + (2c4 − m/2)ρ⁴ + O(ρ⁶): 512 grafos bipartitos 3+3, Newton propio + extrapolación de Richardson')
pairs = [(i, j) for i in range(3) for j in range(3, 6)]; worst = 0.0; worst2 = 0.0
for mask in range(512):
    E = [pairs[k] for k in range(9) if mask >> k & 1]; m = len(E); c4 = c4_brute(6, E)
    coef = {}
    for r in (0.02, 0.01):
        ld, err = maxent_primal(6, E, r)
        coef[r] = (ld + m * r * r) / r**4
        worst2 = max(worst2, abs(ld - (-m * r * r + (2 * c4 - m / 2) * r**4)))
    rich = (4 * coef[0.01] - coef[0.02]) / 3
    worst = max(worst, abs(rich - (2 * c4 - m / 2)))
print(f'   |coef. extrapolado − (2c4 − m/2)| máx = {worst:.2e};  |log det − expansión| máx (ρ ≤ 0,02) = {worst2:.2e}')
for name, (n, E) in {'triángulo (no bipartito)': (3, [(0, 1), (1, 2), (0, 2)])}.items():
    r = 0.01; ld = maxent_primal(n, E, r)[0]
    print(f'   control fuera del alcance, {name}: (log det + mρ²)/ρ³ = {(ld + 3*r*r)/r**3:.4f}  (término ρ³ presente; la fórmula es solo para bipartitos)')

print('\n2. Contribución de un ciclo aislado de longitud ℓ: log det(C_ℓ) − ℓ·log(1 − ρ²) frente a 2ρ^ℓ')
for l in (4, 6, 8, 10):
    E = [(i, (i + 1) % l) if i < (i + 1) % l else ((i + 1) % l, i) for i in range(l)]
    out = []
    for r in (0.2, 0.1, 0.05):
        ld = maxent_primal(l, E, r)[0]
        out.append(f'ρ={r}: {(ld - l*math.log(1-r*r))/(2*r**l):.6f}')
    print(f'   ℓ={l:2d}: [Δ log det]/(2ρ^ℓ) → ' + ', '.join(out))

print('\n3. Contribución: entropía de máxima entropía en las tres familias de XIX (misma información local hasta W−1)')
def torus_maxent(sides, rho, iters=60):
    th = [2 * np.pi * np.arange(L) / L for L in sides]
    C = np.meshgrid(*[np.cos(t) for t in th], indexing='ij')   # cos θ_d en la rejilla de Fourier
    p = np.array([1.0, rho, rho, rho])                          # a, b1, b2, b3 ;  κ = a − Σ 2 b_d cos θ_d
    for _ in range(iters):
        kap = p[0] - 2 * (p[1] * C[0] + p[2] * C[1] + p[3] * C[2])
        f = np.array([np.mean(1 / kap) - 1] + [np.mean(C[d] / kap) - rho for d in range(3)])
        if np.abs(f).max() < 1e-15: break
        inv2 = 1 / kap**2
        Jm = np.zeros((4, 4)); base = [np.ones_like(kap)] + list(C)
        for i in range(4):
            Jm[i, 0] = -np.mean(base[i] * inv2)
            for d in range(3): Jm[i, d + 1] = np.mean(2 * C[d] * base[i] * inv2)
        p = p - np.linalg.solve(Jm, f)
    kap = p[0] - 2 * (p[1] * C[0] + p[2] * C[1] + p[3] * C[2])
    return -np.mean(np.log(kap)) / 2, np.abs(f).max()
for W, a in ((6, 2), (6, 3), (10, 4)):
    fam = {'G1 (tubo, 1D)': (W, W, W * a**6), 'G2 (lámina, 2D)': (W, W * a**3, W * a**3), 'G3 (cubo, 3D)': (W * a**2,) * 3}
    for rho in (0.10, 0.15):
        hs = {k: torus_maxent(v, rho) for k, v in fam.items()}
        h3 = hs['G3 (cubo, 3D)'][0]
        print(f'   W={W}, a={a}, N={W**3*a**6}, ρ={rho}: Δh(G1−G3) = {hs["G1 (tubo, 1D)"][0]-h3:+.3e} (pred. 2ρ^W/W = {2*rho**W/W:.3e}); '
              f'Δh(G2−G3) = {hs["G2 (lámina, 2D)"][0]-h3:+.3e} (pred. ρ^W/W = {rho**W/W:.3e}); residuo {max(v[1] for v in hs.values()):.0e}')

print('\n4. Dimensión espectral por la fórmula de imágenes (Bessel), independiente de la suma de autovalores')
def logR_and_deriv(L, t, K=6):
    ks = np.arange(-K, K + 1) * L
    R = sum(ive(abs(k), 2 * t) for k in ks)                     # e^{-2t} I_k(2t)
    dR = sum(ive(abs(k) - 1, 2 * t) + ive(abs(k) + 1, 2 * t) - 2 * ive(abs(k), 2 * t) for k in ks)
    return R, dR
for t in (10.0, 100.0, 1000.0):
    ds = []
    for sides in ((10, 10, 40960), (10, 640, 640), (160, 160, 160)):
        s = 0.0
        for L in sides:
            R, dR = logR_and_deriv(L, t, K=max(2, int(10 * math.sqrt(t) / L) + 2)); s += -2 * t * dR / R
        ds.append(round(s, 6))
    print(f'   t = {t:6.0f}: d_s = {ds}')

print('\n5. Prueba exacta pequeña del teorema de decks (2D, W = 4): C4×C16 frente a C8×C8, N = 64, 4-regulares')
def torus_graph(sides):
    G = nx.grid_graph(dim=list(sides), periodic=True); return nx.convert_node_labels_to_integers(G)
def deck(G, q):
    A = nx.to_numpy_array(G, dtype=np.int8); n = len(A); cnt = Counter()
    for S in combinations(range(n), q):
        sub = A[np.ix_(S, S)]; deg = tuple(sorted(sub.sum(0)))
        cnt[(int(sub.sum()) // 2, deg)] += 1   # para q ≤ 4, (aristas, grados) determina la clase de isomorfismo
    return cnt
G1, G2 = torus_graph((4, 16)), torus_graph((8, 8))
for q in (2, 3, 4):
    d1, d2 = deck(G1, q), deck(G2, q)
    diff = {k: (d1[k], d2[k]) for k in set(d1) | set(d2) if d1[k] != d2[k]}
    print(f'   q={q}: decks iguales: {d1 == d2}' + ('' if d1 == d2 else f'; diferencias {diff}'))
print('   paseos cerrados por vértice de longitud k (3D, W = 6): tori (6,6,24), (6,12,12), (12,12,12)')
for sides in ((6, 6, 24), (6, 12, 12), (12, 12, 12)):
    A = nx.to_scipy_sparse_array(torus_graph(sides), format='csr').astype(np.int64); n = A.shape[0]
    v = np.zeros(n, dtype=np.int64); v[0] = 1; w = v.copy(); walks = []
    for k in range(1, 7): w = A @ w; walks.append(int(w[0]))
    print(f'   {sides}: k=1..6 → {walks}')
