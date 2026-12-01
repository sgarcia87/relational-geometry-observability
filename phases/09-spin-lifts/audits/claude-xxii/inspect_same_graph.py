# Inspección de las clases con el MISMO grafo subyacente: ¿qué relaciona las signaturas no equivalentes con igual entropía?
import itertools, networkx as nx, warnings
warnings.filterwarnings('ignore')
src = open('censo_xx_exacto.py').read(); ns = {}
exec(src[:src.index("print(f'signaturas")], ns)
classes, equivalent, series_F = ns['classes'], ns['equivalent'], ns['series_F']
for key, mem in classes.items():
    reps = []
    for G, s, n in mem:
        if not any(nx.faster_could_be_isomorphic(G, H) and equivalent(G, s, H, t) for H, t, _ in reps): reps.append((G, s, n))
    if len(reps) < 2 or not all(nx.is_isomorphic(reps[0][0], G) for G, _, _ in reps): continue
    n = reps[0][2]
    (G1, s1, _), (G2, s2, _) = reps[0], reps[1]
    neg = {e: -v for e, v in s1.items()}
    F1, F2 = series_F(n, s1, 10), series_F(n, s2, 10)
    odd_zero = all(F1[k] == 0 for k in range(1, 11, 2))
    print(f'n={n}, m={key[0]}: ¿s₂ ≈ −s₁ (negación global)? {equivalent(G1, neg, G2, s2)};  ¿coeficientes impares de F nulos? {odd_zero};  '
          f'bipartito {nx.is_bipartite(G1)};  F₁ = F₂ hasta orden 10: {F1 == F2}')

# ¿Igualdad exacta? Máxima entropía numérica a ρ grande (0,2 y 0,3) para los casos de igual serie hasta orden 10
import numpy as np
from itertools import combinations
def maxent_logdet(n, E, x, iters=100):
    Es = {tuple(sorted(e)): v for e, v in zip(E, x)}; free = [(i, j) for i, j in combinations(range(n), 2) if (i, j) not in Es]
    S = np.eye(n)
    for (i, j), v in Es.items(): S[i, j] = S[j, i] = v
    for _ in range(iters):
        K = np.linalg.inv(S)
        if not free: break
        F = np.array([K[i, j] for i, j in free])
        if np.abs(F).max() < 1e-15: break
        Jm = np.array([[-(K[i, k] * K[l, j] + K[i, l] * K[k, j]) for (k, l) in free] for (i, j) in free])
        dx = np.linalg.solve(Jm, -F)
        for (i, j), d in zip(free, dx): S[i, j] += d; S[j, i] += d
    return np.linalg.slogdet(S)[1] if np.linalg.eigvalsh(S).min() > 0 else float('nan')
print('\nF numérica a ρ = 0,2 y 0,3 (todas las clases no equivalentes del mismo grafo):')
for key, mem in classes.items():
    reps = []
    for G, s, n in mem:
        if not any(nx.faster_could_be_isomorphic(G, H) and equivalent(G, s, H, t) for H, t, _ in reps): reps.append((G, s, n))
    if len(reps) < 2 or not all(nx.is_isomorphic(reps[0][0], G) for G, _, _ in reps): continue
    out = []
    for rho in (0.2, 0.3):
        vals = [maxent_logdet(n, list(s), [rho * v for v in s.values()]) for _, s, n in reps]
        out.append(f'ρ={rho}: dispersión {max(vals) - min(vals):.1e}')
    print(f'   n={reps[0][2]}, m={key[0]}: ' + '; '.join(out))
