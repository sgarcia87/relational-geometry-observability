# Comprobación numérica independiente del §4: bloques 4×4 de cuaterniones SIN reducción de gauge (matriz 96×96).
import numpy as np, itertools, math, networkx as nx, sys
src = open('check_xxii.py').read(); ns = {}
exec(src[:src.index("print('\\n2.")], ns)   # reconstruye rayos, aristas, árbol, cuerdas, triángulos
exec(src[src.index("Tr = nx.minimum_spanning_tree"):src.index("print(f'   dimensión del espacio plano")], ns)
rays, E, G, chords, null, sq, sq_rows, gen = ns['rays'], ns['E'], ns['G'], ns['chords'], ns['null'], ns['sq'], ns['sq_rows'], ns['gen']
n, m = len(rays), len(E)
# palabra de peso mínimo
best = None
for coeffs in itertools.product((0, 1), repeat=len(null)):
    if not any(coeffs): continue
    x = 0
    for c, b in zip(coeffs, null):
        if c: x ^= b
    w = sum(bin(s & x).count('1') % 2 for s in sq_rows)
    if best is None or w < best[0]: best = (w, x)
w, x = best; cidx = {e: k for k, e in enumerate(chords)}
sign = {e: (-1 if (e in cidx and x >> cidx[e] & 1) else 1) for e in E}
print(f'testigo: {w} cuadrados negativos')
def qmul(a, b):
    a0, a1, a2, a3 = a; b0, b1, b2, b3 = b
    return np.array([a0*b0 - a1*b1 - a2*b2 - a3*b3, a0*b1 + a1*b0 + a2*b3 - a3*b2, a0*b2 - a1*b3 + a2*b0 + a3*b1, a0*b3 + a1*b2 - a2*b1 + a3*b0])
def Lmat(u): return np.array([qmul(u, e) for e in np.eye(4)]).T
q = [np.array(r, float) / np.linalg.norm(r) for r in rays]
conj = lambda v: v * np.array([1, -1, -1, -1])
def logdet_maxent(blocks, rho, d=4):
    # Newton dual por bloques (soporte: bloques diagonales y de arista)
    N = n * d; pos = []; val = []
    for i in range(n):
        for p in range(d):
            for r_ in range(p, d): pos.append((i*d+p, i*d+r_)); val.append(1.0 if p == r_ else 0.0)
    for (i, j), M in blocks.items():
        for p in range(d):
            for r_ in range(d): pos.append((i*d+p, j*d+r_)); val.append(rho * M[p, r_])
    a = np.array([p[0] for p in pos]); b = np.array([p[1] for p in pos]); s0 = np.array(val); w_ = np.where(a == b, 0.5, 1.0)
    th = np.where(a == b, 1.0, 0.0)
    for it in range(60):
        K = np.zeros((N, N)); K[a, b] = th; K[b, a] = th; S = np.linalg.inv(K)
        r = S[a, b] - s0
        if np.abs(r).max() < 1e-13: break
        g = 2 * w_ * (s0 - S[a, b])
        H = 2 * np.outer(w_, w_) * (S[np.ix_(a, a)] * S[np.ix_(b, b)] + S[np.ix_(a, b)] * S[np.ix_(b, a)])
        th = th + np.linalg.solve(H, -g)
    return np.linalg.slogdet(S)[1], np.abs(r).max()
flat = {(i, j): Lmat(qmul(q[i], conj(q[j]))) for i, j in E}
twist = {(i, j): sign[(i, j)] * Lmat(qmul(q[i], conj(q[j]))) for i, j in E}
# control: todas las holonomías vectoriales iguales (las rotaciones SO(3) no cambian con el signo)
for rho in (0.03, 0.02, 0.015):
    Ff, ef = logdet_maxent(flat, rho); Ft, et = logdet_maxent(twist, rho)
    print(f'ρ={rho}: (F_plano − F_torcido)/ρ⁴ = {(Ff - Ft)/rho**4:.3f}  (predicción 16k = {16*w});  residuos {ef:.0e}, {et:.0e}')
# escalar: F_espín = 4·F_escalar
rho = 0.02
Fs_flat = logdet_maxent({e: np.array([[1.0]]) for e in E}, rho, d=1)[0]; Fs_tw = logdet_maxent({e: np.array([[float(sign[e])]]) for e in E}, rho, d=1)[0]
print(f'escalar ρ=0,02: (F_plano − F_torcido)/ρ⁴ = {(Fs_flat - Fs_tw)/rho**4:.3f} (predicción 4k = {4*w}); '
      f'F_espín/F_escalar = {logdet_maxent(flat, rho)[0]/Fs_flat:.10f}')
c = (Fs_flat + 108*rho**2 - 192*rho**3) / rho**4
print(f'coeficiente ρ⁴ del escalar plano estimado: {c:.2f} (GPT: 90)')
