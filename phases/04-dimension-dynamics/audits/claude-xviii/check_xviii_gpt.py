# Auditoría independiente de la fase XVIII de GPT (selección espectral) — Claude. Código propio.
import numpy as np, networkx as nx, sys, math, importlib.util
from fractions import Fraction as Fr
from itertools import product
from scipy.optimize import minimize

say = print

# 1. Mínimos globales de F_alpha en el símplex: comparación con minimización numérica sin hipótesis de uniformidad
say('1. Mínimos globales de F = Σp³/3 − α Σp²/2 en el símplex (M = 6)')
Fr_r = lambda r, a: 1 / (3 * r * r) - a / (2 * r)
for r in range(1, 6):
    ar = Fr(2, 3) * (Fr(1, r) + Fr(1, r + 1))
    assert Fr(1, 3 * r * r) - ar / (2 * r) == Fr(1, 3 * (r + 1)**2) - ar / (2 * (r + 1))
say(f'   cruces α_r = (2/3)(1/r + 1/(r+1)) exactos; ventana de rango 3: ({Fr(2,3)*(Fr(1,3)+Fr(1,4))}, {Fr(2,3)*(Fr(1,2)+Fr(1,3))})')
rng = np.random.default_rng(1); M = 6; worst = 0.0
for a in np.linspace(0.30, 0.95, 27):
    best = min(Fr_r(r, a) for r in range(1, M + 1)); found = np.inf
    for _ in range(60):
        x0 = rng.dirichlet(np.full(M, rng.choice([0.2, 1.0, 5.0])))
        res = minimize(lambda p: (p**3).sum() / 3 - a * (p**2).sum() / 2, x0, method='SLSQP',
                       bounds=[(0, 1)] * M, constraints=[{'type': 'eq', 'fun': lambda p: p.sum() - 1}], options={'ftol': 1e-14, 'maxiter': 500})
        found = min(found, res.fun)
    worst = max(worst, abs(found - best)); assert found >= best - 1e-9
say(f'   27 valores de α en [0,30; 0,95], 60 arranques cada uno: |mín numérico − mín_r F_r| máx = {worst:.1e}')

# 2. Estabilidad: jacobiano numérico del flujo replicador en equilibrios uniformes
say('\n2. Autovalores del jacobiano en equilibrios uniformes (M = 8, α = 0,45)')
def field(p, a):
    g = p * p - a * p; return -p * (g - (p * g).sum())
a = 0.45; M = 8
for r in range(1, M + 1):
    p = np.array([1 / r] * r + [0.0] * (M - r)); h = 1e-7
    Jm = np.array([(field(p + h * e, a) - field(p - h * e, a)) / (2 * h) for e in np.eye(M)]).T
    # restringido al plano tangente Σδp = 0
    Q = np.linalg.qr(np.vstack([np.ones(M), np.eye(M)[:-1]]).T)[0][:, 1:]
    ev = np.sort(np.linalg.eigvals(Q.T @ Jm @ Q).real)
    pred = sorted([-(2 / r - a) / r] * (r - 1) + [(1 / r - a) / r] * (M - r))
    assert np.allclose(ev, pred, atol=1e-6)
    say(f'   r={r}: interno {-(2/r-a)/r:+.4f} (×{r-1}), invasión {(1/r-a)/r:+.4f} (×{M-r}); estable: {1/r < a < 2/r}')

# 3. Homometría dinámica: Δm_k y ΔF^(j)(0) por series de Taylor MATRICIALES exactas (no la recurrencia de momentos)
say('\n3. Ciclos C_2s frente a C_s ⊔ C_s: Δm_s y primera derivada de F que los distingue')
def P_of(adj, n, s):
    Mt = [[Fr((2 if i == j else 0) + adj[i][j]) - Fr(4, n) for j in range(n)] for i in range(n)]
    tr = sum(Mt[i][i] for i in range(n)); return [[x / tr for x in r] for r in Mt]
def mm(A, B):
    n = len(A); Bt = list(zip(*B)); return [[sum(x * y for x, y in zip(A[i], Bt[j])) for j in range(n)] for i in range(n)]
def add(A, B, c=1): return [[x + c * y for x, y in zip(ra, rb)] for ra, rb in zip(A, B)]
def zero(n): return [[Fr(0)] * n for _ in range(n)]
def trace(A): return sum(A[i][i] for i in range(len(A)))
def taylor_F(P0, a, order):
    n = len(P0); c = [P0]  # P(τ) = Σ c_k τ^k ;  P' = −P³ + αP² + (trP³ − α trP²)P
    def series_mul(X, Y, k): # coeficiente k del producto
        out = zero(n)
        for i in range(k + 1): out = add(out, mm(X[i], Y[k - i]))
        return out
    P2, P3 = [], []
    for k in range(order + 1):
        P2.append(series_mul(c, c, k)); P3.append(series_mul(P2, c, k))
        if k == order: break
        t3 = [trace(x) for x in P3]; t2 = [trace(x) for x in P2]
        sc = [t3[i] - a * t2[i] for i in range(k + 1)]
        rhs = add(zero(n), P3[k], -1); rhs = add(rhs, P2[k], a)
        for i in range(k + 1): rhs = add(rhs, c[k - i], sc[i])
        c.append([[x / (k + 1) for x in r] for r in rhs])
    F = [trace(P3[k]) / 3 - a * trace(P2[k]) / 2 for k in range(order + 1)]
    return [F[k] * math.factorial(k) for k in range(order + 1)], [trace(x) for x in P2]
for s in (3, 5, 7, 9):
    n = 2 * s
    A = [[int(abs(i - j) % n in (1, n - 1)) for j in range(n)] for i in range(n)]
    B = [[int(i // s == j // s and abs(i - j) % s in (1, s - 1)) for j in range(n)] for i in range(n)]
    PA, PB = P_of(A, n, s), P_of(B, n, s)
    XA, XB = PA, PB; dmk = {}
    for k in range(2, s + 1):
        XA, XB = mm(XA, PA), mm(XB, PB); dmk[k] = trace(XB) - trace(XA)  # tr(P^k) con k = potencia tras k−1 productos
    # dmk[k] corresponde a tr(P^k)
    assert all(dmk[k] == 0 for k in range(2, s)) and dmk[s] == Fr(4 * s, (4 * s - 4)**s)
    j = (s - 3) // 2
    for a in (Fr(9, 20), Fr(1, 3)):
        FA, _ = taylor_F(PA, a, j); FB, _ = taylor_F(PB, a, j)
        d = [FB[k] - FA[k] for k in range(j + 1)]
        pred = Fr((-1)**j, 3) * math.prod(range(3, s - 1, 2)) * Fr(4 * s, (4 * s - 4)**s)
        assert all(x == 0 for x in d[:j]) and d[j] == pred, (s, d, pred)
    say(f'   s={s}: Δm_k = 0 para k<s, Δm_s = {dmk[s]}; ΔF^({j})(0) = {pred} (α = 9/20 y 1/3, series matriciales exactas)')

# 4. Contraejemplo de normalización
say('\n4. Testigo de normalización (tres elementos)')
C = [[Fr(1), Fr(97, 100), Fr(91, 100)], [Fr(97, 100), Fr(1), Fr(97, 100)], [Fr(91, 100), Fr(97, 100), Fr(1)]]
J = [[Fr(int(i == j)) - Fr(1, 3) for j in range(3)] for i in range(3)]
Bm = mm(mm(J, C), J); tB = trace(Bm); P = [[x / tB for x in r] for r in Bm]
v = [Fr(-1), Fr(0), Fr(1)]; w = [Fr(1), Fr(-2), Fr(1)]
Pv = [sum(P[i][k] * v[k] for k in range(3)) for i in range(3)]; Pw = [sum(P[i][k] * w[k] for k in range(3)) for i in range(3)]
say(f'   P v = {Pv[0]/v[0]}·v, P w = {Pw[0]/w[0]}·w; límite p_v → 1: puntos ∝ v = (−1, 0, 1)/√2, distancias² ∝ (1/2, 1/2, 2), colineales y distintos')

# 5. Contribución: selección espectral sobre estructuras locales (campos de máxima entropía de XVIII-Claude)
say('\n5. Flujo de GPT (α = 0,45) aplicado a correlaciones de máxima entropía de redes locales')
spec = importlib.util.spec_from_file_location('x', sys.argv[1]); X = importlib.util.module_from_spec(spec); spec.loader.exec_module(X)
def flow(p, a, T=6000.0, dt=0.5, eps_break=0.0, seed=0):
    lp = np.log(np.maximum(p, 1e-300))
    if eps_break: lp = lp + eps_break * np.random.default_rng(seed).standard_normal(len(p))
    def rhs(lp):
        q = np.exp(lp - lp.max()); q /= q.sum(); g = q * q - a * q; return -(g - (q * g).sum())
    for _ in range(int(T / dt)):  # RK4 en coordenadas logarítmicas
        k1 = rhs(lp); k2 = rhs(lp + dt / 2 * k1); k3 = rhs(lp + dt / 2 * k2); k4 = rhs(lp + dt * k3)
        lp = lp + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    q = np.exp(lp - lp.max()); return q / q.sum()
def neighbor_score(Y, E, n, k=6):
    D = ((Y[:, None, :] - Y[None, :, :])**2).sum(-1); Es = set(E); hit = 0
    for i in range(n):
        order = np.argsort(D[i]); top = [j for j in order if j != i][:k]
        hit += sum((min(i, j), max(i, j)) in Es for j in top)
    distinct = len({tuple(np.round(y, 9)) for y in Y})
    return hit / (k * n), distinct
cases = {'1D circulante C216(1,3,5)': (216, sorted({(min(i, (i + s) % 216), max(i, (i + s) % 216)) for i in range(216) for s in (1, 3, 5)})),
         '3D toro 6×6×6': X.torus((6, 6, 6), [(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)])}
for name, (n, E) in cases.items():
    S = X.maxent(n, E, 0.15)[0]; Jn = np.eye(n) - np.ones((n, n)) / n; B = Jn @ S @ Jn
    lam, V = np.linalg.eigh(B); idx = np.argsort(-lam); lam, V = lam[idx][:n - 1], V[:, idx][:, :n - 1]
    p0 = lam / lam.sum()
    shells = []; i = 0
    while i < 30:
        j = i
        while j + 1 < len(p0) and abs(p0[j + 1] - p0[i]) < 1e-10 * p0[0]: j += 1
        shells.append(j - i + 1); i = j + 1
    say(f'   {name}: multiplicidades de los primeros niveles de B: {shells[:6]}')
    psym = p0.copy(); i = 0
    for m_ in shells: psym[i:i + m_] = p0[i:i + m_].mean(); i += m_
    for label, eb in (('simetría exacta', 0.0), ('ruptura 1e-9 (semilla 0)', 1e-9), ('ruptura 1e-9 (semilla 1)', 1e-9)):
        q = flow(psym if eb == 0 else p0, 0.45, eps_break=eb, seed=0 if 'semilla 0' in label else 1)
        sup = np.where(q > 1e-6)[0]; deff = 1 / (q**2).sum()
        Y = V[:, sup] * np.sqrt(q[sup]); sc, dist = neighbor_score(Y, E, n)
        say(f'     {label:26s}: soporte final {len(sup)} (D_eff {deff:.3f}), modos {sup.tolist()}; '
            f'puntos distintos {dist}/{n}; vecinos de la red entre los 6 más próximos {sc:.2f}')
    for r in (2, 4, 6) if '1D' in name else (6,):
        Y = V[:, :r]; sc, dist = neighbor_score(Y, E, n)
        say(f'     referencia: primeros {r} modos completos: puntos distintos {dist}/{n}; vecinos {sc:.2f}')
