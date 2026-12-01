# Auditoría independiente de la fase XVII (Claude). Exacto con Fraction; numpy solo en el apartado de muestreo.
# Implementación propia: no reutiliza código de verify.py.
from fractions import Fraction as Fr
from itertools import combinations, product
from collections import Counter
import math, sys

def rank(M):
    M = [list(map(Fr, r)) for r in M]; r = 0; cols = len(M[0]) if M else 0
    for c in range(cols):
        p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c] / M[r][c]; M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        r += 1
    return r

def det(M):
    M = [list(map(Fr, r)) for r in M]; n = len(M); d = Fr(1)
    for c in range(n):
        p = next((i for i in range(c, n) if M[i][c] != 0), None)
        if p is None: return Fr(0)
        if p != c: M[c], M[p] = M[p], M[c]; d = -d
        d *= M[c][c]
        for i in range(c + 1, n):
            f = M[i][c] / M[c][c]; M[i] = [a - f * b for a, b in zip(M[i], M[c])]
    return d

def psd(M):  # simétrica: PSD sii todos los menores principales ≥ 0
    n = len(M)
    return all(det([[M[i][j] for j in S] for i in S]) >= 0 for k in range(1, n + 1) for S in combinations(range(n), k))

def center(C):
    m = len(C); rs = [sum(r) for r in C]; tot = sum(rs)
    return [[C[i][j] - rs[i] / m - rs[j] / m + tot / m**2 for j in range(m)] for i in range(m)]

def charpoly(M):  # Faddeev–LeVerrier exacto
    n = len(M); I = [[Fr(int(i == j)) for j in range(n)] for i in range(n)]
    c = [Fr(1)]; Mk = [r[:] for r in I]
    for k in range(1, n + 1):
        AM = [[sum(M[i][l] * Mk[l][j] for l in range(n)) for j in range(n)] for i in range(n)]
        ck = -sum(AM[i][i] for i in range(n)) / k; c.append(ck)
        Mk = [[AM[i][j] + (ck if i == j else 0) for j in range(n)] for i in range(n)]
    return c  # coeficientes de λ^n, λ^(n-1), ...

def polyval(c, x): return sum(ci * x**(len(c) - 1 - i) for i, ci in enumerate(c))
def multiplicity(c, x):
    k = 0
    while polyval(c, x) == 0:
        k += 1; n = len(c) - 1; c = [ci * (n - i) for i, ci in enumerate(c[:-1])]  # derivada
    return k

out = []
def say(s): print(s); out.append(s)

# 1. Circulante 4×4 (1,a,b,a)
say('1. Circulante (1,a,b,a): fórmula de los tríos, autovalores y malla 20×20')
cnt = 0; tot = 0
for i in range(1, 20):
    for j in range(0, 20):
        a, b = Fr(i, 20), Fr(j, 20); tot += 1
        C = [[1, a, b, a], [a, 1, a, b], [b, a, 1, a], [a, b, a, 1]]
        for S in combinations(range(4), 3):
            assert det([[C[x][y] for y in S] for x in S]) == (1 - b) * (1 + b - 2 * a * a)
        cp = charpoly([[Fr(x) for x in r] for r in C])
        for ev in (1 + 2 * a + b, 1 - b, 1 - 2 * a + b): assert polyval(cp, ev) == 0
        trios = all(psd([[C[x][y] for y in S] for x in S]) for S in combinations(range(4), 3))
        full = psd(C); Bc = psd(center(C))
        assert full == Bc == (a <= (1 + b) / 2)
        if trios and not full: cnt += 1
say(f'   tríos PSD pero conjunto no PSD: {cnt} de {tot} (GPT: 42 de 380); PSD(C) = PSD(B) en toda la malla')
C = [[1, Fr(4, 5), Fr(1, 2), Fr(4, 5)], [Fr(4, 5), 1, Fr(4, 5), Fr(1, 2)], [Fr(1, 2), Fr(4, 5), 1, Fr(4, 5)], [Fr(4, 5), Fr(1, 2), Fr(4, 5), 1]]
say(f'   a=4/5, b=1/2: det trío = {det([[C[x][y] for y in (0,1,2)] for x in (0,1,2)])}; autovalor mínimo de C = {1 - 2*Fr(4,5) + Fr(1,2)}')

# 2. Construcción relacional y proposición dim = n − b(G) − 1
def gram(n, E):
    m = len(E)
    return [[Fr(1) if i == j else Fr(1, 4) + Fr(3, 8) * len(set(E[i]) & set(E[j])) for j in range(m)] for i in range(m)]

def bip_components(n, E):
    adj = {v: [] for v in range(n)}
    for u, v in E: adj[u].append(v); adj[v].append(u)
    col = {}; b = 0; comps = 0
    for s in range(n):
        if s in col: continue
        comps += 1; col[s] = 0; stack = [s]; ok = True
        while stack:
            x = stack.pop()
            for y in adj[x]:
                if y not in col: col[y] = 1 - col[x]; stack.append(y)
                elif col[y] == col[x]: ok = False
        b += ok
    return comps, b

def cubic_graphs(n):  # inclusión/exclusión arista a arista en orden lexicográfico (otro algoritmo que GPT)
    edges = list(combinations(range(n), 2)); res = []
    def rec(k, deg, chosen):
        if k == len(edges):
            if all(d == 3 for d in deg): res.append(tuple(chosen))
            return
        u, v = edges[k]
        # poda: el vértice u ya no tiene más aristas posibles tras la última con u
        if deg[u] < 3 and deg[v] < 3:
            deg[u] += 1; deg[v] += 1; chosen.append((u, v)); rec(k + 1, deg, chosen); chosen.pop(); deg[u] -= 1; deg[v] -= 1
        # excluir: comprobar que u aún puede completar grado con aristas restantes
        rem_u = sum(1 for (x, y) in edges[k + 1:] if x == u or y == u)
        if deg[u] + rem_u >= 3: rec(k + 1, deg, chosen)
    rec(0, [0] * n, []); return res

say('\n2. Proposición dim = n − b(G) − 1 en todos los grafos cúbicos etiquetados (rango exacto en Q)')
for n in (6, 8):
    G = cubic_graphs(n); tab = Counter()
    for E in G:
        comps, b = bip_components(n, E)
        C = gram(n, list(E)); B = center(C)
        r = rank(B); assert r == n - b - 1
        row = Counter(C[0][j] for j in range(len(E)) if j); assert all(Counter(C[i][j] for j in range(len(E)) if j != i) == row for i in range(len(E)))
        tab[(comps, b, r)] += 1
    say(f'   n={n}: {len(G)} grafos; (componentes, b, dimensión): ' + ', '.join(f'{k}: {v}' for k, v in sorted(tab.items())))

say('\n   Testigos K3,3 y prisma: polinomio característico exacto de B')
K33 = [(u, v) for u in range(3) for v in range(3, 6)]
PR = [(0, 1), (1, 2), (0, 2), (3, 4), (4, 5), (3, 5), (0, 3), (1, 4), (2, 5)]
for name, E in (('K3,3', K33), ('prisma', PR)):
    C = gram(6, E); B = center(C); cp = charpoly(B)
    roots = {x: multiplicity(cp, x) for x in (Fr(9, 8), Fr(3, 2), Fr(3, 8), Fr(0))}
    tr = sum(B[i][i] for i in range(9)); tr2 = sum(B[i][j] * B[j][i] for i in range(9) for j in range(9))
    say(f'   {name}: multiplicidades {dict((str(k), v) for k, v in roots.items() if v)}; D_eff = {tr*tr/tr2}; media fuera de diagonal = {sum(C[i][j] for i in range(9) for j in range(9) if i!=j)/72}')

# 3. Realización de Rademacher: covarianzas y leyes de pares; modo invisible
say('\n3. Realización clásica Y_e = R/2 + sqrt(3/8)(Z_u + Z_v): enumeración de los 128 resultados')
c2 = Fr(3, 8)  # c² ; trabajamos con Y = R/2 + c·S_e y llevamos potencias de c simbólicamente vía c² racional
# Para evitar raíces, representamos Y_e = (R/2, S_e) y calculamos momentos con c² = 3/8
def moments(E, n):
    outs = list(product((-1, 1), repeat=n + 1))
    return outs
for name, E in (('K3,3', K33), ('prisma', PR)):
    outs = moments(E, 6)
    # covarianza: E[Y_eY_f] = 1/4 + c² E[S_e S_f]
    cov_ok = all(Fr(1, 4) + c2 * Fr(sum((o[1 + E[i][0]] + o[1 + E[i][1]]) * (o[1 + E[j][0]] + o[1 + E[j][1]]) for o in outs), 128) == gram(6, E)[i][j]
                 for i in range(9) for j in range(9))
    say(f'   {name}: covarianza exacta = C: {cov_ok}')
# modo invisible en K3,3: W = Z_0+Z_1+Z_2 − Z_3−Z_4−Z_5
z = [1, 1, 1, -1, -1, -1]; outs = moments(K33, 6)
covW = [Fr(sum(sum(z[x] * o[1 + x] for x in range(6)) * (o[1 + u] + o[1 + v]) for o in outs), 128) for (u, v) in K33]
say(f'   K3,3: Cov(W, Y_e) = 0 para las 9 aristas: {all(x == 0 for x in covW)}  (W = suma alternada de la bipartición)')
# cuarto orden: Cov(W², Y_eY_f) para e,f con extremo común; parte en c² (el término R² se cancela)
e, f = K33[0], K33[1]  # (0,3), (0,4): comparten 0
W2 = lambda o: sum(z[x] * o[1 + x] for x in range(6))**2
SS = lambda o, a, b: (o[1 + a[0]] + o[1 + a[1]]) * (o[1 + b[0]] + o[1 + b[1]])
EW2 = Fr(sum(W2(o) for o in outs), 128); ESS = Fr(sum(SS(o, e, f) for o in outs), 128); EW2SS = Fr(sum(W2(o) * SS(o, e, f) for o in outs), 128)
say(f'   K3,3: Cov(W², Y_eY_f) = c²·({EW2SS - EW2*ESS}) = {c2*(EW2SS - EW2*ESS)} para aristas con extremo común (latentes de Rademacher)')
# prisma: ningún vector latente no nulo es ortogonal a todas las aristas
X = [[int(v in ed) for v in range(6)] for ed in PR]
say(f'   prisma: rango de la incidencia = {rank(X)} = n ⇒ ningún modo latente invisible')

# 4. Decks de ciclos: C_2s frente a C_s ⊔ C_s
say('\n4. Decks de orden q de C_2s y C_s ⊔ C_s (tipo de subgrafo inducido = multiconjunto de componentes)')
def comp_types(n, E, S):
    S = set(S); adj = {v: [w for (a, b) in E for w in ((b,) if a == v else (a,) if b == v else ()) if w in S] for v in S}
    seen = set(); t = []
    for s in S:
        if s in seen: continue
        stack = [s]; comp = set([s])
        while stack:
            x = stack.pop()
            for y in adj[x]:
                if y not in comp: comp.add(y); stack.append(y)
        seen |= comp; ne = sum(len(adj[x]) for x in comp) // 2
        t.append(('C' if ne == len(comp) else 'P', len(comp)))
    return tuple(sorted(t))
for s in (3, 5, 7, 9):
    n = 2 * s
    A = [(i, (i + 1) % n) for i in range(n)]
    Bg = [(i, (i + 1) % s) for i in range(s)] + [(s + i, s + (i + 1) % s) for i in range(s)]
    first = None
    for q in range(1, s + 1):
        dA = Counter(comp_types(n, A, S) for S in combinations(range(n), q))
        dB = Counter(comp_types(n, Bg, S) for S in combinations(range(n), q))
        if dA != dB: first = q; break
    say(f'   s={s}: primer q con decks distintos = {first}; dimensiones {n - bip_components(n, A)[1] - 1} y {n - bip_components(n, Bg)[1] - 1}')

# 5. Mezcla por transposiciones: dC/dt = ρ − C fuera de la diagonal
say('\n5. Generador de mezcla aplicado exactamente a los testigos')
for name, E in (('K3,3', K33), ('prisma', PR)):
    C = gram(6, E); m = 9; rho = sum(C[i][j] for i in range(m) for j in range(m) if i != j) / (m * (m - 1))
    L = [[Fr(0)] * m for _ in range(m)]
    for i, j in combinations(range(m), 2):
        p = list(range(m)); p[i], p[j] = j, i
        for k in range(m):
            for l in range(m): L[k][l] += C[p[k]][p[l]] - C[k][l]
    L = [[x / (2 * (m - 1)) for x in r] for r in L]
    ok = all(L[k][l] == ((rho - C[k][l]) if k != l else 0) for k in range(m) for l in range(m))
    say(f'   {name}: L(C) = ρ − C fuera de la diagonal y 0 en ella: {ok}  (ρ = {rho})')

# 6. Controles de dimensión 2 y 3 con media 7/16
say('\n6. Controles de dimensión 2 y 3 (coma flotante)')
def control(vs):
    m = len(vs); C = [[0.5 + 0.5 * sum(a * b for a, b in zip(vs[i], vs[j])) for j in range(m)] for i in range(m)]
    mean = sum(C[i][j] for i in range(m) for j in range(m) if i != j) / (m * (m - 1))
    import numpy as np
    Bm = np.array(center(C), dtype=float); ev = np.linalg.eigvalsh(Bm)
    return mean, int((ev > 1e-12).sum()), min(C[i][j] for i in range(m) for j in range(m) if i != j)
ene = [(math.cos(2 * math.pi * k / 9), math.sin(2 * math.pi * k / 9)) for k in range(9)]
tri = []
for layer, (zc, off) in enumerate(((-0.5, 0.0), (0.0, math.pi / 9), (0.5, 2 * math.pi / 9))):
    r = math.sqrt(1 - zc * zc)
    for k in range(3): tri.append((r * math.cos(off + 2 * math.pi * k / 3), r * math.sin(off + 2 * math.pi * k / 3), zc))
for name, vs in (('eneágono', ene), ('tres ternas', tri)):
    mean, d, mn = control(vs); say(f'   {name}: media {mean:.15f} (7/16 = {7/16}), dimensión {d}, correlación mínima {mn:.4f} > 0')

# 7. Contribución: muestreo finito frente a mezcla
say('\n7. Muestreo finito (N muestras de la realización de Rademacher, correlación muestral estandarizada)')
import numpy as np
rng = np.random.default_rng(20261201)
for name, E in (('K3,3', K33), ('prisma', PR)):
    Inc = np.zeros((6, 9))
    for k, (u, v) in enumerate(E): Inc[u, k] = Inc[v, k] = 1
    for N in (200, 2000, 20000):
        R = rng.choice([-1, 1], size=(N, 1)); Z = rng.choice([-1, 1], size=(N, 6))
        Y = R / 2 + math.sqrt(3 / 8) * Z @ Inc
        Ch = np.corrcoef(Y, rowvar=False); m = 9; J = np.eye(m) - np.ones((m, m)) / m
        ev = np.sort(np.linalg.eigvalsh(J @ Ch @ J))[::-1]
        big = int((ev > 0.05).sum()); small = ev[big] if big < m else float('nan'); zeros = int((np.abs(ev) < 1e-10).sum())
        say(f'   {name} N={N:6d}: {big} autovalores grandes, siguiente {small:.2e}, ceros exactos (<1e-10): {zeros}')
