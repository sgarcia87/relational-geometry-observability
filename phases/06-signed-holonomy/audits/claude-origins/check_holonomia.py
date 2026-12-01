# Auditoría independiente de «Retorno a los orígenes: perspectivas, polaridad y holonomía» — Claude. Código propio (float y Fraction).
import numpy as np, math
from itertools import combinations, product
from fractions import Fraction as Fr

def maxent_logdet(n, E, x, iters=80):
    # Newton primal sobre las entradas libres: condición de Dempster (Σ⁻¹)_ij = 0 fuera de las aristas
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
    w = np.linalg.eigvalsh(S); assert w.min() > 0
    return np.linalg.slogdet(S)[1]

def ring(W): return [(i, (i + 1) % W) for i in range(W)]
def ladder(W): return [(j * W + i, j * W + (i + 1) % W) for j in range(2) for i in range(W)] + [(i, W + i) for i in range(W)]

print('1. Umbral de completabilidad del anillo negativo: ρ ≤ cos(π/W)')
for W in (3, 4, 5, 6, 8, 12):
    th = math.pi / W; V = np.array([[math.cos(k * th), math.sin(k * th)] for k in range(W)])
    G = V @ V.T; E = ring(W)
    vals = [G[i, j] for i, j in E]; ok = all(abs(abs(v) - math.cos(th)) < 1e-12 for v in vals)
    neg = np.prod([np.sign(v) for v in vals])
    # desigualdades de Barrett–Johnson–Tarazaga para ciclos: Σ_{e∈F} θ_e − Σ_{e∉F} θ_e ≤ (|F|−1)π, F impar
    def bjt(rho):
        th_e = [math.acos(rho)] * (W - 1) + [math.acos(-rho)]
        return all(sum(th_e[e] for e in F) - sum(th_e[e] for e in range(W) if e not in F) <= (len(F) - 1) * math.pi + 1e-12
                   for r in range(1, W + 1, 2) for F in combinations(range(W), r))
    c = math.cos(th)
    print(f'   W={W:2d}: Gram de ángulos kπ/W: |x_e| = cos(π/W) = {c:.6f}, holonomía {int(neg):+d}, rango {np.linalg.matrix_rank(G)};  '
          f'BJT: ρ = 0,999·cos {bjt(0.999*c)}, ρ = cos {bjt(c)}, ρ = 1,001·cos {bjt(1.001*c)}')

print('\n2. Coeficiente 2·h(C) del monomio del ciclo y diferencia F₊ − F₋ en anillos')
for W in (4, 5, 6, 8):
    E = ring(W); out = []
    for rho in (0.3, 0.2, 0.1):
        Fp = maxent_logdet(W, E, [rho] * W); Fm = maxent_logdet(W, E, [rho] * (W - 1) + [-rho])
        zeta = 2 * math.log((1 + rho**W) / (1 - rho**W))      # zeta de Ihara con signo: −2log(1 − hρ^W)
        out.append(f'ρ={rho}: (F₊−F₋)/(4ρ^W) = {(Fp-Fm)/(4*rho**W):.8f}, frente a zeta con signo {(Fp-Fm)/zeta:.8f}')
    print(f'   W={W}: ' + ';  '.join(out))

print('\n3. ¿De qué orden es el resto de F₊ − F₋ − 4ρ^W en el anillo? (GPT: O(ρ^(W+2)))')
for W in (4, 6, 8):
    E = ring(W); prev = None
    for rho in (0.4, 0.3, 0.2):
        Fp = maxent_logdet(W, E, [rho] * W); Fm = maxent_logdet(W, E, [rho] * (W - 1) + [-rho])
        R = Fp - Fm - 4 * rho**W
        if prev: print(f'   W={W}: orden aparente del resto entre ρ={prev[0]} y {rho}: {math.log(abs(prev[1]/R))/math.log(prev[0]/rho):.2f}  (R = {R:.3e}, (4/3)ρ^(3W) = {4/3*rho**(3*W):.3e})')
        prev = (rho, R)

print('\n4. Escalera C_W × P_2: costura negativa en los dos anillos; plaquetas positivas')
for W in (4, 5, 6):
    E = ladder(W); n = 2 * W; out = []
    sp = [1.0] * len(E); sm = sp.copy(); sm[W - 1] = sm[2 * W - 1] = -1.0
    for rho in (0.2, 0.1, 0.05):
        Fp = maxent_logdet(n, E, [rho * s for s in sp]); Fm = maxent_logdet(n, E, [rho * s for s in sm])
        out.append(f'ρ={rho}: {(Fp-Fm)/(8*rho**W):.6f}')
    # plaquetas
    A = np.zeros((n, n))
    for (i, j), s in zip(E, sm): A[i, j] = A[j, i] = s
    plaq = [A[i, (i+1)%W] * A[(i+1)%W, W+(i+1)%W] * A[W+(i+1)%W, W+i] * A[W+i, i] for i in range(W)]
    print(f'   W={W}: plaquetas {sorted(set(int(p) for p in plaq))}; (F₊−F₋)/(8ρ^W) → ' + ', '.join(out))

print('\n5. Ihara–Bass con signos: −log det(I − uB_s) = −[(m−n)log(1−u²) + log det(I − uA_s + u²(D−I))]')
def hashimoto_signed(n, E, s):
    arcs = [(u, v, x) for (u, v), x in zip(E, s)] + [(v, u, x) for (u, v), x in zip(E, s)]
    B = np.zeros((len(arcs), len(arcs)))
    for i, (a, b, _) in enumerate(arcs):
        for j, (c, d, x) in enumerate(arcs):
            if c == b and d != a: B[i, j] = x
    return B
for name, (n, E, s) in {'anillo W=6 negativo': (6, ring(6), [1]*5 + [-1]), 'escalera W=5 con costuras': (10, ladder(5), [1]*4 + [-1] + [1]*4 + [-1] + [1]*5),
                        'K4 con un triángulo negativo': (4, list(combinations(range(4), 2)), [1, 1, 1, 1, 1, -1])}.items():
    u = 0.2; B = hashimoto_signed(n, E, s); A = np.zeros((n, n))
    for (i, j), x in zip(E, s): A[i, j] = A[j, i] = x
    D = np.diag(np.abs(A).sum(1)); m = len(E)
    lhs = -np.linalg.slogdet(np.eye(len(B)) - u * B)[1]; rhs = -((m - n) * math.log(1 - u*u) + np.linalg.slogdet(np.eye(n) - u * A + u*u * (D - np.eye(n)))[1])
    Fx = maxent_logdet(n, E, [u * x for x in s]); bethe = m * math.log(1 - u*u) + lhs
    print(f'   {name:28s}: |diferencia Ihara–Bass| = {abs(lhs-rhs):.1e};  F_maxent − [m log(1−u²) + log ζ_s(u)] = {Fx-bethe:+.3e}')

print('\n6. Clases de conmutación de K4: 2^(m−n+c) = 2^3 = 8, determinadas por las holonomías de los triángulos')
E = list(combinations(range(4), 2)); cl = {}
for s in product((-1, 1), repeat=6):
    A = {e: x for e, x in zip(E, s)}; a = lambda i, j: A[(min(i, j), max(i, j))]
    hol = tuple(a(i, j) * a(j, k) * a(i, k) for i, j, k in combinations(range(4), 3))
    canon = []
    for g in product((-1, 1), repeat=4):
        canon.append(tuple(g[i] * x * g[j] for (i, j), x in zip(E, s)))
    cl.setdefault(min(canon), set()).add(hol)
print(f'   clases {len(cl)}; holonomías distintas por clase: {sorted(len(v) for v in cl.values())}; vectores de holonomía distintos entre clases: {len({next(iter(v)) for v in cl.values()})}')
