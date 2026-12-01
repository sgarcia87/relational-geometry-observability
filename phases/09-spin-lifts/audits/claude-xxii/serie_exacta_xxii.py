# Serie de Taylor EXACTA (enteros/Fraction, implementación propia) de F = log det Σ_maxent para el grafo de Peres
# con signos planos y con el testigo de 48 cuadrados negativos. Comprueba 192 = 4·48 a orden 4 y muestra los órdenes siguientes.
import numpy as np, itertools
from fractions import Fraction as Fr
src = open('check_xxii.py').read(); ns = {}
exec(src[:src.index("print('\\n2.")], ns)
exec(src[src.index("Tr = nx.minimum_spanning_tree"):src.index("print(f'   dimensión del espacio plano")], ns)
rays, E, chords, null, sq_rows = ns['rays'], ns['E'], ns['chords'], ns['null'], ns['sq_rows']
n = len(rays)
best = None
for coeffs in itertools.product((0, 1), repeat=len(null)):
    if not any(coeffs): continue
    x = 0
    for c, b in zip(coeffs, null):
        if c: x ^= b
    w = sum(bin(s & x).count('1') % 2 for s in sq_rows)
    if best is None or w < best[0]: best = (w, x)
w, x = best; cidx = {e: k for k, e in enumerate(chords)}
def series_F(signs, order):
    A = np.zeros((n, n), dtype=object)
    for (i, j), s in signs.items(): A[i, j] = A[j, i] = s
    fixed = np.eye(n, dtype=bool)
    for i, j in signs: fixed[i, j] = fixed[j, i] = True
    I = np.eye(n, dtype=object); Z = np.zeros((n, n), dtype=object)
    S = [I, A.copy()]; K = [I, -A]
    for k in range(2, order + 1):
        Q = Z.copy()
        for i in range(1, k): Q = Q + S[i] @ K[k - i]
        Sk = -Q; Sk[fixed] = 0          # entradas libres: K_k = 0 ⇒ S_k = −Q
        Kk = -Q - Sk                    # en el soporte: S_k = 0 ⇒ K_k = −Q
        S.append(Sk); K.append(Kk)
    # d/dρ log det Σ = tr(K Σ'):  coeficiente k de F = (1/k)·Σ_{i=1..k} i·tr(S_i K_{k−i})
    return [Fr(0)] + [Fr(sum(i * int(np.trace(S[i] @ K[k - i])) for i in range(1, k + 1)), k) for k in range(1, order + 1)]
flat = {e: 1 for e in E}
twist = {e: (-1 if (e in cidx and x >> cidx[e] & 1) else 1) for e in E}
order = 8
Ff, Ft = series_F(flat, order), series_F(twist, order)
print(f'testigo con {w} cuadrados negativos')
print('F escalar plano   :', [str(c) for c in Ff[1:]])
print('F escalar torcido :', [str(c) for c in Ft[1:]])
print('diferencia        :', [str(a - b) for a, b in zip(Ff[1:], Ft[1:])])
print(f'orden 4: {Ff[4]-Ft[4]} = 4·{w}: {Ff[4]-Ft[4] == 4*w};  versión espín (×4): {4*(Ff[4]-Ft[4])}')
