# Auditoría independiente de la fase XVI.1 (Claude). Solo biblioteca estándar.
# (1) Enumeración por fuerza bruta de TODAS las triangulaciones simpliciales de S² con 4–6 vértices
#     (subconjuntos de triángulos), clasificadas por isomorfismo: comprueba la completitud del censo.
# (2) Censo propio: ángulos por ley del coseno y clasificación por tipo de triángulo (no la tabla de GPT);
#     distancias por Floyd–Warshall completo (no el atajo de dos aristas), codificadas por (cortas, largas)
#     del camino mínimo, a un t genérico en cada intervalo entre puntos de ruptura.
# (3) Contribución: recuento a t genérico frente a t = √2 (donde a = π/4 y hay coincidencias extra) y
#     separación de las ambigüedades etiquetadas en «mismo espacio reetiquetado» y «geometrías distintas».
from itertools import combinations, permutations, product
from collections import defaultdict
from math import acos, pi, sqrt, isclose
from fractions import Fraction as Fr
import sys

def is_sphere(n, F):
    E = defaultdict(int)
    for f in F:
        for e in combinations(f, 2): E[e] += 1
    if any(c != 2 for c in E.values()) or len({v for f in F for v in f}) != n: return False
    if n - len(E) + len(F) != 2: return False
    for v in range(n):  # enlace de cada vértice = un único ciclo
        links = [tuple(u for u in f if u != v) for f in F if v in f]
        adj = defaultdict(list)
        for a, b in links: adj[a].append(b); adj[b].append(a)
        if any(len(x) != 2 for x in adj.values()): return False
        start = links[0][0]; seen = {start}; stack = [start]
        while stack:
            x = stack.pop()
            for y in adj[x]:
                if y not in seen: seen.add(y); stack.append(y)
        if len(seen) != len(adj): return False
    return True

def canon(n, F):
    return min(tuple(sorted(tuple(sorted(p[v] for v in f)) for f in F)) for p in permutations(range(n)))

def all_triangulations(n):
    tri = list(combinations(range(n), 3)); classes = {}
    for F in combinations(tri, 2 * n - 4):
        if is_sphere(n, F): classes.setdefault(canon(n, F), F)
    return list(classes.values())

def automorphisms(n, F):
    S = {tuple(sorted(f)) for f in F}
    return [p for p in permutations(range(n)) if {tuple(sorted(p[v] for v in f)) for f in S} == S]

# Ángulo en v de un triángulo con lados adyacentes x, y y opuesto z, como (X, Y, Z): Xπ/3 + Y·a + Z·b,
# a = acos(t/2) (base de 1,1,t), b = acos(1/(2t)) (base de t,t,1).
def angle_coeff(x, y, z):
    s = sorted((x, y, z))
    if s[0] == s[2]: return (1, 0, 0)
    if s == [1, 1, 2]:  # dos cortas, una larga (2 codifica t)
        return (3, -2, 0) if z == 2 else (0, 1, 0)
    return (3, 0, -2) if z == 1 else (0, 0, 1)

def value(c, t): return c[0] * pi / 3 + c[1] * acos(t / 2) + c[2] * acos(1 / (2 * t))

def census(n, F, t, exact_sqrt2=False):
    F = [tuple(sorted(f)) for f in F]
    E = sorted({e for f in F for e in combinations(f, 2)})
    non = [p for p in combinations(range(n), 2) if p not in E]
    groups = defaultdict(list); maxerr = 0.0
    for bits in product((0, 1), repeat=len(E)):
        L = {e: (2 if b else 1) for e, b in zip(E, bits)}
        ln = lambda u, v: L[tuple(sorted((u, v)))]
        inc = tuple(sum(1 for e in E if v in e and L[e] == 2) for v in range(n))
        shapes = tuple(sorted(sum(L[e] == 2 for e in combinations(f, 2)) for f in F))
        INF = (99, 99)
        D = [[(0, 0) if i == j else ((1, 0) if ln(i, j) == 1 else (0, 1)) if tuple(sorted((i, j))) in L else INF
              for j in range(n)] for i in range(n)]
        val = lambda p: p[0] + p[1] * t
        for k in range(n):
            for i in range(n):
                for j in range(n):
                    c = (D[i][k][0] + D[k][j][0], D[i][k][1] + D[k][j][1])
                    if val(c) < val(D[i][j]) - 1e-12: D[i][j] = c
        dist = tuple(D[i][j] for i, j in non)
        coeff = []
        for v in range(n):
            X, Y, Z = 6, 0, 0; s = 0.0
            for f in F:
                if v in f:
                    p, q = [u for u in f if u != v]
                    c = angle_coeff(ln(v, p), ln(v, q), ln(p, q)); X, Y, Z = X - c[0], Y - c[1], Z - c[2]
                    A, B, C = [1.0 if x == 1 else t for x in (ln(v, p), ln(v, q), ln(p, q))]
                    s += acos((A * A + B * B - C * C) / (2 * A * B))
            coeff.append((X, Y, Z)); maxerr = max(maxerr, abs(value((X, Y, Z), t) - (2 * pi - s)))
        if exact_sqrt2: coeff = [(4 * X + 3 * Y, Z) for X, Y, Z in coeff]  # a = π/4: (π/12, b)
        groups[(inc, shapes, dist)].append((bits, tuple(coeff)))
    return E, groups, maxerr

def summarize(n, F, t, exact_sqrt2=False):
    E, groups, err = census(n, F, t, exact_sqrt2)
    aut = automorphisms(n, F)
    idx = {e: i for i, e in enumerate(E)}
    def image(p, bits):
        out = [0] * len(E)
        for e, b in zip(E, bits): out[idx[tuple(sorted((p[e[0]], p[e[1]])))]] = b
        return tuple(out)
    amb_u = amb_l = amb_l_iso_only = amb_l_noniso = 0; mindiff = 9.0
    for key, rows in groups.items():
        U = {tuple(sorted(c)) for _, c in rows}; Lb = {c for _, c in rows}
        if len(U) > 1:
            amb_u += 1
            if not exact_sqrt2:
                vals = [sorted(value(c, t) for c in u) for u in U]
                for x, y in combinations(vals, 2): mindiff = min(mindiff, max(abs(a - b) for a, b in zip(x, y)))
        if len(Lb) > 1:
            amb_l += 1
            # pares con vector etiquetado distinto pero el mismo multiconjunto: ¿todos son reetiquetados por automorfismo?
            noniso = False
            for (b1, c1), (b2, c2) in combinations(rows, 2):
                if c1 != c2 and sorted(c1) == sorted(c2) and not any(image(p, b1) == b2 for p in aut): noniso = True
            if noniso: amb_l_noniso += 1
            elif len(U) == 1: amb_l_iso_only += 1
    return dict(sig=len(groups), amb_u=amb_u, amb_l=amb_l, iso_only=amb_l_iso_only, noniso=amb_l_noniso,
                aut=len(aut), err=err, mindiff=mindiff)

if __name__ == '__main__':
    print('(1) Triangulaciones simpliciales de S² por fuerza bruta, hasta isomorfismo:')
    T = {}
    for n in (4, 5, 6):
        cl = all_triangulations(n); T[n] = cl
        print(f'  n={n}: {len(cl)} clase(s); grados', [sorted(sum(v in f for f in F) for v in range(n)) for F in cl])
    assert [len(T[n]) for n in (4, 5, 6)] == [1, 1, 2]
    GPT = {'oct': list(product((0, 1), (2, 3), (4, 5))),
           'sub': [(0, 3, 4), (0, 2, 4), (1, 2, 3), (1, 3, 4), (1, 2, 4), (0, 2, 5), (0, 3, 5), (2, 3, 5)]}
    for k, F in GPT.items():
        assert is_sphere(6, F) and canon(6, F) in {canon(6, G) for G in T[6]}
    print('  las dos de n=6 coinciden con el octaedro y la bipirámide subdividida de GPT')
    names = {4: ['tetraedro'], 5: ['bipirámide'], 6: []}
    tri = [('tetraedro', 4, T[4][0]), ('bipirámide', 5, T[5][0])]
    for F in T[6]:
        deg = sorted(sum(v in f for f in F) for v in range(6))
        tri.append(('octaedro' if deg == [4] * 6 else 'bip. subdividida', 6, F))
    print('\n(2) t = √2 exacto (a = π/4; defecto = Xπ/12 + Y·b):')
    print(f'  {"":17s} firmas  amb.multiconj  amb.etiq  (solo reetiq.)  (geom. distintas, mismo multiconj.)  |Aut|  err.ángulo')
    for name, n, F in tri:
        r = summarize(n, F, sqrt(2), exact_sqrt2=True)
        print(f'  {name:17s} {r["sig"]:6d}  {r["amb_u"]:13d}  {r["amb_l"]:8d}  {r["iso_only"]:14d}  {r["noniso"]:35d}  {r["aut"]:5d}  {r["err"]:.1e}')
    print('\n(3) t genérico en cada intervalo entre rupturas 5/4, 4/3, 3/2, 5/3 (defecto = Xπ/3 + Y·a + Z·b, coeficientes):')
    samples = [1.2 + 1e-3 * (sqrt(5) - 2), 1.3 + 1e-3 * (sqrt(3) - 1), 1.42 + 1e-3 * (sqrt(7) - 2),
               1.6 + 1e-3 * (sqrt(11) - 3), 1.8 + 1e-3 * (sqrt(13) - 3)]
    for t in samples:
        print(f'  t = {t:.6f}')
        for name, n, F in tri:
            r = summarize(n, F, t)
            md = f'{r["mindiff"]:.2e}' if r['amb_u'] else '—'
            print(f'    {name:17s} firmas {r["sig"]:5d}  amb.multiconj {r["amb_u"]:4d}  amb.etiq {r["amb_l"]:4d}'
                  f'  (solo reetiq. {r["iso_only"]:3d}, geom. distintas mismo multiconj. {r["noniso"]:3d})'
                  f'  separación mínima {md}  err {r["err"]:.1e}')
