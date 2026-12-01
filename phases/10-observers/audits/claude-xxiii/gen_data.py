# Genera los datos del grafo de Peres (rayos en orden lexicográfico, aristas, triángulos, bolas) para el programa C propio.
import itertools
rays = sorted({tuple(int(i == k) for i in range(4)) for k in range(4)} |
              {tuple(1 if k == i else (s if k == j else 0) for k in range(4)) for i, j in itertools.combinations(range(4), 2) for s in (1, -1)} |
              {(1,) + s for s in itertools.product((1, -1), repeat=3)})
E = [(i, j) for i, j in itertools.combinations(range(24), 2) if sum(a * b for a, b in zip(rays[i], rays[j])) == 0]
idx = {e: k for k, e in enumerate(E)}
adj = {v: set() for v in range(24)}
for i, j in E: adj[i].add(j); adj[j].add(i)
T = [c for c in itertools.combinations(range(24), 3) if all(b in adj[a] for a, b in itertools.combinations(c, 2))]
with open('peres.txt', 'w') as f:
    f.write(f'{len(E)} {len(T)}\n')
    for i, j in E: f.write(f'{i} {j}\n')
    for a, b, c in T: f.write(f'{idx[(a,b)]} {idx[(a,c)]} {idx[(b,c)]}\n')
    for v in range(24):   # aristas del subgrafo inducido por la bola cerrada de radio 1
        ball = adj[v] | {v}; es = [idx[e] for e in E if e[0] in ball and e[1] in ball]
        f.write(' '.join(map(str, [len(es)] + es)) + '\n')
print('rayos (base cero):', {k: rays[k] for k in (0, 1, 2, 4, 7, 12, 20)})
