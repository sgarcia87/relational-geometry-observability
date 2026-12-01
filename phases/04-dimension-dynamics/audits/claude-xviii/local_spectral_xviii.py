# Contribución: ¿recupera la selección espectral de GPT la dimensión de una red local?
# Correlaciones de máxima entropía (ρ = 0,15 en las aristas) de redes 1D, 2D y 3D, periódicas y abiertas; flujo replicador con α = 0,45
# (ventana de rango 3: 7/18 < α < 5/9). Se mide el soporte final y si la geometría resultante conserva la vecindad de la red.
import numpy as np, networkx as nx, sys, importlib.util
spec = importlib.util.spec_from_file_location('x', sys.argv[1]); X = importlib.util.module_from_spec(spec); spec.loader.exec_module(X)
def flow(p, a=0.45, T=8000.0, dt=0.5, eps=0.0, seed=0):
    lp = np.log(np.maximum(p, 1e-300))
    if eps: lp = lp + eps * np.random.default_rng(seed).standard_normal(len(p))
    def rhs(lp):
        q = np.exp(lp - lp.max()); q /= q.sum(); g = q * q - a * q; return -(g - (q * g).sum())
    for _ in range(int(T / dt)):
        k1 = rhs(lp); k2 = rhs(lp + dt / 2 * k1); k3 = rhs(lp + dt / 2 * k2); k4 = rhs(lp + dt * k3)
        lp = lp + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    q = np.exp(lp - lp.max()); return q / q.sum()
def grid(shape, periodic):
    G = nx.grid_graph(dim=list(shape), periodic=periodic); G = nx.convert_node_labels_to_integers(G)
    return G.number_of_nodes(), sorted((min(u, v), max(u, v)) for u, v in G.edges())
def score(Y, E, n):
    D = ((Y[:, None, :] - Y[None, :, :])**2).sum(-1); nb = {i: set() for i in range(n)}
    for u, v in E: nb[u].add(v); nb[v].add(u)
    hit = tot = 0
    for i in range(n):
        k = len(nb[i]); order = [j for j in np.argsort(D[i]) if j != i][:k]
        hit += len(nb[i] & set(order)); tot += k
    return hit / tot, len({tuple(np.round(y, 9)) for y in Y})
cases = [('1D anillo 216', grid((216,), True)), ('1D cadena abierta 216', grid((216,), False)),
         ('2D toro 15×15', grid((15, 15), True)), ('2D cuadrado abierto 15×15', grid((15, 15), False)),
         ('3D toro 6×6×6', grid((6, 6, 6), True)), ('3D cubo abierto 6×6×6', grid((6, 6, 6), False))]
for name, (n, E) in cases:
    S, K, h, err, it = X.maxent(n, E, 0.15); assert err < 1e-9
    J = np.eye(n) - np.ones((n, n)) / n; lam, V = np.linalg.eigh(J @ S @ J)
    o = np.argsort(-lam)[:n - 1]; lam, V = lam[o], V[:, o]; p0 = lam / lam.sum()
    shells = []; i = 0
    while len(shells) < 4:
        j = i
        while abs(p0[j + 1] - p0[i]) < 1e-9 * p0[0]: j += 1
        shells.append(j - i + 1); i = j + 1
    psym = p0.copy(); i = 0
    for m_ in shells: psym[i:i + m_] = p0[i:i + m_].mean(); i += m_
    print(f'{name}: multiplicidades de los primeros niveles {shells}')
    for label, p, eps, seed in (('simetría exacta', psym, 0, 0), ('ruptura 1e-9, semilla 0', p0, 1e-9, 0), ('ruptura 1e-9, semilla 1', p0, 1e-9, 1)):
        q = flow(p, eps=eps, seed=seed); sup = np.where(q > 1e-6)[0]
        sc, dist = score(V[:, sup] * np.sqrt(q[sup]), E, n)
        print(f'   {label:24s} soporte final {len(sup)}; puntos distintos {dist}/{n}; vecinos conservados {sc:.2f}')
    r0 = shells[0]; sc, dist = score(V[:, :r0], E, n)
    print(f'   referencia (primer nivel completo, {r0} modos): puntos distintos {dist}/{n}; vecinos conservados {sc:.2f}')
