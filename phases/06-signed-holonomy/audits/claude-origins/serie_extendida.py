# Extiende el orden de la serie formal EXACTA de GPT (función series de su verify.py, sin modificar) para localizar el resto de F₊ − F₋.
# Uso: python3 -I serie_extendida.py /ruta/a/verify.py
import sys, importlib.util
spec = importlib.util.spec_from_file_location('g', sys.argv[1]); g = importlib.util.module_from_spec(spec); spec.loader.exec_module(g)
for W in (4, 5, 6, 7, 8):
    edges = [(i, (i + 1) % W) for i in range(W)]; top = 3 * W - 2
    fp = g.series(g.mat(W, edges, [1] * W), edges, top); fm = g.series(g.mat(W, edges, [1] * (W - 1) + [-1]), edges, top)
    d = [a - b for a, b in zip(fp, fm)]
    nz = [(k, str(d[k])) for k in range(1, top + 1) if d[k] != 0]
    assert nz == [(W, '4'), (3 * W - 4, str(2 * W * (W - 1))), (3 * W - 2, str(-4 * W * W))]
    print(f'W={W}: coeficientes no nulos de F₊ − F₋ hasta orden {top}: {nz}')
print('Patrón (W = 4..8): F₊ − F₋ = 4ρ^W + 2W(W−1)ρ^(3W−4) − 4W²ρ^(3W−2) + O(ρ^(3W))')
