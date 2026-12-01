# Contribución: a igualdad de información local hasta W−1, ¿qué familia prefiere la máxima entropía?
# Límite ρ → 0 de Δh / (ρ^W / W) para G1 − G3 (predicción por ciclos de vuelta rectos: 2) y G2 − G3 (predicción: 1).
import sys, numpy as np, importlib.util
src = open('check_xix.py').read()
ns = {}
exec(src[src.index('def torus_maxent'):src.index('for W, a in ((6, 2)')], {'np': np}, ns)
torus_maxent = ns['torus_maxent']
for W, a in ((6, 2), (8, 2), (10, 2)):
    fam = {'G1': (W, W, W * a**6), 'G2': (W, W * a**3, W * a**3), 'G3': (W * a**2,) * 3}
    row = []
    for rho in (0.15, 0.10, 0.07, 0.05, 0.035):
        h = {k: torus_maxent(v, rho)[0] for k, v in fam.items()}
        u = rho**W / W
        row.append(f'ρ={rho}: {(h["G1"]-h["G3"])/u:.3f} / {(h["G2"]-h["G3"])/u:.3f}')
    print(f'W={W}, a={a}, N={W**3*a**6}: Δh(G1−G3)/(ρ^W/W) / Δh(G2−G3)/(ρ^W/W) → ' + '; '.join(row))
