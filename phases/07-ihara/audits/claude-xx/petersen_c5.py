# Control de precisión: en cintura 5 el residuo es ~ρ⁸ y con ρ = 0,01 cae en el ruido de coma flotante.
# Se ajusta c(ρ) = (F − Z)/ρ^(2g−2) ≈ c0 + c1·ρ con ρ moderados y se extrapola a ρ → 0.
import numpy as np, networkx as nx
src = open('check_xx.py').read(); ns = {}
exec(src[:src.index("print('1.")], ns)
for name, G in (('Petersen', nx.petersen_graph()), ('C5', nx.cycle_graph(5))):
    n = G.number_of_nodes(); E = [tuple(sorted(e)) for e in G.edges()]; s = [1] * len(E)
    g, q = ns['q_and_g'](n, E, s); pred = -sum(x * x for x in q)
    rs = np.array([0.08, 0.06, 0.05, 0.04]); cs = np.array([(ns['maxent_logdet'](n, E, [r] * len(E)) - ns['Z_of'](n, E, s, r)) / r**(2*g-2) for r in rs])
    c0 = np.polyfit(rs, cs, 2)[-1]
    print(f'{name}: predicho {pred}; c(ρ) = {np.round(cs, 3).tolist()} para ρ = {rs.tolist()}; extrapolado a ρ→0: {c0:.2f}')
