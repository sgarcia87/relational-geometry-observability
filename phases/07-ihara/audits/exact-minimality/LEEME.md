# Test exacto: minimalidad y unicidad del contraejemplo de XX — Claude, 1 diciembre 2026

## Pregunta
¿Es el par de GPT (n = 6, m = 10; misma zeta de Ihara con signo, distinta máxima entropía) el único y el más pequeño? Hasta ahora estaba respaldado por un censo en coma flotante (XX) y por series hasta orden 10 (XXII), sin prueba a todos los órdenes.

## Método (todo exacto)
1. Todos los grafos conexos con ciclos de hasta 6 vértices (atlas de networkx) y todas sus signaturas módulo conmutación: 4518 signaturas.
2. Zeta con signo como polinomio exacto: det(I − uB_s), de grado ≤ 2m, evaluado en 2m + 1 enteros (Ihara–Bass y Bareiss). Resultan 1043 clases.
3. Equivalencia exacta por isomorfismo más conmutación: igualdad de holonomías de una base de ciclos tras cada isomorfismo (vf2pp).
4. Para cada clase de zeta con signaturas no equivalentes, se comparan los 2-núcleos con signo. Si son equivalentes, F coincide a todos los órdenes: las aristas de árbol aportan exactamente log(1 − ρ²) cada una (factorización de Markov o de cliques; Dempster y Grone–Johnson).

## Resultado
- 69 clases de zeta contienen signaturas no equivalentes.
- **68** se explican por árboles recolocados: los 2-núcleos con signo son equivalentes, así que F es idéntica a todos los órdenes. Incluye los 5 casos «del mismo grafo» que en XXII dejé abiertos: son K4 o K5 con un vértice colgante pegado en posiciones distintas respecto a la signatura. Lo confirman además la descomposición cordal exacta (cliques menos separadores) y la serie hasta orden 10.
- **1** no se explica: el testigo de GPT, cuya F difiere a orden 4 (−25 frente a −17).

**Conclusión (exacta).** Entre los grafos conexos de hasta 6 vértices, el par de GPT es, salvo isomorfismo y conmutación, el único ejemplo de misma zeta con signo y distinta entropía de máxima información. Con 5 vértices o menos no existe ninguno. La pregunta abierta de XXII queda resuelta.

## Literatura (búsqueda dirigida, no exhaustiva)
- La zeta de grafos con signo y su invariancia por conmutación son conocidas. Para grafos regulares, igual zeta equivale a igual espectro.
- Hay pares de grafos sin signo con la misma zeta de Ihara (Cooper; Storm, 2010).
- Csikvári y Szegedy (§7.2) prueban la cota zeta ≥ máxima entropía.
- No he encontrado ni el coeficiente −ρ^(2g−2)·Σq_e² ni un par con signo de misma zeta y distinta entropía de máxima información. Eso no prueba novedad.

## Archivos
`censo_xx_exacto.py` (base), `test_nucleos.py` (test decisivo) y `test_cordal.py` (comprobación cordal), con sus salidas. numpy y networkx. Ejecutar con `python3 -I` en este directorio.
