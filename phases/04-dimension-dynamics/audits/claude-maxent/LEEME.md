# Fase XVIII (Claude): ¿selecciona la información una dimensión? — 1 diciembre 2026

Continúa el «próximo paso» de XVII. Nota de trabajo. No es una teoría de la gravedad ni una derivación del espacio. La línea gravitatoria III–XVI sigue cerrada.

## Pregunta
XVII mostró que, sin restricciones, una regla simétrica selecciona la matriz equicorrelacionada, de dimensión máxima m − 1. Aquí se añaden restricciones locales y se pregunta:
1. ¿Qué dimensión tiene la geometría de correlaciones resultante?
2. Si la propia entropía elige además qué pares están restringidos (el grafo G), ¿qué dimensión prefiere?

## Modelo
Máxima entropía gaussiana con Σ_ii = 1 y Σ_ij = ρ en las aristas de G; los demás pares quedan libres. Es la selección de covarianza de Dempster (1972): la solución tiene la precisión K = Σ⁻¹ soportada en G.
- Resuelvo por Newton sobre el dual, con error < 1e−12 (un caso, 1e−10).
- En el toro 3D lo comparo con el ansatz simétrico K = αI − βA, que es exacto por transitividad: coinciden en todos los dígitos.

Comparo grafos con 216 nodos, todos 6-regulares y bipartitos, con el mismo número de aristas y la misma ρ. Solo cambia la topología:
- 1D: circulante C216(1, 3, 5).
- 2D: toro 12 × 18 con saltos (1,0), (0,1), (2,1).
- 3D: toro cúbico 6 × 6 × 6.
- Cuatro expansores aleatorios, generados con intercambios que conservan grados y bipartición.
- Bloques K6,6 disjuntos, y un anillo conexo de bloques K6,6.

## Resultados
1. **El rango de Schoenberg no es la dimensión física.** En todos los casos el rango de B es 215 = m − 1, la geometría completa. La dimensión de escala la fija el grafo de restricciones. El crecimiento de las bolas, N(1..4), lo muestra:
   - 1D: 7, 17, 27, 37 (lineal);
   - 2D: 7, 21, 43, 73;
   - 3D: 7, 25, 60, 108;
   - expansor: 7, 34, 111, 191 (exponencial).

   Un observador con las correlaciones etiquetadas recupera G exactamente: los 6 socios más correlacionados de cada nodo son sus vecinos, en 1296 de 1296 casos (1294 en el anillo de bloques, por un empate).
2. **La entropía elige ciclos cortos, no una dimensión intermedia.** Entropía por sitio h = (1/2m) log det Σ, con ρ = 0,15:

   | Topología | 4-ciclos por vértice | h |
   |---|---|---|
   | Bloques K6,6 disjuntos (dimensión 0) | 75,0 | −0,02859 |
   | Anillo de bloques K6,6 (conexo) | 66,7 | −0,02905 |
   | 1D | 40,0 | −0,03044 |
   | 2D | 24,0 | −0,03159 |
   | 3D | 12,0 | −0,03263 |
   | Expansores | ≈3 | −0,03356 a −0,03360 |

   El orden es el mismo con ρ = 0,05 y ρ = 0,10. A orden dominante, Δh = (ρ⁴/4)·Δ(4-ciclos por vértice): el coeficiente medido es 0,2495–0,2499 con ρ = 0,01. Equivale a que cada 4-ciclo suma 2ρ⁴ a log det Σ.
   - Interpretación: con las correlaciones locales fijadas, los ciclos cortos hacen redundantes las restricciones y reducen la información total, −½ log det Σ.
3. **Conclusión.** La entropía sola solo produce los extremos:
   - sin restricciones, el símplex de dimensión m − 1 (XVII);
   - con restricciones locales elegidas por entropía, cúmulos de dimensión 0.

   Una dimensión finita intermedia, como 3, exige otro ingrediente: un coste que penalice el agrupamiento y premie la conexión a gran escala. Es lo que hacen a mano modelos como quantum graphity (Konopka, Markopoulou y Severini, Phys. Rev. D 77, 104029, 2008), con términos de Hamiltoniano que favorecen regularidad y localidad y evitan el agrupamiento.

## Límites
- Solo la familia 6-regular bipartita y m = 216. Los triángulos, posibles en grafos no bipartitos, entrarían a orden ρ³.
- Gaussianas y máxima entropía. XVII muestra que el orden superior puede ver lo que el segundo orden no ve.
- El coeficiente ρ⁴/4 es una regularidad numérica con tres grafos, no una prueba.
- No he buscado bibliografía sobre el resultado concreto de los 4-ciclos; la relación entre entropía y ciclos cortos podría ser conocida.

## Archivos
- `xviii_maxent.py` → `salida_xviii_maxent.txt`, `results_xviii.json`.
- `xviii_extra.py` → `salida_xviii_extra.txt`.

Requieren numpy y networkx. Ejecutar con `python3 -I`.
