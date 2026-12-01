# Auditoría de la fase XXII (levantamientos de espín en el grafo de Peres) — Claude, 1 diciembre 2026

## Verificación
- SHA256SUMS: 7/7 correctos.
  - `original_XXI.zip` es byte a byte el ZIP de la fase XXI que recibí.
  - `original_auditoria_XX.zip` y `original_auditoria_XXI.zip` son byte a byte mis entregas.
- `verify.py` con `python3 -I` en un directorio aislado: results.json idéntico byte a byte, y la salida estándar coincide con run.log.
- Comprobé la cita de Waegell y Aravind (2011, paridad de Kochen–Specker en los 24 rayos de Peres) en la fase anterior. GPT separa correctamente contextualidad y ambigüedad de levantamiento, con los controles C4 y K4. Matiza bien mi comentario de XXI.

## Comprobación independiente (código propio)
1. **Censo** (`check_xxii.py`): 24 vértices, 108 aristas, 96 triángulos, 504 4-ciclos (288 sin cuerda) y 24 bases. Espacio de ciclos de dimensión 85, triángulos de rango 72, triángulos más cuadrados de rango 85: **13 bits**.
2. **Código.** Dimensión 13 y distancia mínima 48, alcanzada por 18 palabras.
3. **Entropía.**
   - Serie de Taylor exacta propia (`serie_exacta_xxii.py`): F escalar = −108ρ² + 192ρ³ + 90ρ⁴ (plano) y −102ρ⁴ (testigo). Coincide con GPT. La diferencia escalar es 192ρ⁴ = 4·48ρ⁴ (exacto) + 256ρ⁵ − 3584ρ⁶ − 34304ρ⁷ + …
   - Cálculo numérico con bloques 4×4 de cuaterniones sin reducción de gauge, matriz 96×96 (`entropia_espin_xxii.py`):
     - F_espín/F_escalar = 4,0000000000, lo que confirma la reducción de GPT;
     - ΔF/ρ⁴ = 781,7 con ρ = 0,02, frente a 781,65 de la serie exacta: 768 + 1024ρ − 14336ρ² − …
   - Los términos siguientes son grandes porque el grafo es denso (grado 9): a ρ = 0,03 corrigen un 2 %.

## Contribución
1. **Los 13 bits son la topología del complejo de perspectivas.** Homología del complejo de cliques de Peres (vértices, aristas, 96 triángulos y 24 bases como tetraedros): b₀, b₁, b₂, b₃ = 1, 13, 0, 0, igual sobre Q que sobre GF(2), sin torsión; χ = −12.
   - Los 13 bits ocultos son exactamente los 13 «agujeros» de primera homología.
   - Las 24 bases rellenan todos los 2-ciclos.
   - La información global oculta es topológica, como ya ocurría desde XIX.
2. **El código [504, 13, 48] es muy redundante.**
   - 216 coordenadas son siempre cero: los cuadrados con cuerda, determinados por los triángulos.
   - Los 288 cuadrados sin cuerda dan solo 153 comprobaciones de paridad distintas: 144 aparecen una vez y 9 aparecen 16 veces cada una.
   - Sin repeticiones, el código es **[153, 13, 33]**. La distancia 48 de una palabra mínima es 32 comprobaciones distintas más una repetida 16 veces.
   - «Corrige 23 errores» cuenta 16 copias de la misma medida como independientes. Con medidas distintas se corrigen 16.
3. **Respuesta a la objeción sobre mi censo de XX: versión exacta** (`censo_xx_exacto.py`, `inspect_same_graph.py`). La equivalencia la decido ahora por isomorfismo más conmutación (holonomías de una base de ciclos), sin entropía en coma flotante ni hash WL. La entropía se compara con series exactas hasta orden 10. Hasta 6 vértices hay 69 clases de zeta con signaturas no equivalentes:
   - 63 corresponden a grafos subyacentes distintos con el mismo 2-núcleo (árboles colgantes recolocados). Sus series de F coinciden hasta orden 10, como implica la factorización de Markov.
   - 1 (n = 5, m = 7) es una negación global, s₂ ≈ −s₁, con serie par hasta orden 10. Numéricamente es igual a 1e−16 con ρ = 0,2 y 0,3.
   - 4 (n = 6, m = 11) tienen el mismo grafo y no están relacionadas por negación. F coincide hasta orden 10 y numéricamente a ≤ 2e−16. Es una equivalencia oculta sin explicar: pregunta abierta.
   - **1** es el testigo de GPT (n = 6, m = 10): F difiere a orden 4 (−25 frente a −17).

   Conclusión exacta: hasta 6 vértices, el testigo de GPT es la única clase con entropía distinta a algún orden ≤ 10. Que no haya testigos más pequeños queda respaldado hasta orden 10, no demostrado a todos los órdenes.

## Archivos
`check_xxii.py`, `entropia_espin_xxii.py`, `serie_exacta_xxii.py`, `censo_xx_exacto.py` e `inspect_same_graph.py`, con sus salidas. Requieren numpy y networkx. Ejecutar con `python3 -I`.
