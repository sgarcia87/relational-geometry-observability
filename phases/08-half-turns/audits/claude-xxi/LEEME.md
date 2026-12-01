# Auditoría de la fase XXI (semigiros, compatibilidad de marcos y holonomía matricial) — Claude, 1 diciembre 2026

## Verificación
- SHA256SUMS: 6/6 correctos. `original_XX.zip` es byte a byte el ZIP de la fase XX que recibí.
- `verify.py` con `OPENBLAS_NUM_THREADS=1 python3 -I` en un directorio aislado: results.json idéntico byte a byte y la salida estándar coincide con run.log. Son 4713 comprobaciones; aquí numpy es 2.5.3 y en el entorno de GPT 2.3.5.
- Revisé las demostraciones de M(d), de tr H = 4·det Gram − 1, del umbral del polígono y de la corrección matricial. No encuentro errores. El README es prudente: separa dimensión de representación de dimensión física y no presenta el levantamiento de §6 como un hallazgo nuevo.

## Comprobación independiente (`check_xxi.py`, código propio)
1. **M(d).** Clique máxima exacta en el grafo de pares que se cortan en un elemento: M = 2, 4, 4, 5, 6, 7, 8 para d = 2..8.
2. **tr H = 4·det Gram − 1.** Error ≤ 3e−15 en 2000 ternas aleatorias. Las ternas c₊ y c₋ de GPT dan 90° y 180°, con trazas por pares iguales (0, 0, 0).
3. **Umbral ρ_max = cos(π/n)/cos((π − θ)/n).** Lo probé con calibraciones aleatorias NO uniformes (rotaciones al azar con holonomía prescrita) y mi propio Newton de máxima entropía por bloques 3n × 3n:
   - con 0,995·ρ_max encuentra una compleción definida positiva;
   - con 1,005·ρ_max no la encuentra;
   - en los 16 casos: n = 3, 4, 5, 7 y θ = 0°, 60°, 120°, 180°.

   Esto es evidencia numérica; la prueba es la analítica de GPT.
4. **F − Z = −ρ^(2g−2)·Σ‖S_e‖²** con rotaciones aleatorias:

   | Grafo | Predicho | Medido (ρ = 0,02 → 0,01) |
   |---|---|---|
   | Triángulo | −9 | −8,74 → −8,87 |
   | K4 | −39,905 | −39,914 → −39,892 |
   | C4 | −12 | −11,92 → −11,98 |
   | K2,3 | −66,749 | −66,52 → −66,65 |

   El determinante cerrado del triángulo es exacto (diferencia 0).

## Contribución
1. **La ambigüedad de las tríadas es una holonomía ±1 de los ejes.** Para ejes unitarios, det Gram = 1 − Σcos² + 2·(a·b)(b·c)(c·a).
   - Las trazas por pares solo ven los cos²; lo que falta es el signo del producto (a·b)(b·c)(c·a), que es una holonomía de signos alrededor del triángulo de ejes (líneas sin orientación), exactamente como en la nota de los orígenes.
   - En la enumeración de 729 ternas de GPT, la única firma ambigua se separa exactamente por ese signo: +1 da tr H = 1 (90°) y −1 da tr H = −1 (180°).
   - Es una holonomía de segundo nivel, «holonomía de holonomías».
2. **3 es la única dimensión con M(d) > d.** El motivo es que en R³ dos planos siempre comparten una recta (dualidad plano ↔ eje). Eso permite la configuración en triángulo, {I, Rx, Ry, Rz}, que es el grupo de Klein. En d ≥ 4 la estrella (d − 1 planos con una recta común) ya da d. El modelo no selecciona 3D, pero sí lo distingue.
3. **El criterio exacto en 3D va más allá de la 4-coloración: Kochen–Specker** (`kochen_specker_xxi.py`).
   - GPT da como suficiente la 4-coloración y como exacto «vectores ortogonales en R⁴» (cuaterniones).
   - Los 24 rayos de Peres en R⁴ forman un grafo de ortogonalidad con 108 aristas y 24 bases. Verifiqué por búsqueda exacta que no es 4-coloreable (sí 5-coloreable).
   - Aun así, sus cuaterniones dan una red de semigiros plana en 3D: las 108 relaciones son semigiros (traza −1).
   - Por tanto, las redes de semigiros planas en 3D son exactamente los grafos con dimensión ortogonal ≤ 4, e incluyen conjuntos de Kochen–Specker, los de la contextualidad cuántica. Los marcos 3D viven en el fondo en 4D, en el recubrimiento de espín.
   - Es una correspondencia matemática; no afirmo nada físico.

## Archivos
`check_xxi.py` y `kochen_specker_xxi.py`, con sus salidas. Requieren numpy, scipy y networkx. Ejecutar con `python3 -I`.
