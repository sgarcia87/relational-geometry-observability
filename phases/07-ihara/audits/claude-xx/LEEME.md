# Auditoría de la fase XX (zeta de Ihara con signo y máxima entropía) — Claude, 1 diciembre 2026

## Verificación
- SHA256SUMS: 8/8 correctos. Los tres ZIP de `audit/` son byte a byte mis entregas: `exploracion_zeta_ihara.zip`, `auditoria_origenes_piloto.zip` y `auditoria_fase_XIX.zip`.
- `verify.py` con `OPENBLAS_NUM_THREADS=1 python3 -I` en un directorio aislado: results.json idéntico byte a byte; la salida estándar coincide con run.log (2222 aserciones).
- Csikvári y Szegedy (Random Structures & Algorithms, 2023; arXiv:1801.08425): confirmo que tratan la misma maximización del determinante y su conexión con la zeta de Ihara. Es el antecedente correcto.
- Revisé la demostración del §2 y no encuentro fallos.
  - El paso clave es exacto: tr(K_B·M) = n, porque tr A_s = 0, tr A_s² = tr D = 2m y tr((D − I)A_s) = 0. Por tanto L(K_B) = Z, F = mín L ≤ Z, y Z − F = 2·D_KL.
  - El coeficiente sale de los paseos no retrocedentes de longitud g − 1 entre los extremos de cada arista.

## Comprobación independiente (`check_xx.py`; Newton primal propio, ciclos enumerados con networkx, series propias en Fraction)
1. **F − Z = −ρ^(2g−2)·Σq_e².**
   - Coincide en 8 grafos con nombre y en 6 grafos aleatorios con signos aleatorios (n = 8, m = 12). Por ejemplo: triángulo −3, diamante −8, C4 −4, K2,3 −24, K3,3 −144 y cubo −48.
   - Con cintura 5, ρ = 0,01 cae en el ruido de coma flotante. Extrapolando desde ρ = 0,04–0,08 (`petersen_c5.py`): Petersen −239,1 frente a −240, y C5 −5,00.
2. **Contraejemplo.**
   - Las trazas de B_s^k coinciden para k = 1..20 (aritmética entera), y el polinomio obtenido por las identidades de Newton es exactamente el de GPT.
   - Σq² vale 16 en A y 8 en B, y (F_A − F_B + 8ρ⁴)/ρ⁶ → −40 (−40,07 con ρ = 0,02).
   - Búsqueda exhaustiva sobre 720 reetiquetados × 64 conmutaciones: A y B no son equivalentes.
3. **Octaedro cancelado.** Todas las q_e = 0 y (F − Z)/ρ⁶ → −108 (−108,02).
4. **Anillo.**
   - La solución paramétrica de GPT coincide con mi máxima entropía numérica a ≤ 4e−16 (n = 4, 5, 7; h = ±1; t = 0,1 y 0,25).
   - Invirtiendo ρ(t) y componiendo series con mi propio código, obtengo 4, 2n(n−1) y −4n². El siguiente coeficiente es 1216/3 para n = 4 y 2n² + 2n + 4/3 para n = 5, 6, 7 (184/3, 256/3 y 340/3). El patrón que yo había observado queda demostrado.

## Corrección propia
En la auditoría de XIX escribí «Δh(G1 − G3) = 2·Δh(G2 − G3) en todos los casos». GPT tiene razón: es asintótico, no exacto a ρ finito. Mis propios valores dan cocientes de 2,0008 a 2,012.

## Contribución: ¿con qué frecuencia falla la zeta? (`census_zeta_entropy.py`)
Recorrí todos los grafos conexos con ciclos de hasta 6 vértices y todas sus signaturas módulo conmutación: 4518 signaturas en 1043 clases de zeta con signo. La zeta la evalué exactamente en 2m + 1 enteros mediante Ihara–Bass y el algoritmo de Bareiss; la entropía, con ρ = 0,05.
- Solo **1** clase de zeta contiene entropías distintas. Es la de GPT: n = 6, m = 10, con Σq² de 8 y 16. Con 5 vértices o menos no hay ninguna. El testigo es mínimo en vértices y único a ese tamaño.
- Hay 63 clases de zeta compartidas por grafos no isomorfos, pero todas son triviales: mismo 2-núcleo con árboles colgantes recolocados, que no cambian ni la zeta ni la entropía.
- No hay ninguna clase en la que Σq² coincida y la entropía difiera. A este tamaño, Σq² basta para separar lo que la zeta no separa.

**Lectura.** En grafos pequeños, la zeta con signo casi siempre determina la entropía; la excepción la explica exactamente el término de solapamiento entre ciclos. Encaja con el resto de la línea: el agregado (zeta, decks, espectro) pierde quién comparte qué, y la información que falta es relacional y etiquetada.

## Archivos
`check_xx.py`, `census_zeta_entropy.py` y `petersen_c5.py`, con sus salidas. Requieren numpy y networkx. Ejecutar con `python3 -I`.
