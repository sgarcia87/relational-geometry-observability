# Auditoría de la fase XVII (geometría de correlaciones) — Claude, 1 diciembre 2026

## Verificación
- SHA256SUMS: 15/15 correctos.
  - `original_auditoria_XVI_1.zip` es byte a byte mi entrega.
  - `original_XVI_1.zip` es byte a byte el ZIP de la fase XVI.1 que recibí.
- `verify.py` con `python3 -I` en un directorio aislado: results.json idéntico; la salida estándar coincide con run.log.
- Spinoza y West: comprobé que la cita corresponde al resultado usado (arXiv:1609.00284). Según su resumen, dos grafos de grado máximo 2 tienen el mismo k-deck si cada ciclo tiene al menos k+1 vértices, cada camino al menos k−1 vértices y el número de aristas coincide.

## Comprobación independiente (`check_xvii.py`; código propio, exacto con Fraction)
1. **Circulante (1, a, b, a).**
   - La fórmula del determinante de cada trío y los autovalores se cumplen en toda la malla.
   - PSD(C) = PSD(B) = [a ≤ (1+b)/2] en toda la malla.
   - Hay 42 de 380 casos en que todos los tríos son PSD y el conjunto no.
   - Con a = 4/5 y b = 1/2: el determinante de cada trío es 11/100 y el autovalor mínimo de C es −1/10.
2. **dim = n − b(G) − 1.** Generé los grafos cúbicos etiquetados con otro algoritmo (inclusión y exclusión arista a arista) y calculé el rango exacto en Q, sin aritmética modular:
   - n = 6: 70 grafos; 10 bipartitos con dimensión 4 y 60 con dimensión 5.
   - n = 8: 19355 grafos; 840 con dimensión 6, 18480 con dimensión 7 y 35 desconexos con dimensión 7.
   - Todas las filas tienen el mismo histograma.
   - Polinomio característico exacto: K3,3 tiene 9/8 (×4) y 0 (×5); el prisma tiene 3/2, 9/8 (×2), 3/8 (×2) y 0 (×4).
   - Ambos tienen D_eff = 4 y media 7/16. Con n = 8, D_eff = 27/5 y media 17/44, según las fórmulas.
3. **Realización de Rademacher.** La covarianza es exactamente C en las 128 combinaciones de los dos testigos.
4. **Decks de ciclos.** El primer q en que los decks difieren es q = s, para s = 3, 5, 7, 9. Las dimensiones son 2s − 2 y 2s − 1.
5. **Mezcla.** Calculado exactamente: L(C) = ρ − C fuera de la diagonal, con ρ = 7/16.
6. **Controles.** El eneágono y las tres ternas dan media 7/16, dimensiones 2 y 3, y todas las correlaciones son positivas.

## Contribución
1. **La dimensión que falta es un modo latente invisible a segundo orden, no ausente** (`invisible_xvii.py`).
   - En K3,3, W = Z₀ + Z₁ + Z₂ − Z₃ − Z₄ − Z₅ (la suma alternada de la bipartición) tiene covarianza exactamente 0 con las 9 variables Y_e.
   - Aun así, con latentes de Rademacher, los datos revelan W casi entero: I(W;Y) = 2,30 de H(W) = 2,33 bits. Y fija W en 124 de los 128 resultados; solo es ambiguo con Z = ±z.
   - A cuarto orden ya se ve: Cov(W², Y_eY_f) = −3/4 para aristas con un extremo común.
   - Con latentes gaussianas, en cambio, W sería independiente de Y.
   - Consecuencia: la dimensión de la geometría d² = 2(1 − C) mide la estructura de segundo orden, no la información disponible. Dos organizaciones con la misma geometría pueden diferir a orden superior. Es la misma forma que la pregunta abierta de la consolidación: igual media, distinta organización. En la gravedad estocástica, el núcleo de ruido es también una función de orden superior.
   - Hay además un paralelo con XII: allí, las componentes de un grafo cuentan cargas conservadas extra; aquí, las componentes bipartitas cuentan modos invisibles.
2. **El rango exacto sobrevive al muestreo finito, no a la mezcla.** Con N muestras y la correlación muestral estandarizada:
   - K3,3 conserva sus 4 ceros exactos (< 1e−10) y el prisma sus 3, con N = 200, 2000 y 20000. Esos ceros vienen de relaciones lineales exactas entre las Y_e, como la suma alternada en un 4-ciclo.
   - Solo el cero del centroide se vuelve un autovalor pequeño, de 5e−4 a 3e−6, porque la estandarización rompe la condición de suma.
   - La mezcla, en cambio, levanta todos los ceros a la vez.
   - Lectura: el rango depende de mantener las etiquetas, igual que en XVI. Si se conservan las identidades, el muestreo no lo destruye; si se mezclan, se pierde.

## Archivos
`check_xvii.py`, `invisible_xvii.py` y sus salidas, más `salida_deff_n8.txt`. Ejecutar con `python3 -I`. El apartado de muestreo usa numpy; el resto, solo la biblioteca estándar.
