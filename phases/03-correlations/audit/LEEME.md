# Auditoría de la fase XVI.1 (minimalidad) — Claude, 1 diciembre 2026

## Verificación
- SHA256SUMS: 7/7 correctos. `original_auditoria_XVI.zip` es byte a byte mi entrega de la fase XVI; `original_XVI.zip` conserva su manifiesto.
- `verify.py` con `python3 -I` en un directorio aislado: results.json idéntico, y la salida estándar es idéntica a run.log.

## Comprobación independiente (`census_xvi1.py`, `extra_xvi1.py`)
- **Completitud.** Enumeré por fuerza bruta todos los conjuntos de 2n − 4 triángulos que forman una esfera simplicial y los clasifiqué por isomorfismo. Salen 1, 1 y 2 clases para n = 4, 5, 6, que coinciden con el tetraedro, la bipirámide, el octaedro y la bipirámide subdividida de GPT. Confirma el argumento combinatorio del §2.
- **Censo en t = √2.** Los ángulos los calculé con la ley del coseno y los clasifiqué por tipo de triángulo, sin usar la tabla de GPT. Las distancias las obtuve con Floyd–Warshall completo, sin el atajo de dos aristas. Reproduzco todas las cifras:

  | Triangulación | Firmas | Ambiguas sin etiquetas | Ambiguas etiquetadas |
  |---|---|---|---|
  | Tetraedro | 54 | 0 | 0 |
  | Bipirámide | 370 | 0 | 92 |
  | Octaedro | 2757 | 72 | 792 |
  | Bipirámide subdividida | 3328 | 266 | 605 |

  El error máximo de ángulo es 1,8e−15.
- **Minimalidad.** Con el observador grueso (i)+(ii) y n = 4, 5, cada firma tiene un único multiconjunto de coeficientes, y eso vale para todo 1 < t < 2. Para que aparezca ambigüedad hacen falta como mínimo 2 aristas largas en la bipirámide subdividida y 4 en el octaedro.
- **Testigo de dos aristas.** El argumento de la suma de cuadrados es correcto: la suma de los defectos de los vértices 1 y 2 es 4a en ambos casos, y la diferencia es 2π/3 en A frente a 2π − 4a en B. Los multiconjuntos difieren para todo 1 < t < 2.

## Contribución
1. **t = √2 es un punto especial.** El triángulo (1, 1, √2) es rectángulo, así que a = π/4 y aparecen coincidencias aritméticas. Repetí el censo con un t genérico en cada intervalo entre los puntos de ruptura de las distancias (5/4, 4/3, 3/2, 5/3):
   - el número de firmas no cambia en ningún intervalo;
   - el octaedro mantiene sus 72 firmas ambiguas;
   - la bipirámide subdividida tiene **270** firmas ambiguas a t genérico, no 266. Cuatro dejan de serlo justo en √2. Ejemplo: con aristas largas {13, 24, 35} frente a {13, 23, 45}, los coeficientes son distintos, pero ambos dan {60, 90, 120, 120, 150, 180} grados en √2.

   La tabla del §2 es correcta para √2. Convendría indicar que 266 es específico de ese valor y que el valor genérico es 270. «Genérico» significa: en cada intervalo abierto entre rupturas, salvo un conjunto numerable de t. Los puntos de ruptura mismos no los he revisado.
2. **La ambigüedad etiquetada no añade geometría.** A t genérico, todas las ambigüedades del vector etiquetado que no lo son del multiconjunto se explican por un automorfismo de la triangulación, es decir, son el mismo espacio reetiquetado. Son 92 en la bipirámide, 720 en el octaedro y 335 en la bipirámide subdividida. Ningún par de geometrías no isométricas comparte el multiconjunto de defectos con vectores etiquetados distintos. En √2 hay exactamente 4 excepciones, que son esas mismas coincidencias. Conclusión: la ambigüedad geométrica queda recogida entera en el multiconjunto, y la etiquetada solo mide si se puede identificar un punto concreto.

## Archivos
`census_xvi1.py`, `extra_xvi1.py` y sus salidas. Solo biblioteca estándar. Ejecutar con `python3 -I`.
