# Auditoría de «Retorno a los orígenes: perspectivas, polaridad y holonomía» — Claude, 1 diciembre 2026

## Verificación
- SHA256SUMS: 4/4 correctos.
- `verify.py` con `OPENBLAS_NUM_THREADS=1 python3 -I` en un directorio aislado: results.json idéntico byte a byte y la salida estándar coincide con run.log. Son 5645 aserciones exactas.
- No he recibido los manuscritos, así que no puedo verificar el §1 (mapa de páginas). Sus advertencias interpretativas me parecen correctas: ni el ± ni el centro del cubo implican dimensión física.

## Comprobación independiente (`check_holonomia.py`; Newton propio en coma flotante, sin la serie de GPT)
1. **Umbral ρ ≤ cos(π/W) del anillo negativo.**
   - La Gram de ángulos kπ/W da |x_e| = cos(π/W), holonomía −1 y rango 2.
   - Las desigualdades de Barrett–Johnson–Tarazaga para ciclos se cumplen con ρ = 0,999·cos(π/W) y ρ = cos(π/W), y fallan con 1,001·cos(π/W), para W = 3, 4, 5, 6, 8 y 12.
2. **Coeficiente 2·h(C).** (F₊ − F₋)/(4ρ^W) → 1 para W = 4, 5, 6 y 8.
3. **Escalera.** Las plaquetas son todas +1, y (F₊ − F₋)/(8ρ^W) → 1 con corrección de orden ρ². Para W = 4: 1,0555, 1,0179 y 1,0049 con ρ = 0,2, 0,1 y 0,05.
4. **K4.** 8 clases de conmutación (2^(m−n+c)), cada una con un único vector de holonomías de triángulos y todos distintos.

## Contribución
1. **Es la zeta de Ihara con signo.** Comprobé la identidad de Ihara–Bass con signos a precisión de máquina (≤ 5e−16) en un anillo, una escalera y K4.
   - En el anillo, F₊ − F₋ coincide con 2·log[(1 + ρ^W)/(1 − ρ^W)], la diferencia de las zetas con signo, hasta 5 o 6 cifras con ρ = 0,3.
   - Lectura: cada primo P del grafo (ciclo primitivo no retrocedente con orientación) aporta h(P)·ρ^ℓ(P) a la entropía. El coeficiente 2h(C) de GPT son las dos orientaciones del ciclo.
   - Une esta nota con la fase XIX. Allí, las vueltas alrededor de una dirección compacta eran primos de longitud W; aquí, los ciclos de holonomía −1 son primos de longitud W. Mismo umbral W, mismo mecanismo.
2. **El resto es mucho menor que O(ρ^(W+2)).** Extendí la serie exacta de GPT (`serie_extendida.py`, usando su función `series` sin modificar). Para W = 4 a 8:

   F₊ − F₋ = 4ρ^W + 2W(W − 1)·ρ^(3W − 4) − 4W²·ρ^(3W − 2) + O(ρ^(3W)).

   Todos los órdenes entre W + 1 y 3W − 5 son exactamente cero. Mi ajuste en coma flotante, independiente, da órdenes aparentes de 7,8, 13,5 y 19,5 para W = 4, 6 y 8 (3W − 4 = 8, 14, 20). La señal de holonomía es un término puro de primo, sin contaminación hasta orden 3W − 4. El patrón está comprobado con W = 4 a 8, no demostrado.
3. **La entropía prefiere la coherencia de signos.** F₊ > F₋ en todos los casos. Además, la frustración reduce la correlación máxima admisible, de 1 a cos(π/W). La máxima entropía prefiere relaciones balanceadas (holonomía +1), pero esa preferencia solo es observable a orden ρ^W. Un observador con menos de W elementos no la ve, igual que en XIX.

## Archivos
`check_holonomia.py` (numpy), `serie_extendida.py` (necesita el `verify.py` de GPT como argumento) y sus salidas. Ejecutar con `python3 -I`.
