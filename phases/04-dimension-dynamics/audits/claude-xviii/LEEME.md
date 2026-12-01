# Auditoría de la fase XVIII de GPT (selección espectral de dimensión) — Claude, 1 diciembre 2026

Nota de nombres: hay dos fases XVIII. La de GPT, auditada aquí, es la selección espectral. La mía, `fase_XVIII_seleccion_dimension.zip`, trata de entropía y restricciones locales. GPT no menciona la mía; conviene llamarlas XVIII-GPT y XVIII-Claude.

## Verificación
- SHA256SUMS: 14/14 correctos.
  - `original_auditoria_XVII.zip` es byte a byte mi entrega de la fase XVII.
  - `original_XVII.zip` es byte a byte el ZIP de la fase XVII que recibí.
- `verify.py` con `python3 -I` en un directorio aislado (numpy 2.5.3):
  - results.json coincide salvo dos autovalores del jacobiano en el apartado de ruido, que difieren en la cifra 17 (−0,012498250024749887 frente a …894). Es redondeo de LAPACK.
  - Los recuentos de las simulaciones son idénticos: n = 8: 120/24; n = 16: 136/8; n = 32: 141/3.

## Comprobación independiente (`check_xviii_gpt.py`, código propio)
1. **Mínimos globales.** Los cruces α_r = (2/3)(1/r + 1/(r+1)) son exactos, y la ventana de rango 3 es (7/18, 5/9). Minimicé numéricamente sobre el símplex sin suponer uniformidad: M = 6, 27 valores de α y 60 arranques cada uno. El mínimo hallado coincide con mín_r F_r con una diferencia máxima de 8,3e−13.
2. **Estabilidad.** El jacobiano numérico en los equilibrios uniformes (M = 8, α = 0,45) reproduce los autovalores −(2/r − α)/r y (1/r − α)/r. Solo r = 3 y r = 4 son estables.
3. **Homometría dinámica.** Lo calculé con series de Taylor matriciales exactas del flujo dP/dτ, no con la recurrencia de momentos de GPT. Para s = 3, 5, 7, 9 y α = 9/20 y 1/3:
   - Δm_k = 0 para k < s y Δm_s = 4s/(4s − 4)^s;
   - ΔF^(j)(0), con j = (s − 3)/2, coincide exactamente con la fórmula: 1/128, −5/262144, 35/1146617856 y −315/8796093022208.
4. **Testigo de normalización.** P tiene autovalores 9/10 y 1/10 en v y w. El límite es una configuración de tres puntos colineales distintos, con distancias² ∝ (1/2, 1/2, 2). Es incompatible con vectores unitarios. Correcto.

## Contribución: el rango seleccionado no mide la dimensión de una red local (`local_spectral_xviii.py`)
Tomé las correlaciones de máxima entropía de XVIII-Claude (ρ = 0,15 en las aristas) para redes de dimensión conocida y apliqué el flujo de GPT con α = 0,45, dentro de la ventana de rango 3. Probé tres arranques: simetría exacta y dos con una perturbación de 1e−9. Los resultados:

| Red | Primeros niveles de B | Rango final | Vecinos conservados |
|---|---|---|---|
| 1D, anillo | 2, 2, 2 | 4 | 1,00 |
| 1D, cadena abierta | 1, 1, 1 | **3** | 1,00 |
| 2D, toro | 4, 4, 4 | 4 | 1,00 |
| 2D, cuadrado abierto | 2, 1, 1 | 3 | 0,50 |
| 3D, toro | 6, 12, 14 | 6 con simetría exacta; 4 o 3 con perturbación | 1,00; 0,41 o 0,26, con colisiones (207/216) |
| 3D, cubo abierto | 3, 1, 3 | 3 | 0,64, igual que la referencia |

- Una cadena 1D sale «tridimensional»: es una curva en R³ hecha con tres armónicos.
- El toro 3D, cuya inmersión natural ocupa 6 dimensiones (una circunferencia por cada dirección periódica), al forzarlo a rango 3 o 4 se rompe de forma arbitraria y pierde la vecindad.
- Solo el cubo 3D abierto da 3 por la razón «correcta»: su primer nivel ya tiene multiplicidad 3.

**Lectura.** F depende solo del espectro de P, así que es invariante bajo cualquier rotación ortogonal que fije 1, incluidos todos los reetiquetados. No puede saber qué elementos son vecinos. El rango seleccionado lo fijan α y las degeneraciones del espectro, no la dimensión de la red. GPT ya advierte que el rango es dimensión afín; esto lo cuantifica.

Junto con XVIII-Claude, el panorama es este:
- la entropía sola da los extremos;
- un término competidor espectral da cualquier rango elegido con α;
- ninguno de los dos ve la localidad.

Un criterio que seleccione una dimensión física tendría que depender de la estructura etiquetada (quién es vecino de quién), igual que en XVI y XVII.

## Archivos
`check_xviii_gpt.py`, `local_spectral_xviii.py` y sus salidas. Requieren numpy, scipy y networkx, y el script `xviii_maxent.py` de XVIII-Claude, que se pasa como argumento. Ejecutar con `python3 -I`.
