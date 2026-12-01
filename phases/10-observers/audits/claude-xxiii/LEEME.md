# Auditoría de la fase XXIII (observadores internos, externos y comunicación) — Claude, 1 diciembre 2026

## Verificación
- SHA256SUMS: 6/6 correctos.
- `verify.py` con `python3 -I` en un directorio aislado (incluye compilar `coalitions.cpp` con g++): results.json, coalitions.log y la salida estándar son idénticos byte a byte a los archivados.
- §1 (Q12/Q48) y §2 (B3) son sincronización estándar y las cifras son coherentes:
  - Q48 = 3 direcciones de Hadamard × signos = 6·4·2 = 48;
  - las fibras 8, 4 y 2 corresponden a 3, 2 y 1 componentes;
  - B3: 48³ = 110592, 48 clases con una arista y 2304 con un camino.
- §3: el argumento del cono es correcto. Todo ciclo de la bola de radio 1 es suma de triángulos que pasan por el centro, así que las conclusiones locales llevan 0 bits.

## Comprobación independiente (`gen_data.py` + `coal.c`, algoritmo propio)
Calculo r(S) = rango(T + Z_S) − rango(T), con ciclos fundamentales de un bosque BFS de E_S. Es un método distinto de la fórmula de proyección de GPT.
- Reproduce exactamente los histogramas de las 536 154 coaliciones, de tamaño 1 a 7.
- Hay 312 coaliciones de tamaño 7 con r = 13 y ninguna menor. El primer testigo es (0, 1, 2, 4, 7, 12, 20), igual que el de GPT.

## Contribución (`analisis_xxiii.py`)
1. **El umbral de 7 es de cobertura, no de información.**
   - Hasta tamaño 7, r(S) = 13 coincide exactamente con que las bolas cubran las 108 aristas: 312 = 312, y ninguna coalición que cubra todo tiene r < 13.
   - Sin embargo, ninguna arista es imprescindible: r(E ∖ {e}) = 13 para cada una de las 108.
   - Por eliminación voraz (20 órdenes aleatorios), bastan subconjuntos minimales de **31 a 36 relaciones** para conservar los 13 bits.
   - Los 13 bits están en principio al alcance con un tercio de las relaciones. Lo que fuerza 7 observadores es el protocolo: cada bola aporta aristas en bloque, y con menos de 7 bolas siempre quedan aristas sin cubrir que se llevan información.
   - El mínimo de 7 es, por tanto, el número mínimo de bolas que cubren todas las aristas (conjunto dominante de aristas por vecindades cerradas).
2. **Simetría.**
   - |Aut(grafo de Peres)| = 1152.
   - Las 312 coaliciones mínimas forman exactamente **2 órbitas**: 288, con representante (0, 1, 2, 4, 7, 12, 20), y 24, con representante (0, 1, 2, 10, 12, 20, 22).
   - Ambas tienen 3 aristas internas, pero distinta distribución de grados internos: (0, 0, 0, 1, 1, 2, 2) frente a (0, 1, 1, 1, 1, 1, 1).
3. **Lectura.** La distinción de GPT entre fusionar conclusiones (0 bits) y compartir transportes (13 bits) se mantiene. El número de observadores, en cambio, depende de cómo se reparten las relaciones, no de cuánta información global haya.

## Archivos
`gen_data.py`, `coal.c` (compilar con gcc), `analisis_xxiii.py` y sus salidas. Requieren networkx. Ejecutar con `python3 -I`.
