# AIv1 — Fase XVII: compatibilidad informacional y dimensión euclídea

Nota de trabajo · 1 diciembre 2026. Investigación dirigida por Sergi Garcia Mecinas, con derivaciones y cómputos asistidos por IA. Sin revisión humana ni prioridad bibliográfica establecida. La línea gravitatoria III–XVI sigue cerrada; esta fase estudia exclusivamente una geometría de correlaciones y su observabilidad. No es una derivación del espacio-tiempo.

## 0. Continuidad y auditoría XVI.1

Se conservan byte a byte `original_XVI_1.zip` y `original_auditoria_XVI_1.zip`. El segundo es la auditoría adjunta por Claude. Sus cinco entradas en SHA256SUMS se verificaron. Los dos scripts (`audit/census_xvi1.py` y `audit/extra_xvi1.py`) se ejecutaron con `python -I` y sus salidas se compararon byte a byte con las dos salidas originales: coincidencia exacta. Los scripts de auditoría describen también una reproducción anterior del ZIP XVI.1, que no se ha repetido en esta fase.

| Triangulación | Firmas | Ambiguas de multiconjunto en t=√2 | Ambiguas simbólicas genéricas (intervalos probados) |
|---|---:|---:|---:|
| Tetraedro | 54 | 0 | 0 |
| Bipirámide | 370 | 0 | 0 |
| Octaedro | 2757 | 72 | 72 |
| Bipirámide subdividida | 3328 | 266 | 270 |

La cifra 266 del censo anterior era correcta en √2; la cifra genérica es 270 en los intervalos examinados. El observador O incluye incidencias por vértice, formas globales de caras y distancias etiquetadas de caminos de aristas entre no adyacentes. No es un simple histograma de longitudes. La auditoría comprueba la equivalencia por automorfismo de los pares con vector de defectos diferente pero multiconjunto igual dentro de las fibras estudiadas, salvo cuatro firmas especiales en √2. No implica que el multiconjunto de defectos sea un invariante completo de isometría ni que todos los valores excepcionales de t estén clasificados. Los puntos de ruptura no se verifican aquí. Se conservan las minimalidades anteriores (5 vértices para objetivo local etiquetado, 6 para multiconjunto), en su dominio exacto de validez. No se modifica la consolidación de Claude.

## 1. Geometría de correlaciones: definición y compatibilidad

Sean m elementos con una matriz real simétrica C, C_ii=1. Se elige el mapa d_ij²=2(1−C_ij). Sean J=I−11^T/m y B=JCJ. Por el criterio conocido de Schoenberg / escalamiento multidimensional clásico, d admite una representación euclídea iff B es positiva semidefinida, con dimensión afín mínima rank(B); para puntos coincidentes hablamos de pseudodistancia. Si C es una matriz conjunta válida de correlaciones reales, C es PSD y por tanto también B. No se confundan ambas condiciones: C PSD es más exigente que B PSD. Estas longitudes son adimensionales y el mapa es una elección, no una ley física.

La coherencia cuántica no es necesaria para este tipo de geometría. Por ejemplo C=I (variables independientes) produce un simplex regular de m−1 dimensiones. C=11^T produce un solo punto. Si C=(1−rho)I+rho 11^T, con −1/(m−1)≤rho<1, B=(1−rho)J y el rango permanece m−1 aun si rho se aproxima a 1. Solo se reduce el tamaño hasta el colapso en rho=1. Mayor correlación media no implica menor dimensión antes de ese límite.

### Compatibilidad local no suficiente

Considérese C circulante de cuatro elementos, primera fila (1,a,b,a). Con 0≤a,b<1, cada par es válido. Cada submatriz principal de orden 3 tiene determinante (1−b)(1+b−2a²); por los menores principales, es PSD iff a²≤(1+b)/2. La matriz completa tiene autovalores 1+2a+b, 1−b (dos veces), 1−2a+b. La condición global PSD es a≤(1+b)/2, y coincide aquí con la PSD de B. El intervalo (1+b)/2 < a ≤ sqrt((1+b)/2) es no vacío para b<1: es posible tener compatibilidad de cada trío pero no del conjunto, incluso con correlaciones próximas a uno. Para a=4/5,b=1/2, los cuatro triples son definidos positivos (det=11/100), pero B tiene el autovalor −1/10. Las distancias aún satisfacen las desigualdades triangulares; no es una imposibilidad de toda geometría métrica, solo de una representación euclídea exacta y de una única matriz de correlación conjunta. El script comprueba 42 casos de este tipo en una malla racional de 380 configuraciones (a=i/20, i=1,...,19; b=j/20, j=0,...,19).

## 2. Construcción relacional: misma cantidad y distribución de correlaciones, distinta dimensión

Sea G un grafo simple con n vértices latentes y m aristas. Los elementos observados son las aristas (no los vértices latentes). Para e={u,v} defínase el vector de incidencia no orientada x_e = e_u+e_v, con e_u los vectores coordenados de un espacio auxiliar de n modos. Sea X la matriz con estas filas. Se añade una componente común (un modo de referencia independiente). El Gram normalizado es

    C = (1/4) 11^T + (3/8) XX^T.

Tiene diagonal 1 y correlaciones 5/8 para aristas distintas que comparten un extremo, 1/4 para aristas disjuntas. C es PSD por construcción y todas las correlaciones son estrictamente positivas. No se proporcionan coordenadas espaciales, aunque sí una estructura de incidencia latente y modos auxiliares, elegidos de antemano. Su dimensión afín se deduce de los datos relacionales, no de un espacio físico.

**Proposición.** Si b(G) es el número de componentes bipartitas (contando vértices aislados), y m>0, la dimensión afín de esta geometría es n−b(G)−1.

Prueba: ker X son las asignaciones z tales que z_u+z_v=0 en cada arista. En una componente conexa bipartita hay un grado libre de signo alternado; en una componente con ciclo impar la asignación debe ser cero. Por tanto rank(X)=n−b(G), que es la identidad clásica del laplaciano sin signo. Todas las filas de X tienen suma 2, así que las diferencias de filas generan un subespacio de codimensión exactamente uno en el espacio de filas. Por ello rank(JX)=rank(X)−1. B=(3/8)(JX)(JX)^T y su rango es el mismo. QED. Véase Cvetković, Rowlinson y Simić (2007) para el antecedente espectral; no se reclama prioridad.

Si G es k-regular, cada arista comparte un extremo con 2(k−1) otras. Por tanto todas las filas de C tienen el mismo histograma para todos los grafos simples k-regulares con igual número n de vértices latentes. Fijan la media y también la razón de participación D_eff=(tr B)²/tr(B²), pero no necesariamente el rango. Para grafos cúbicos (k=3), m=3n/2, la media fuera de la diagonal es (m+5)/(4(m−1)), la suma de cada fila es (m+9)/4 y D_eff=(m−3)²/(2m−9). Esto sigue de tr(B)=m−s y tr(B²)=tr(C²)−s², donde s es la suma de fila.

### Testigo conectado de nueve elementos

G_A=K_3,3, G_B=prisma triangular, ambos grafos cúbicos conexos de seis vértices y nueve aristas. En ambos casos cada elemento tiene cuatro correlaciones 5/8 y otras cuatro 1/4; hay 18 pares de cada tipo. Media 7/16=0,4375. Sus autovalores positivos centrados son:

| | A | B |
|---|---|---|
| Autovalores positivos de B | 9/8 cuatro veces | 3/2, 9/8, 9/8, 3/8, 3/8 |
| Dimensión afín | 4 | 5 |
| Razón de participación | 4 | 4 |

Se verificaron los espectros con las nueve trazas de potencias, aritmética racional exacta. Las matrices C completas se guardan en results.json, como enteros tras multiplicar por 8. La diferencia es topológica en la estructura de correlaciones (bipartición), no una diferencia en la intensidad agregada. Las figuras de los grafos, si se muestran, son únicamente esquemas combinatorios; los puntos métricos son sus aristas.

### Realización estrictamente clásica

Sean R,Z_1,...,Z_n variables Rademacher independientes (±1 equiprobable). Defínase Y_e=R/2+sqrt(3/8)(Z_u+Z_v). Tiene media cero, varianza uno y matriz de covarianza C. Por independencia, la ley conjunta de dos Y_e depende exclusivamente de si sus aristas se intersectan; cada elemento tiene cuatro parejas de un tipo y cuatro del otro en los dos testigos cúbicos. Se enumeraron los 128 resultados equiprobables de las siete variables latentes en cada grafo: las covarianzas exactas coinciden (los términos cruzados se anulan exactamente) y los histogramas de leyes conjuntas también. No se requiere estado entrelazado ni coherencia de fase. Esto no es una afirmación acerca de todas las leyes conjuntas de tres o más elementos para estos dos testigos.

### Censo completo dentro de la familia cúbica

Todos los grafos simples cúbicos etiquetados con n=6 y n=8: 70 y 19355 respectivamente. Se generan escogiendo los vecinos pendientes de cada vértice en orden; esto enumera cada grafo una sola vez. Se verifica la ausencia de duplicados, grados, histograma de cada fila y rango de las diferencias de filas. El rango modular sobre F_101 da una cota inferior del rango racional; coincide con la cota superior analítica n−b(G)−1, certificando el rango exacto sin umbral numérico.

| n latentes | m observados | Componentes | b(G) | Dimensión | Grafos etiquetados |
|---:|---:|---:|---:|---:|---:|
| 6 | 9 | 1 | 1 | 4 | 10 |
| 6 | 9 | 1 | 0 | 5 | 60 |
| 8 | 12 | 1 | 1 | 6 | 840 |
| 8 | 12 | 1 | 0 | 7 | 18480 |
| 8 | 12 | 2 | 0 | 7 | 35 |

No se trata de un censo de todas las matrices de correlación, ni de clases de isomorfismo, ni de una distribución física de estados.

## 3. Homometría de orden superior: cuánta información debe estar asociada

Defínase el observador de orden q como el multiconjunto completo de todas las submatrices principales de C de tamaño q, identificando cada submatriz hasta permutación simultánea de filas y columnas y conservando multiplicidades. No conserva qué elementos globales aparecen en cada submatriz. Es una versión métrica del k-deck de un grafo.

Para un entero impar s≥3, considérese G_A=C_(2s) (ciclo par) y G_B=C_s ⊔ C_s (dos ciclos impares). Ambos tienen n=m=2s. El grafo de correlaciones 5/8 entre las variables de arista es el grafo línea del grafo latente, que en este caso es isomorfo al propio grafo. Las demás correlaciones son 1/4, de modo que la matriz completa tiene conectividad positiva en ambos casos aunque el grafo de correlaciones fuertes de B tenga dos componentes.

**Corolario.** Los observadores de orden q son iguales para todo 1≤q<s; en q=s difieren. Sin embargo sus dimensiones afines son 2s−2 y 2s−1 respectivamente.

Prueba: el teorema de Spinoza y West sobre k-decks de grafos de grado máximo 2 establece que los ciclos de longitud ≥q+1, con igual número de vértices y aristas, tienen los mismos q-decks. Al codificar sus aristas/no aristas con 5/8 y 1/4, esto implica la identidad exacta de los decks de matrices. Para q=s, B posee dos subgrafos inducidos que son ciclos de s elementos; A no posee ninguno. La proposición de §2 da la dimensión porque el ciclo par es bipartito y los ciclos impares no lo son. QED. Es una aplicación de resultados combinatorios conocidos, no un nuevo teorema de reconstrucción de grafos.

Para q<s, la construcción clásica de §2 permite incluso igualdad del multiconjunto de leyes conjuntas hasta relabelado: todo subconjunto seleccionado de q aristas del grafo latente es una unión de caminos; su grafo línea inducido identifica las longitudes de dichos caminos. Por independencia de las variables latentes, dos selecciones con grafos línea isomorfos tienen la misma ley conjunta de Y_e, hasta permutación. En q=s ya se distinguen por covarianzas. Esto es un corolario analítico; el script enumera matrices (equivalentemente, tipos de subgrafos inducidos), no todas las leyes de cada subconjunto.

Verificación exacta: s=3,5,7,9; n=6,10,14,18. 331932 submatrices de los dos grafos en total; se compara la distribución completa de tipos para cada q=1,...,s. Coinciden todas las predicciones. La diferencia en dimensión no significa que se necesite medir simultáneamente la mitad de un sistema real: con todos los datos de pares etiquetados se recupera directamente el rango. La cota es exclusivamente sobre el observador que pierde las asociaciones globales y distingue estos dos candidatos. Tampoco es un teorema de que el rango sea reconstructible en general a orden s.

## 4. Control de selección de dimensión y estabilidad

### La media no selecciona dimensión

Con nueve elementos y media 7/16, se pueden construir geometrías con dimensión afín 2, 3, 4, 5 y 8, todas con correlaciones estrictamente positivas. Para 2 y 3 se toman nueve vectores unitarios v_e de centroide cero que afínmente generan la dimensión deseada: un eneágono regular y tres ternas equiláteras sobre una esfera en planos de z=−1/2,0,1/2 con desplazamientos angulares sucesivos π/9. Las dos ternas extremas no contienen parejas antipodales. Se añaden los vectores (sqrt(alpha),sqrt(1−alpha) v_e) con alpha=(1+(m−1)rho)/m=1/2. El centroide y la media de correlación quedan fijados por alpha; la dimensión es la de los v_e. Para 4 y 5 están los testigos de §2. Para 8 basta la matriz equicorrelacionada C_eq=(1−rho)I+rho 11^T. Los casos 2 y 3 son controles construidos explícitamente en esas dimensiones, no evidencia de selección espontánea. La igualdad de media se verifica numéricamente y se deduce exactamente de centroide cero.

### Obstrucción por simetría

Considérese el conjunto de matrices de correlación PSD con diagonal 1 y media fuera de diagonal rho fija, con −1/(m−1)<rho<1. Una regla determinista sobre este conjunto que sea equivariante bajo todas las permutaciones de los elementos, y tenga un único punto fijo, debe tener como punto fijo C_eq: toda permutación del punto fijo es también un punto fijo y por unicidad coinciden. En particular rank(J C_eq J)=m−1. Este argumento no prohíbe atractores múltiples, ruptura espontánea de simetría o reglas que ya contengan una estructura no trivial. No demuestra que cualquier dinámica física seleccione dimensión máxima.

Un criterio simétrico de máxima entropía gaussiana también selecciona C_eq: para C definida positiva, maximizar log det C a media fija. Promediar todas las permutaciones produce C_eq. La concavidad estricta de log det y la invariancia del determinante frente a relabelado demuestran que es el máximo único. Las matrices singulares tienen log det = −infinito. Esta es una elección de principio de equilibrio para variables gaussianas, no la entropía de cualquier sistema físico.

### Dinámica de control: mezcla de etiquetas

Se usa el generador de mezclado por transposiciones

    dC/dt = [1/(2(m−1))] sum_{i<j}(P_ij C P_ij^T − C),

con P_ij matriz de permutación. El proceso de promedios conserva PSD, diagonal y media (es mezcla convexa de relabelados). Para C de suma de fila constante, la suma sin normalizar de entradas fuera de la diagonal es 2(s−1)−2(m−1)C_ij, donde s es la suma de fila. Por tanto C(t)=C_eq+exp(−t)(C(0)−C_eq). Se comprueba entrada a entrada en ambos testigos de nueve elementos.

Si eta=1−exp(−t), B(eta)=(1−eta)B(0)+eta(1−rho)J. Para cualquier eta>0 se levanta todo autovalor cero del subespacio centrado: las dimensiones exactas 4 y 5 pasan a 8 inmediatamente. No significa una transición física ni un cambio de topología de cada muestra: estamos promediando observaciones relabeladas. Para comparar estabilidad efectiva, D_eff=8/[1+(1−eta)²] en ambos testigos, de modo que la razón de participación sigue sin distinguirlos. El rango exacto no es robusto ante mezcla genérica; la dimensión efectiva es continua, pero no identifica el rango. Sin un mecanismo adicional de selección y robustez, no se ha obtenido una dimensión espacial finita particular (por ejemplo 3).

## 5. Alcance, reproducción y referencias

Ejecutar `python -I verify.py` (solo biblioteca estándar). Genera results.json y escribe el mismo JSON a stdout (run.log). Los conteos de grafos, decks y rangos son exactos, y las pruebas trigonométricas del §4 usan coma flotante. 78076 aserciones contadas por categorías, 19425 grafos etiquetados, 331932 submatrices en el experimento de ciclos. El conteo de aserciones no representa experimentos independientes. Las pruebas de Claude de XVI.1 se conservan en audit/ y se han ejecutado sin modificar sus scripts; los ZIP originales se preservan. Comprobar `sha256sum -c SHA256SUMS`.

Antecedentes relevantes, consulta dirigida de resúmenes y extractos, no revisión exhaustiva ni reclamación de prioridad:
- I. J. Schoenberg, caracterización de matrices de distancias euclídeas (1935), y escalamiento multidimensional clásico. Referencia accesible: Classical multidimensional scaling on metric measure spaces, DOI 10.1093/imaiai/iaae007.
- D. Cvetković, P. Rowlinson, S. Simić, Signless Laplacians of finite graphs, Linear Algebra Appl. 423 (2007) 155–171, DOI 10.1016/j.laa.2007.01.009. Rango de incidencia y bipartición, ya conocidos.
- H. Spinoza, D. B. West, Reconstruction from the deck of k-vertex induced subgraphs, J. Graph Theory 90 (2019), 497–522, DOI 10.1002/jgt.22409; preprint arXiv:1609.00284. La igualdad de decks de ciclos no es nueva.
- C. Cao, S. M. Carroll, S. Michalakis, Space from Hilbert space: Recovering geometry from bulk entanglement, Phys. Rev. D 95, 024031 (2017), DOI 10.1103/PhysRevD.95.024031, arXiv:1606.08444. Reconstrucción de geometría a partir de información mutua y escalamiento multidimensional bajo hipótesis de factorización y estados restringidos. No es el mismo modelo de correlación clásica.

Próximo paso solo si se justifica: definir distancias mediante una interacción operativa (propagación o susceptibilidad) que no requiera una métrica de partida, comparar con controles de mezcla y estudiar si una dinámica local selecciona una dimensión intrínseca estable. Separar rango de embedding finito, dimensión intrínseca a escala, dimensión espectral y dimensión de espacio-tiempo. No repetir reconstrucciones conocidas como si fueran una teoría nueva. La gravedad permanece abierta y no se modifica GitHub.
