# AIv1 — Fase XVI.1: minimalidad de la ambigüedad de curvatura

Nota de trabajo · 1 diciembre 2026. Investigación dirigida por Sergi Garcia Mecinas, cálculo y revisión asistidos por IA. Sin revisión humana ni prioridad establecida. Complemento de la fase XVI, no una nueva teoría gravitatoria. Se conservan el ZIP original de XVI y la auditoría recibida de Claude, con sus manifiestos internos verificados (4 y 3 entradas, respectivamente). En directorios aislados se reprodujeron el JSON y el log originales de XVI y la salida de Claude, byte a byte; replay_claude.txt contiene la salida reproducida de su nuevo censo.

## 1. Definiciones y alcance

Una triangulación simplicial de la esfera con vértices etiquetados se dota de longitudes euclídeas por piezas 1 o t, 1<t<2. Todas las caras son triángulos no degenerados. El observador O registra (i) el número de aristas largas incidentes en cada vértice etiquetado, (ii) el multiconjunto global de formas de las caras (codificado por su número de aristas largas), (iii) las distancias de camino mínimo restringido a las aristas para cada par no adyacente etiquetado. Es el observador de la fase XVI, no una matriz de distancias geodésicas intrínsecas de la superficie. Dados (i) y (iii), quedan determinados también los multisets de distancias de grafo por vértice, porque para t<2 las aristas son caminos mínimos. El objetivo principal es el multiconjunto SIN etiquetas de defectos angulares K_v=2π−Σ_{f∋v}θ_{f,v}. También se estudia el vector etiquetado, que es un objetivo diferente.

## 2. Censo completo de triangulaciones pequeñas

Para una esfera simplicial con n vértices, E=3n−6 y la suma de grados vale 6n−12. Grado mínimo 3. Con n=4 se tiene el tetraedro. Con n=5 necesariamente hay un vértice de grado 3; eliminar su estrella y rellenar el triángulo del enlace produce el tetraedro. Este triángulo no puede ser ya una cara, salvo si toda la esfera era el tetraedro. Todas las caras del tetraedro son equivalentes bajo automorfismos, por lo que subdividir una da la única bipirámide triangular. Con n=6, si hay un vértice de grado 3, la misma operación produce la bipirámide; sus seis caras forman una sola órbita por sus simetrías. Subdividir cualquiera da la bipirámide subdividida. Si todos los grados son ≥4, todos son 4 y el grafo es K6 menos un emparejamiento perfecto. Los ocho triángulos posibles son exactamente las caras; es el octaedro. Se agotan así todas las triangulaciones simpliciales de S² con 4–6 vértices, hasta isomorfismo combinatorio. No se incluyen superficies de otra topología o triangulaciones con lazos/aristas múltiples.

En t=√2, los cuatro censos exactos dan:

| Triangulación | Asignaciones | Firmas O | Firmas ambiguas sin etiquetas | Pares no ordenados | Firmas ambiguas etiquetadas | Pares etiquetados |
|---|---:|---:|---:|---:|---:|---:|
| Tetraedro | 64 | 54 | 0 | 0 | 0 | 0 |
| Bipirámide | 512 | 370 | 0 | 0 | 92 | 168 |
| Octaedro | 4096 | 2757 | 72 | 144 | 792 | 1488 |
| Bipirámide subdividida | 4096 | 3328 | 266 | 440 | 605 | 884 |

Pares = pares de asignaciones etiquetadas con O igual y distinto objetivo; no son clases de isometría ni pares entre triangulaciones distintas. Cada firma se cuenta una vez. Total 8768 asignaciones. Los conteos de igualdad son exactos: para t=√2 todo no adyacente tiene un vecino común y cualquier camino de dos aristas mide ≤2√2<3; el mínimo se codifica por el número mínimo de aristas largas en esos caminos. El defecto se expresa exactamente como Xπ/12+Y b, b=acos(1/(2√2)). La representación es inyectiva: si b/π fuese racional, 2cos(2b)=−3/2 sería un entero algebraico racional, imposible. El programa contrasta cada ángulo y cada distancia con cálculo trigonométrico directo y Floyd–Warshall. Error máximo de ángulo 1.78e−15 rad. Gauss–Bonnet se comprueba simbólicamente para todas las asignaciones.

## 3. Minimalidad para todas las dos longitudes 1,t

Para cualquier 1<t<2, a=acos(t/2), b=acos(1/(2t)). Cada defecto puede escribirse como Xπ/3+Ya+Zb con coeficientes enteros. Al recorrer las 64 y 512 asignaciones del tetraedro y la bipirámide respectivamente, agrupando solo por (i),(ii), se obtiene UN único multiconjunto de triples (X,Y,Z) para cada una de las 54 y 370 firmas. Esto es un censo combinatorio exacto, independiente de t y más fuerte que el censo numérico en √2: no se necesita la condición (iii) para recuperar el multiconjunto de defectos en estos dos complejos. No se presupone que los tres ángulos sean linealmente independientes para todo t; se usa igualdad de coeficientes como condición suficiente de igualdad de valores. La familia octaédrica de XVI da ambigüedad para todo 1<t<2. Por tanto el mínimo número de vértices para ambigüedad del multiconjunto de defectos, con O y dos longitudes 1,t, es seis para todo ese intervalo. Esto es minimalidad en esta familia de observación, no para todos los posibles datos agregados ni todas las métricas.

## 4. Testigo de dos aristas largas en la segunda triangulación de seis vértices

Bipirámide original: caras 023,034,024,123,134,124. Sustituir 023 por 025,035,235. Longitudes t únicamente en:

    A: 05,34
    B: 04,35

Firma común: incidentes (1,0,0,1,1,1), cuatro caras equiláteras y cuatro (1,1,t), tres distancias no adyacentes iguales a 2. Todos esos datos son iguales para todo 1<t<2, ya que cada no adyacente tiene un camino de dos aristas cortas. Misma área total; mismos multisets de distancias de grafo por vértice. Los defectos, en orden de vértices, son

    A: (2π/3, π/3+2a, −π/3+2a, π/3, 4π/3−2a, 5π/3−2a)
    B: (2π/3, π, −π+4a, π/3, 4π/3−2a, 5π/3−2a).

El cambio afecta a los vértices 1 y 2. La suma de sus defectos es 4a en ambos casos; su diferencia es 2π/3 en A y 2π−4a en B, estrictamente mayor en B porque a<π/3. Así, la suma de cuadrados de los defectos aumenta estrictamente en B, y sus multisets son distintos para TODO 1<t<2. En √2, A=(120,150,30,60,150,210) grados; B=(120,180,0,60,150,210) grados. En ambos casos total 720°. Una sola arista larga se identifica por sus dos extremos mediante (i), así que cero o una arista larga jamás pueden producir esta ambigüedad en un grafo simple fijo. Dos son mínimas en ese sentido; en el octaedro el censo de √2 exige cuatro. No se afirma que el testigo de la segunda triangulación sea convexo ni realizable isométricamente como poliedro embebido en R³ para todo t; es una métrica intrínseca por piezas válida.

## 5. Ambigüedad de vértices etiquetados a partir de cinco

En la bipirámide sin subdividir, longitudes largas A=03,24 y B=02,34. Firma común: incidentes (1,0,1,1,1), dos caras equiláteras y cuatro (1,1,t), distancia entre 0 y 1 igual a 2. Los defectos de A y B son respectivamente (π,π/3+2a,2π/3,4π/3−2a,2π/3) y (π,π/3+2a,4π/3−2a,2π/3,2π/3). Para todo 1<t<2, los vértices 2 y 3 intercambian defectos diferentes, pero el multiconjunto es idéntico. Son el mismo espacio métrico simplicial bajo la permutación 2↔3: no constituyen una pareja de geometrías intrínsecas no isométricas. Si el observador tiene interés en un lugar identificado, sí falla la reconstrucción local. En t=√2 hay 92 firmas con este tipo de ambigüedad (vector etiquetado) frente a ninguna con ambigüedad del multiconjunto. No contradice la minimalidad de Claude. El tetraedro no tiene ninguna ambigüedad del vector etiquetado para √2 ni para todo 1<t<2: el programa verifica que cada firma formada solo por (i),(ii) tiene un único vector etiquetado de triples de coeficientes.

## 6. Reproducción y límites

Ejecutar python -I verify.py (solo biblioteca estándar). results.json y run.log contienen el censo, las caras, los testigos y sus coeficientes. Los dos ZIP originales se mantienen byte a byte. El cálculo es una prueba combinatoria finita y dos familias analíticas, no una revisión bibliográfica de prioridad ni una prueba de origen informacional de las longitudes. No se han modificado los repositorios GitHub ni el PDF de Claude, cuyo anexo actualizado no fue adjuntado. La línea física sigue cerrada provisionalmente. Una posible nota matemática independiente sobre pérdida de información métrica tendría que comparar observadores y antecedentes de reconstrucción antes de reivindicar novedad. No confundir la curvatura gaussiana integrada en 2D con las ecuaciones dinámicas de Regge en 4D.
