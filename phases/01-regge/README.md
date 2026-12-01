# AIv1 — Fase XVI: ambigüedad de curvatura en una métrica de Regge 2D

Nota de trabajo, 1 diciembre 2026. Investigación dirigida por Sergi Garcia Mecinas, demostración y código asistidos por IA. No revisión humana ni prioridad establecida. Este pequeño control cierra provisionalmente la línea relacional; no constituye una teoría gravitatoria. Se usa una triangulación abstracta de una esfera con métricas euclídeas por piezas. No se presupone una realización isométrica extrínseca en R³.

## 1. Antecedente y alcance

Regge (1961) codifica la métrica mediante la conectividad simplicial y las longitudes etiquetadas admisibles. En 2D la curvatura gaussiana integrada en un vértice v es el defecto angular K_v=2π−Σ_{f∋v} θ_{f,v}. Gauss–Bonnet implica Σ_v K_v=2πχ=4π para una esfera triangulada: comprobar esta suma no valida por sí sola la curvatura local. Regge no deriva las longitudes a partir de una densidad informacional: da ecuaciones gravitatorias discretas para ellas. Boutin–Kemper ya estudian ambigüedad de reconstrucción a partir de distancias sin etiquetas. Aquí se estudia un observador específico más rico que un histograma global, no homometría vectorial de difracción ni equivalencia de tensores energía-momento.

## 2. Testigo exacto

Triangulación combinatoria de octaedro con vértices 0,...,5. Los pares opuestos son (0,1),(2,3),(4,5). Las otras 12 parejas son aristas y las ocho caras se forman eligiendo un vértice de cada par opuesto. Sea 1<t<2. Todas las aristas valen 1 excepto cuatro aristas de longitud t:

    A: 05, 13, 25, 34
    B: 05, 13, 24, 35

Toda cara cumple la desigualdad triangular estricta. Ambas métricas comparten:
- la misma triangulación y el mismo multiconjunto de 12 longitudes (ocho 1, cuatro t);
- incluso para cada vértice etiquetado, el mismo multiconjunto de longitudes incidentes: números de aristas largas (1,1,1,2,1,2);
- el mismo multiconjunto de formas de las caras: dos (1,1,1), cuatro (1,1,t) y dos (1,t,t); por tanto, igual área total;
- las mismas distancias de camino mínimo en el grafo para los tres pares opuestos: 2, puesto que cada uno tiene un camino de dos aristas cortas, y cualquier camino entre no adyacentes requiere al menos dos aristas;
- para las parejas adyacentes, la distancia de grafo coincide con la longitud directa (t<2). Por tanto, en cada vértice etiquetado, su multiconjunto de distancias de grafo hacia los otros cinco es el mismo en A y B. También coincide el multiconjunto global de 15 distancias;
- la misma curvatura total 4π, por topología.

Distancias de grafo significa longitud mínima de un camino restringido a las aristas. No se afirma igualdad de las distancias geodésicas intrínsecas que pueden atravesar el interior de las caras, de las distancias euclídeas extrínsecas, ni de la matriz de distancias etiquetada completa.

## 3. Demostración para todo 1<t<2

Por el teorema del coseno, sean a=acos(t/2), b=acos(1/(2t)). Las caras (1,1,t) tienen ángulos (a,a,π−2a) y las (1,t,t), (b,b,π−2b). Las equiláteras tienen π/3. Sumando los cuatro ángulos incidentes a cada vértice resulta:

| v | K_A | K_B |
|---|---|---|
| 0,1 | 2π/3+a−b | 2π/3+a−b |
| 2,4 | 4π/3−a−b | 2π/3 |
| 3,5 | 2b | 2π/3+b−a |

Puesto que t>1, a<π/3<b. Además a+b<2π/3: en t=1 la suma vale 2π/3; para 1<t<2, su derivada es −1/√(4−t²)+1/[t√(4t²−1)]<0, porque 4t⁴>4. Por ello A no tiene ningún defecto exactamente 2π/3 y B tiene dos. Las distribuciones de curvatura no coinciden ni siquiera como multisets sin etiquetas. No existe relabelado que iguale los datos métricos simpliciales (una isometría simplicial conservaría los defectos). El defecto en el vértice 2 cambia en Δ=2π/3−a−b>0, con Δ=4/(3√3)(t−1)²+O((t−1)³) cerca del caso regular. Los dos observadores de curvatura (0,1) no distinguen la pareja, pero sí el de (2,4) o (3,5). Es selectividad para esta pareja conocida, no un teorema de reconstrucción global.

Ejemplo t=√2: a=π/4, b≈1.209429203; la diferencia en v=2 vale 5.704811°; K_A=(95.704811,95.704811,125.704811,138.590378,125.704811,138.590378) grados, K_B=(95.704811,95.704811,120,144.295189,120,144.295189) grados. Son defectos integrados, no valores de curvatura puntual por unidad de área.

## 4. Censo reproducible

Ejecutar `python verify.py` (solo biblioteca estándar). Se recorren las 4096 asignaciones etiquetadas de dos longitudes 1,√2 a las 12 aristas del octaedro. Se agrupan por la tupla de cantidades de aristas largas incidentes en cada vértice etiquetado, multiconjunto global de formas de cara y distancias de grafo etiquetadas entre opuestos. Esta firma incluye toda la información enumerada en sección 2 (y, en general, es más rica que los multisets de distancias por vértice). Hay 2757 firmas, 72 admiten más de una distribución sin etiquetas de defectos, y 144 pares no ordenados de asignaciones etiquetadas comparten firma y difieren en el multiconjunto de defectos. No son 144 clases de isometría ni un censo de otras triangulaciones.

La comparación de curvaturas del censo es exacta: representar cada defecto como xπ/12+yb, con x,y enteros. Esta representación es inyectiva porque b/π es irracional: cos(2b)=−3/4; si b/π fuese racional, 2cos(2b)=−3/2 sería una suma de raíces de la unidad y por ello un entero algebraico racional, contradicción. El script contrasta la representación exacta con una evaluación independiente de ángulos mediante el coseno, y las distancias de opuestos con Floyd–Warshall. Comprueba Gauss–Bonnet exactamente para cada asignación y las fórmulas analíticas de la familia en ocho valores de t. Error máximo de los ángulos 1.12e−15 rad; resultados de familia error máximo 1.78e−15 rad. Ver results.json y run.log.

## 5. Interpretación y límites

El observador de relaciones agregadas pierde cómo se asocian las aristas dentro de cada cara, concretamente qué arista queda opuesta a cada ángulo. Incluso conservando los histogramas locales de distancias de grafo y el multiconjunto global de triángulos, la curvatura puede ser ambigua. Las longitudes etiquetadas y la triangulación sí bastan para la métrica intrínseca por piezas. Un observador local suficiente para calcular K_v en este modelo es conocer las formas de los triángulos incidentes con el vértice marcado (o los ángulos correspondientes). Esto es una ilustración de observabilidad selectiva, no una derivación de la dinámica ni una predicción de gravedad distinta de GR. En particular, el término Einstein–Hilbert puramente bidimensional con topología fija es topológico; este control no ensaya las ecuaciones dinámicas de Regge en 4D.

La hipótesis física de qué determina las longitudes permanece abierta. No se ha asignado una medida cuántica o una energía a las aristas. No se ha probado que la información constituya una fuente gravitatoria adicional ni que deba necesariamente ser idéntica a la energía. El principio de equivalencia débil limita diferencias de respuesta de cuerpos de prueba, no todas las modificaciones posibles de la dinámica del campo.

## 6. Continuidad y cierre

El ZIP de fase XV recibido en esta sesión fue leído; CRC y sus 15 entradas SHA-256 verificados. No se repitió su programa ni se recibió el nuevo código de Claude del elipsoide; sus comprobaciones independientes de XV quedan como comunicadas por el usuario. Consolidar las fases III–XV, y adjuntar esta prueba corta como control de observabilidad. Mantener el núcleo de los repositorios modular-homometry (v0.3.2) y cosmological-homometry (v0.1.2) separado de esta investigación exploratoria; no se consultó su estado en vivo ni se modificó GitHub. Próxima cuestión, solo si se define un observable operacional que determine longitudes sin imponer la métrica: contrastarlo con observaciones estáticas y dinámicas, y con métricas conocidas. No abrir otra serie de modelos escalares.

## Referencias
- T. Regge, General relativity without coordinates, Nuovo Cimento 19, 558–571 (1961), DOI:10.1007/BF02733251.
- M. Boutin, G. Kemper, On reconstructing n-point configurations from the distribution of distances or areas, Advances in Applied Mathematics 32, 709–735 (2004), DOI:10.1016/S0196-8858(03)00101-5, arXiv:math/0304192.
- E. S. Gawlik, High-Order Approximation of Gaussian Curvature with Regge Finite Elements, SIAM J. Numer. Anal. (2020), DOI:10.1137/19M1255549.

Consulta bibliográfica dirigida de fichas y resúmenes; no revisión exhaustiva ni reivindicación de novedad del testigo.
