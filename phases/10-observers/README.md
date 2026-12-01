# AIv1 — Fase XXIII: observadores internos, externos y comunicación

Nota de trabajo · 1 diciembre 2026 · no revisada por pares.

## Pregunta y alcance

Inspirada en La Realidad, Q12, Tríada Emergente y fase XXII. Distinguimos (a) observación de estados en una referencia fijada, (b) comparación relacional etiquetada, (c) holonomías locales ya agregadas, (d) intercambio de transportes que permite cerrar recorridos nuevos. No identificamos a priori observador interno con inferior ni externo con omnisciente. La pérdida de una referencia convencional no es necesariamente una pérdida física. No se propone una teoría del espacio-tiempo ni de la consciencia.

## 1. Q12 y Q48: teorema de las componentes

Sean x en {−1,+1}^n y E las aristas de un grafo de comparaciones etiquetadas. O_E(x)=(x_i x_j)_{ij en E}. Si O_E(x)=O_E(y), z_i=x_i y_i satisface z_i=z_j en cada arista. Por conectividad es constante en cada componente, y cualquier elección independiente de esos signos conserva O_E. Si hay c componentes (incluidos aislados), cada fibra tiene 2^c elementos y existen 2^(n−c) observaciones. Una polaridad calibrada por componente basta y es necesaria si solo se permiten anclas individuales. Una red conexa deja un bit de inversión global; ningún producto de orden par lo elimina. Los bits de entropía condicional citados suponen prior uniforme.

Se enumeran las 4096 palabras de Q12 y las 48 tríadas Q48 de tres bloques equilibrados de cuatro signos y ortogonales dos a dos. Para las comparaciones de bloques completos, una y dos aristas puente, la familia Q48 es invariante bajo cambios independientes de signo de cada bloque o componente de bloques. Sus fibras tienen 8, 4 y 2 elementos, respectivamente. Sin ninguna comparación Q48 tiene una fibra de 48; no se puede aplicar indiscriminadamente el teorema del cubo completo a un subconjunto restringido. Dos puentes (más las relaciones internas) y una referencia recuperan todo Q48. Las clases relacionales de Q48 son 6, 12 y 24; en Q12, 512, 1024 y 2048. Todos los productos de parejas tienen el mismo poder reconstructivo que un árbol generador (11 aristas) en Q12. No se reivindica novedad de esta sincronización binaria.

## 2. Tríada Emergente: grupo B3

El README de Tríada Emergente (https://github.com/sgarcia87/Triada-emergente) identifica los 48 estados con el grupo de matrices de permutación con signo B3, de orden 48, y usa C(A,B)=A^{-1}B. Tomamos tres marcos independientes, cada uno en ese grupo, no tres vértices de una única tríada. Es una nueva aplicación de la identificación, no la recuperación del experimento histórico.

Para cualquier grupo finito G y un grafo de n marcos, los cocientes g_i^{-1}g_j son invariantes bajo multiplicación común a izquierda por h en G en cada componente. Recíprocamente, si dos asignaciones g y f tienen iguales cocientes en una arista, f_i g_i^{-1}=f_j g_j^{-1}; por tanto esas multiplicaciones son las únicas ambigüedades. Hay |G|^c elementos por fibra y |G|^(n−c) clases. La referencia calibrada de un marco por componente es suficiente. Las relaciones de un árbol ya determinan todas las relaciones entre marcos conectados. El cociclo C(A,B)C(B,C)=C(A,C) se comprueba para todas las 48^3 ternas.

Censo para tres marcos: sin comparación, 110592 posibilidades; una arista, 48 clases de 2304; camino o triángulo, 2304 clases de 48. Quedan log2(48)=5.584962500721156 bits bajo prior uniforme, que describen un marco común convencional, no 5.58 bits de información intrínseca. Una referencia de grupo completa permite recuperarlo. Estos son resultados estándar de sincronización de grupos; no pretendemos prioridad.

## 3. Peres: la diferencia entre compartir conclusiones y compartir transportes

Reconstruimos los mismos 24 rayos de la fase XXII: cuatro rayos coordenados, doce rayos con dos componentes ±1 (primera no nula +1), ocho con cuatro componentes ±1 (primera +1). Aristas entre rayos ortogonales: 108; triángulos: 96. Un levantamiento de espín respecto al levantamiento plano de referencia se describe por signos en aristas, o una co-cadena binaria a. Un cambio local de signo en cada vértice añade una coborde y no cambia la paridad de ningún ciclo. Imponemos paridad cero en todos los triángulos, exactamente como XXII.

El espacio de ciclos Z sobre GF(2) tiene dimensión 108−24+1=85. El subespacio T generado por triángulos tiene rango 72. El espacio de clases de levantamientos es el dual de Z/T, de dimensión 13. Para un conjunto de ciclos medidos M, el rango observable es dim((span(M)+T)/T); el número de clases compatibles con cualquier dato realizable es 2^(13−r). Esto es álgebra lineal/cohomología estándar, no una nueva ley física.

### Observador local sin datos de transporte

Un observador v tiene el subgrafo inducido por su bola cerrada de radio uno B(v), de diez vértices. Este subgrafo es un cono de grafo: v se une a todos sus vecinos. Cualquier ciclo en él es suma de triángulos que contienen v (usar los radios del cono como árbol generador). Por eso el espacio de ciclos local se anula en Z/T. Esto es cierto para cualquier grafo con todos sus triángulos impuestos planos. En Peres ningún observador de radio uno tiene acceso a los 13 bits, ni siquiera si mide TODOS los ciclos de su bola. Compartir cualquier cantidad de esas salidas no ayuda: todos son constantes en las 8192 clases. Es una afirmación sobre ese canal específico, no sobre todas las posibles mediciones locales. Las bolas de radio dos contienen los 24 vértices (diámetro dos), por lo que recuperan los 13 bits si se permiten todos los ciclos.

### Observadores que comparten transportes calibrados

Un segundo protocolo permite compartir todos los transportes de las aristas de cada bola en referencias compatibles, y comparar holonomías de ciclos formados por la unión de las aristas disponibles. No se presupone que una medición de espín sea realizable experimentalmente ni que la calibración sea gratuita; se trata de un modelo de observación ideal. No se incluyen automáticamente aristas entre los vértices de la unión si no pertenecen a alguna bola. Tampoco se fusionan mediciones de ciclos locales como si contuvieran datos de caminos abiertos. La comparación de caminos requiere referencias comunes en extremos, o un mecanismo equivalente de interferencia.

Sea E_S la unión de las aristas de las bolas de los centros S; Z_S su espacio de ciclos. El rango de información obtenida es r(S)=dim(Z_S)−dim(Z_S∩T). La proyección de T sobre las aristas no cubiertas tiene núcleo Z_S∩T: todo elemento de T es un ciclo, y si su soporte está en E_S pertenece a Z_S. Por rango-nulidad,

    r(S)= |E_S|−24+c(S)−72+rank(T proyectado sobre E\E_S).

Aquí c(S) incluye los vértices aislados. Esto da un censo sin necesidad de enumerar las 8192 clases para cada coalición. La implementación Python calcula directamente una base de ciclos y la reduce módulo T; la segunda implementación C++ utiliza la fórmula de proyección. Los histogramas completos coinciden para tamaños 1 a 4. La segunda recorre todas las coaliciones hasta tamaño 7; el testigo de tamaño 7 también se verifica directamente en Python. Los resultados son:

| Centros | Coaliciones | Máximo rango | Clases compatibles en el mejor caso |
|---:|---:|---:|---:|
|1|24|0|8192|
|2|276|2|2048|
|3|2024|4|512|
|4|10626|7|64|
|5|42504|10|8|
|6|134596|12|2|
|7|346104|13|1|

536154 coaliciones en total. 312 coaliciones de tamaño 7 tienen rango 13. Un testigo con índices de rayos ordenados lexicográficamente (base cero) es (0,1,2,4,7,12,20). No hay ninguna de tamaño menor con rango 13; es una minimalidad exacta por censo en este protocolo, no una cota universal. Los 13 bits son información de holonomías globales, no la elección arbitraria de una referencia. Un ancla de signo no elimina estas clases: cambian paridades de ciclos, invariantes bajo cambios de referencia. Los resultados no significan que hagan falta siete observadores en una realización física, ni para un observador que recorra el grafo entero.

## 4. Conclusión

En Q12/B3, la comunicación de comparaciones etiquetadas recompone la estructura relativa, pero una transformación común permanece indeterminada. En Peres, agregar resultados locales ya invariantes puede perder incluso información relativa global; transmitir datos de transporte compatibles permite construir nuevos observables. Es la diferencia entre fusionar resultados y ampliar el álgebra de observación. En la fase XX, la zeta pierde información sobre solapamiento de ciclos, un fenómeno distinto que comparte el carácter de pérdida por agregación. La intuición de dimensiones de dimensiones puede expresarse en términos de observadores con acceso a datos distintos, no como una prueba de dimensiones físicas.

## 5. Reproducción y antecedentes

`python3 -I verify.py` usa biblioteca estándar y un compilador `g++` con C++17 y soporte `__uint128_t`. Genera `results.json`, `coalitions.log` y stdout (archivado como `run.log`). `coalitions.cpp` puede compilarse también por separado. Se ha escogido el protocolo y el coste por número de centros, sin modelar coste de calibración ni comunicación. El resultado específico del censo de Peres necesita auditoría independiente y estudio de antecedentes; la parte general es sincronización de grupos y cohomología de complejos de clique.

- A. Singer, Angular synchronization by eigenvectors and semidefinite programming, Appl. Comput. Harmon. Anal. 30 (2011), 20–36. https://pmc.ncbi.nlm.nih.gov/articles/PMC3003935/
- G. Lerman y Y. Shi, Robust group synchronization via cycle-edge message passing, Found. Comput. Math. https://doi.org/10.1007/s10208-021-09532-w
- Duncan y Kileel, Higher-order group synchronization (2026), https://doi.org/10.1007/s40687-026-00627-w
- AIv1 fases XX–XXII; Tríada Emergente, https://github.com/sgarcia87/Triada-emergente ; Q-Reality-12D, https://github.com/sgarcia87/Q-Reality-12D .

No se han modificado repositorios. No se ha recuperado el código histórico específico del observador interno/externo. Se preserva esta fase como un experimento nuevo, con supuestos explícitos.

## Later audit
See [consolidation and scope corrections](CONSOLIDATION.md). Independent reproduction completed; the minimum of seven is access-protocol dependent.
