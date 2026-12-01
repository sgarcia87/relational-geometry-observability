# AIv1 — Fase XIX: localidad, entropía y dimensión de difusión

Nota de trabajo, 2026-12-01. Investigación dirigida por Sergi Garcia Mecinas, derivaciones y código asistidos por IA. Continuación de XVII, XVIII-GPT y XVIII-Claude. No es una derivación del espacio físico ni de la gravedad. No se reivindica prioridad.

## 0. Auditoría de las dos entregas de Claude

Se conservaron los ZIP exactos recibidos. Los 6+6 hashes internos coinciden. En directorios separados se ejecutaron con `python -I`, `OPENBLAS_NUM_THREADS=1`, los dos programas de XVIII-Claude y los dos de su auditoría de XVIII-GPT (pasando el script maxent como argumento en los dos últimos). Las cuatro salidas de texto y el JSON de máxima entropía son idénticos byte a byte a los archivos recibidos. Véase `audit/reproduction.json`. No se repitió adicionalmente el barrido original de XVIII-GPT, cuya reproducción y contraste independiente constan en la auditoría recibida.

La objeción de Claude al rango afín es válida. En particular, el rango seleccionado 3 no significa dimensión intrínseca 3; la selección de modos de un toro puede destruir sus vecindades. La conclusión de XVIII-Claude sobre qué grafos maximizan la entropía es un resultado de su familia ensayada, no una clasificación de todos los grafos. A continuación se prueba su regularidad perturbativa sobre los ciclos de longitud cuatro, se construye un flujo cerrado sobre correlaciones normalizadas y se demuestra una nueva ambigüedad de dimensión a escala grande.

## 1. Máxima entropía con restricciones de aristas: expansión exacta

Sea G un grafo simple finito con N vértices, m aristas, matriz A de adyacencia y grados d_i. Para |rho| suficientemente pequeño, fijamos Sigma_ii=1, Sigma_ij=rho en las aristas; buscamos maximizar log det Sigma sobre matrices simétricas definidas positivas. La factibilidad estricta se obtiene, por ejemplo, con I+rho A para |rho|<1/Delta (Delta grado máximo positivo). La matriz óptima es única por concavidad estricta. Su inversa K tiene K_ij=0 en los pares no adyacentes distintos: condición de Dempster. Para grafo sin aristas Sigma=I. En un entorno de rho=0, Sigma es analítica: en las coordenadas libres, la derivada de la ecuación K_ij=0 respecto a las entradas libres de Sigma es menos la identidad en Sigma=I, y se aplica el teorema de la función implícita.

Escribimos Sigma=I+rho A+rho² B+rho³ D+..., con B y D de diagonal cero y entradas cero en las aristas. Al expandir la inversa:

    K=I-rho A+rho²(A²-B)+O(rho³).

Luego B es A² restringida a pares no adyacentes distintos. Si G es bipartito, A² no tiene entradas en las aristas y B=A²-diag(d_i). Expandiendo log det(I+X)=tr(X-X²/2+X³/3-X⁴/4+...):

    coef(rho²) = -tr(A²)/2 = -m,
    coef(rho³) = tr(A³)/3 = 0 (grafo bipartito),
    coef(rho⁴) = -tr(B²)/2 -tr(AD)+tr(A² B)-tr(A⁴)/4.

tr(AD)=0 por los soportes disjuntos; tr(A² B)=tr(B²). Para bipartitos, tr(B²)=tr(A⁴)-sum_i d_i². La identidad de recuento de paseos cerrados da tr(A⁴)=8 c4+2 sum_i d_i²-2m, con c4 el número de ciclos simples de cuatro aristas (sin contar orientaciones ni puntos de partida, no necesariamente inducidos). Por tanto:

    log det Sigma = -m rho² + (2 c4 - m/2) rho⁴ + O(rho⁶).

El resto es O(rho⁶), no solo O(rho⁵), por la simetría de signo: cambiar rho por -rho equivale a conjugación por una matriz diagonal de signos de la bipartición. El logaritmo del determinante es par.

Con h=(log det Sigma)/(2N), a N,m fijos:

    Delta h = (Delta c4/N) rho⁴ + O(rho⁶)
            = (rho⁴/4) Delta (4 c4/N) + O(rho⁶).

Esto demuestra el coeficiente 1/4 observado por Claude, sin ajustar parámetros. El resultado vale para cualquier grafo bipartito finito, no solamente los 6-regulares estudiados; las constantes de los restos pueden depender del grafo. No se ha demostrado una preferencia universal por los cúmulos ni una clasificación entrópica a rho arbitrario.

Control: 512 grafos bipartitos etiquetados con partes 3+3, incluyendo no conexos y vacíos. Los coeficientes se verifican por aritmética entera (las divisiones por 2 y 4 son exactas para los enteros pequeños de la prueba). Además se resuelve la maximización numérica en las entradas libres (BFGS con refinamiento Newton y comprobación de la precisión), a rho=0.01 y 0.02. Máxima discrepancia de log det frente a la expansión truncada: 8.60133e-9; no es error de la identidad asintótica, sino principalmente resto de orden superior. Los controles de precisión verifican positividad y residuos <2e-11 fuera de aristas.

## 2. Un flujo que preserva la matriz de correlación y sus restricciones

La fase XVIII-GPT preservaba matrices de Gram centradas, no necesariamente correlaciones normalizadas. Aquí mantenemos diagonal y entradas de aristas constantes. Sea Pi la proyección ortogonal de Frobenius sobre matrices simétricas con cero en diagonal y aristas. Para Sigma(0)>0 factible, proponemos:

    dSigma/dtau = Pi(Sigma^(-1)).

Es un algoritmo continuo de máxima entropía, no una ley física. Su derivada de log det es ||Pi(Sigma^(-1))||_F²>=0. La diagonal unitaria da tr Sigma=N, por lo que todas las eigenvalores son <=N; el determinante no decrece. Luego todos los eigenvalores son >=det Sigma(0)/N^(N-1)>0: el flujo queda en un compacto del dominio y existe globalmente. La condición estacionaria es precisamente la de Dempster. Como la Hessiana de -log det sobre una dirección simétrica H es tr(K H K H)>=||H||_F²/N², el funcional es fuertemente convexo en este dominio afín. La diferencia de dos soluciones, una de ellas el óptimo Sigma*, satisface d||Sigma-Sigma*||²/dtau <= -2||Sigma-Sigma*||²/N². Se obtiene convergencia al óptimo único; la matriz centrada J Sigma J mantiene rango N-1, incluso en el límite. El resultado no implica que todo flujo sobre correlaciones tenga esa propiedad. La entropía máxima con factibilidad estricta excluye la frontera singular por la divergencia del log determinante.

20 trayectorias (cinco grafos, cuatro inicializaciones cada uno) con scipy.solve_ivp (rtol=1e-10, atol=1e-12), tau=50, 101 instantes muestreados, rho=0.15. Todas preservan exactamente diagonal y aristas en la implementación, conservan positividad en los instantes muestreados, aumentan log det y terminan a distancia Frobenius <=1.207e-11 del óptimo independiente. La demostración, no el muestreo, garantiza positividad en todo tiempo.

## 3. Qué distancia sí recupera las relaciones etiquetadas

Para Sigma(rho) de máxima entropía y dos vértices conectados i,j, sea d su distancia de camino en G y a_d=(A^d)_ij el número de caminos mínimos. A partir de K=I-rho A+O(rho²) y K_ij=0 fuera de aristas (i!=j), expandimos K^-1 en potencias de I-K. Cada salto a otro vértice requiere una arista y al menos un factor rho. Para ir de i a j, el orden mínimo es d y su coeficiente solo puede venir de d pasos de primer orden. Resulta:

    Sigma_ij(rho)=a_d rho^d + O(rho^(d+1)).

Si G es bipartito, la simetría de signo hace el resto O(rho^(d+2)). Para rho positivo suficientemente pequeño Sigma_ij>0; entonces

    lim_(rho->0+) log(Sigma_ij)/log(rho) = d_G(i,j).

No se afirma que la razón sea una métrica exacta a rho finito. Para vértices desconectados el óptimo tiene covarianza cero entre componentes, por el criterio de precisión. Sobre un grafo fijo y suficientemente pequeño rho, K_ij=-rho+O(rho²) en aristas; la matriz de precisión etiquetada también identifica exactamente G. Se puede definir un Laplaciano con pesos -K_ij/rho positivos, que tienden a 1. Eso elige una dinámica de difusión; no la deriva de la información por sí sola. Se recupera un grafo que ya estaba presente como soporte de las restricciones: es un problema inverso, no una emergencia del espacio sin supuestos.

Controles numéricos de camino de 6 nodos, ciclo de 8 y cuadrícula 3x3; 78 pares con d<=4, tres rho (0.08,0.04,0.02). En la cuadrícula, por ejemplo, el error máximo relativo del término líder pasa de 0.02893 a 0.001863, compatible con el resto relativo de orden rho².

## 4. Teorema: homometría local y dimensiones de difusión distintas

Para W par >=6 y entero a>=2, sean tres grafos cartesianos de ciclos simples con tamaños de lados:

    G1: (W,W,W a^6)
    G2: (W,W a^3,W a^3)
    G3: (W a²,W a²,W a²).

Los tres tienen N=W³ a^6 vértices, son conexos, 6-regulares, bipartitos, transitivos por vértices. No tienen dimensión topológica distinta como tori tridimensionales de referencia: la distinción es su dimensión de difusión y crecimiento a escalas superiores a las direcciones compactadas. En particular, los grafos finitos no tienen una ley de potencia hasta escalas infinitas.

Para 0<rho<1/6 tomamos correlaciones clásicas válidas C=I+rho A (no la compleción de máxima entropía de §1), y opcionalmente C_eta=(1-eta)C+eta 11^T, 0<=eta<1, para que incluso los pares no adyacentes tengan correlación positiva. La cota espectral ||A||<=6 garantiza C>0. Los tres tienen idénticas distribuciones de correlación por nodo y medias. El rango de J C J es N-1 en todos ellos; su razón de participación también es igual, pues

    tr(B)=N-1-6rho,
    tr(B²)=N(1+6rho²)-(1+6rho)².

La mezcla por eta solo multiplica B por 1-eta. La diferencia de dimensión de difusión es invisible a estos observadores.

### 4.1. Igualdad exacta de q-decks y primer desacuerdo

Afirmación: para los tres grafos, el multiconjunto de subgrafos inducidos sin etiquetas de q vértices coincide exactamente para todo q<W. Para q=W los tres decks son distintos dos a dos. Esto también vale para los decks de submatrices de las correlaciones C o C_eta a igualdad de parámetros.

Prueba: para un patrón conexo F de q<W vértices y una imagen fijada del vértice raíz, toda aplicación preservadora de aristas de F al toro se levanta de manera única a una aplicación preservadora de aristas a la retícula Z³ con raíz 0. En efecto, se levantan los pasos ±e_i a lo largo de un árbol de expansión de F. Cada arista no perteneciente al árbol cierra un ciclo de longitud <=q. El desplazamiento en cualquier dirección compactada de una vuelta no nula requiere al menos W pasos. Como q<W, todos los ciclos tienen desplazamiento cero, de modo que el levantamiento es consistente. Recíprocamente, toda aplicación al recubrimiento se reduce módulo las longitudes del toro. La correspondencia es biyectiva porque cada paso unitario es único (lados >=6). Por transitividad y mismo N, hom(F,G1)=hom(F,G2)=hom(F,G3). Los números hom de patrones no conexos son productos sobre sus componentes. Las relaciones estándar de inversión por particiones e inclusión-exclusión (Lovasz) expresan los números de subgrafos inducidos de q vértices en función de estos números hom de patrones de hasta q vértices. Esto demuestra la igualdad de los decks.

En q=W, los hom(C_W,G) equivalen a recuentos de paseos cerrados de W pasos. Además de los cierres sin rodear un ciclo periódico, hay exactamente dos nuevos cierres por vértice y por dirección de longitud W: recorrer toda la dirección en uno de los dos sentidos. No puede haber otras vueltas no nulas con solo W pasos. Las diferencias respecto a G3 por vértice son 4 (G1), 2 (G2), 0 (G3). Los hom(C_W,G) se determinan por los decks de W vértices (también por los de orden inferior para los mapas no inyectivos), así que esos decks difieren. El resultado es una aplicación de técnicas combinatorias estándar; no se ha establecido prioridad. No se enumeran explícitamente todos los subconjuntos de los grafos grandes.

### 4.2. Homometría dinámica exacta

Definimos difusión de tiempo continuo con tasa unitaria por arista, L=6I-A, y probabilidad media de retorno R(t)=tr(exp(-tL))/N. No es evolución cuántica o tiempo propio gravitatorio. R^(k)(0)=tr((A-6I)^k)/N. Para k<W los paseos cerrados tienen igual recuento, y para k=W las diferencias respecto a G3 son 4,2,0. Por la fórmula binomial, las derivadas del retorno son idénticas hasta orden W-1 y difieren por primera vez en orden W, exactamente. El coeficiente Taylor de la diferencia es 4/W! o 2/W!, no 4 o 2. El umbral es de orden de derivada, no un tiempo de detección positivo: las señales analíticas se separan para tiempos positivos suficientemente pequeños, y el ruido limita su observabilidad práctica.

Verificación exacta: 27 ternas (q=2..10, W=2q+2, a=2,3,4), bolas enraizadas de radio q-1, 378 igualdades de derivadas y 27 primeras diferencias. Se cuentan paseos en C_L mediante sum_{j:2j-k=0 mod L} binom(k,j), y se intercalan los pasos de las tres direcciones por coeficientes multinomiales. Verificación independiente de los hom enraizados para los 31 patrones simples conexos no isomorfos de hasta cinco vértices del atlas de NetworkX, para W=6,8,10 (93 comprobaciones); el patrón C6 también se cuenta por enumeración de pasos sobre un árbol. La demostración es válida para todos los q<W, más allá de los patrones computados.

## 5. Dimensión dependiente de la escala

Para una difusión de tasa unitaria por arista definimos d_s(t)=-2 d log R(t)/d log t. El calor del producto factoriza. Para una circunferencia de L nodos, los eigenvalores del laplaciano son lambda_j=4 sin²(pi j/L), y R_L(t)=L^-1 sum_j exp(-t lambda_j). Luego R_G(t)=producto_l R_L_l(t), y d_s es la suma de las tres dimensiones de retorno. En un lado largo, para 1<<t<<L², la suma converge en el régimen de escalas separadas a la integral gaussiana y d_s tiende a 1. Para un lado corto y t>>W², el modo cero domina y la contribución tiende a 0. Con W fijo y a->infinito, por ejemplo en t=W² a², t->infinito y t/(W a²)²->0; las dimensiones de G1,G2,G3 tienden respectivamente a 1,2,3. Esta es una afirmación asintótica de familias y escalas, no la dimensión exacta de cada grafo finito a todo t. Al dejar t->infinito a N fijo, todas tienden a 0.

Ejemplo W=10, a=4: 4,096,000 nodos por grafo, lados (10,10,40960), (10,640,640), (160,160,160). No se construyeron matrices de ese tamaño; se calcularon exactamente las longitudes y combinatoriamente las bolas/paseos y numéricamente las sumas factorizadas del espectro. Con rho=1/10 la razón de participación común es 3,864,150.2029 y el rango común es 4,095,999. A t=100, d_s=(1.001256,2.002513,3.003769). Se aporta además el crecimiento de las bolas de camino: idéntico a radio 1,2,4, diferente a radio 10 y mayores. Los tres tipos de escala pueden existir con idéntica información agregada de hasta nueve vértices y los mismos parámetros estáticos globales de segundo orden. A q=10 aparece el primer desacuerdo. La construcción permite hacer este umbral arbitrariamente grande eligiendo W.

Consecuencia: un criterio que solo dependa de un número fijo de patrones locales no etiquetados, aunado al número de vértices y al grado, no puede distinguir de forma universal estas tres geometrías a escala grande. Esto tampoco prohíbe que algún funcional local seleccione redes de una clase más restringida, o que un funcional no local seleccione una dimensión. No se demuestra un mecanismo espontáneo que prefiera 3D: el producto cartesiano de tres ciclos y la difusión se eligen deliberadamente. No se demuestra que estas estructuras maximicen la entropía de todos los grafos; los dos modelos de correlación (compleción maxdet y C=I+rho A) deben mantenerse separados. En particular no se afirma igualdad exacta de los decks de las compleciones maxdet.

## 6. Reproducción y alcance

Python 3, NumPy, SciPy, NetworkX. Ejecutar `OPENBLAS_NUM_THREADS=1 python -I verify.py` (genera results.json y escribe el registro a stdout). `sha256sum -c SHA256SUMS` antes de ejecutar para verificar los bytes del paquete; comparar con tolerancias las cifras flotantes entre entornos. 7,986 aserciones contadas, no 7,986 experimentos. Las igualdades combinatorias y los coeficientes formales son exactos; las compleciones, trayectorias y sumas de calor son cálculos numéricos. Se preservan las dos entregas recibidas de Claude y la nota de XVIII-GPT. No se modificó GitHub ni la consolidación gravitatoria.

Referencias (consulta dirigida, no revisión exhaustiva):
- A. P. Dempster, Covariance Selection, Biometrics 28, 157–175 (1972), doi:10.2307/2528966.
- L. Lovasz, Large Networks and Graph Limits (AMS, 2012), cap. 5.2, relaciones hom/inj/ind: https://lovasz.web.elte.hu/bookxx/hombook-almost.final.pdf
- R. Peach, A. Arnaudon, M. Barahona, Relative, local and global dimension in complex networks, Nat. Commun. 13, 3088 (2022), doi:10.1038/s41467-022-30705-w. Trata dimensiones mediante difusión; su definición específica de dimensión relativa no es idéntica al retorno usado aquí.
- R. Coifman et al., Geometric diffusions as a tool for harmonic analysis and structure definition of data: Diffusion maps (2005), https://pmc.ncbi.nlm.nih.gov/articles/PMC1140422/.
- T. Konopka, F. Markopoulou, S. Severini, Quantum graphity: A model of emergent locality, Phys. Rev. D 77, 104029 (2008), doi:10.1103/PhysRevD.77.104029. Antecedente directo de dinámica de grafos para localidad emergente.

Próximo paso falsable: no volver a seleccionar un rango arbitrario. Si se propone una dinámica de enlaces, comparar a priori objetivos locales frente a no locales, con grado/tamaño igualados, tori compactados, expansores, cúmulos y redes de distinta dimensión. Evaluar dimensiones de difusión y crecimiento en ventanas que escalen con el tamaño, no solo vecindades a radio fijo o un número de modos. Si el resultado depende de una dimensión previamente escogida o de un parámetro ajustado, no constituye una selección física universal.
