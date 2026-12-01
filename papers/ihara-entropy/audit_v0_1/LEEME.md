# Auditoría de la nota «Cycle-overlap corrections…» v0.1 — Claude, 1 diciembre 2026

## Verificación
- SHA256SUMS: 15/15 correctos. Los cinco ZIP de `archive/` son byte a byte los originales: fase XX, fase XXII, mis auditorías de XX y XXII y mi test de minimalidad. El PDF enviado aparte es idéntico a `note.pdf`.
- `verify.py`, censo: en este entorno no hay sympy ni red para instalarlo. Ejecuté la parte del censo, que no lo usa, sustituyendo el import (`salida_censo_sin_sympy.txt`). La salida coincide línea a línea con run.log: 129 grafos, 4518 signaturas, 1043 grupos, 69 con signaturas no equivalentes, 68 triviales y 1 excepción. Es un método distinto del mío (determinante polinómico por programación dinámica y propagación de conmutación) y llega al mismo resultado.
- `verify.py`, homología entera: la rehice con una forma normal de Smith propia (`snf_peres.py`). ∂1, ∂2 y ∂3 tienen rangos 23, 72 y 24, y todos sus factores invariantes valen 1. H = (Z, Z¹³, 0, 0), sin torsión. GPT tiene razón: mis números de Betti sobre Q y GF(2) no excluían torsión impar, y esto sí la excluye.
- `note.tex` compila sin avisos (4 páginas).
- Revisión matemática:
  - El teorema y su prueba son correctos. Comprobé el orden del error: términos cruzados O(ρ^(2g−1)), Hessiano I + O(ρ) y orden 3 O(ρ^(3g−3)).
  - La proposición de la hoja (complemento de Schur con Cauchy–Schwarz) es correcta.
  - La clasificación finita es correcta e incluye el número de aristas, como debe.

## Problemas encontrados
1. **Referencia mal atribuida.** «Properties determined by the Ihara zeta function of a graph», Electron. J. Combin. 16 (2009) #R84, es de **Yaim Cooper**, no de C. K. Storm (doi:10.37236/173). Además no se citaba en el texto.
2. **Referencia sin autores.** «Zeta functions of signed graphs» es de **D. Li, Y. Hou y D. Wang**, Linear Multilinear Algebra 72 (2024), n.º 16, 2719–2731.
3. **Frase ambigua** en la prueba: «length 2 through g−2» (se refiere a longitudes k con 2 ≤ k ≤ g − 2).
4. **Falta la mejora bipartita.** En grafos bipartitos el error es O(ρ^(2g)), como ya decía el README de XX.
5. **Faltan referencias del contexto:** Bass (1992) para la identidad y Watanabe–Fukumizu (2009) para zeta y Bethe.

## Contribución: versión sugerida v0.2 (`note_v0_2_sugerida.tex` / `.pdf`; cambios en `cambios_v0_1_a_v0_2.diff`)
- Corrige las referencias 1 y 2, cita a Cooper donde se habla de hojas y 2-núcleo, y añade Bass y Watanabe–Fukumizu.
- Aclara la frase 3 y añade la mejora bipartita con su motivo: conmutar un lado de la bipartición cambia ρ por −ρ.
- Hace el contraejemplo transparente:
  - el grafo tiene 4 triángulos (012, 025, 134, 345), y cada signatura tiene 2 negativos;
  - las aristas 02 y 34 están en dos triángulos cada una. En A esos dos triángulos tienen la misma holonomía (q = ∓2); en B, holonomías opuestas (q = 0);
  - de ahí Σq² = 16 frente a 8. Es el mecanismo de cancelación de la fórmula, visto en el ejemplo mínimo. Comprobado en `check_triangulos_testigo.py`.
- No cambia ningún resultado ni ninguna afirmación de novedad. Compila sin avisos (5 páginas).

## Archivos
`snf_peres.py`, `check_triangulos_testigo.py`, sus salidas, `salida_censo_sin_sympy.txt`, la v0.2 sugerida (tex y pdf) y el diff.
