# Exploración: entropía de máxima información y función zeta de Ihara — Claude, 1 diciembre 2026

Nota de trabajo. Analogía matemática, no un método para los números primos enteros. No he comprobado si el resultado 2 está publicado.

## Resultados (`zeta_ihara.py` y sus salidas)
1. **Identidad conocida (Ihara–Bass multivariante; Watanabe y Fukumizu, 2009).** La precisión «de Bethe» K_B, que es exacta en árboles, cumple −log det K_B = m·log(1 − ρ²) + log ζ_G(ρ), donde log ζ_G(u) = Σ_ℓ N_ℓ u^ℓ/ℓ y N_ℓ cuenta los paseos cerrados no retrocedentes. Lo verifiqué a precisión de máquina (≤ 9e−16) en 8 grafos.
2. **La máxima entropía de Dempster es la zeta de Ihara hasta un orden alto.** Con g la cintura del grafo (la longitud de su ciclo más corto):

   log det Σ_maxent = m·log(1 − ρ²) + log ζ_G(ρ) + O(ρ^(2g − 2)).

   - El orden aparente medido es 4 en el triángulo, 6 en C4, K2,3, K3,3 y Q3, y 8 en Petersen.
   - En un ciclo aislado C_ℓ, la discrepancia es −ℓ·ρ^(2ℓ − 2): el cociente tiende a 1 para ℓ = 3, 4, 5, 6 y 8.
   - La fórmula de GPT en XIX, −mρ² + (2c4 − m/2)ρ⁴, es exactamente el desarrollo de m·log(1 − ρ²) + log ζ hasta ρ⁴. Con triángulos, la zeta también da el término ρ³: 2 por triángulo.
3. **La preferencia de XVIII por los ciclos es la zeta.** La aproximación por la zeta reproduce el orden de entropías: 1D > 2D > 3D > expansor. Falla más cuantos más ciclos cortos interactúan entre sí (diferencia de 3e−3 en 1D frente a 8e−5 en el expansor, con ρ = 0,15).
   - En lenguaje de primos: cada primo del grafo de longitud ℓ, es decir, cada ciclo primitivo con orientación, suma ρ^ℓ a la entropía.
   - Primos de longitud 4 por vértice: 20 (1D), 12 (2D), 6 (3D) y 1,56 (expansor).
4. **Ramanujan.** El expansor es de Ramanujan (|λ| no trivial = 4,349 < 2√5 = 4,472); los toros no lo son (5,97, 5,76 y 5,00). Para grafos regulares, «Ramanujan» equivale a que la zeta de Ihara cumpla la hipótesis de Riemann del grafo. El grafo que la cumple es el que tiene menos primos cortos y menos entropía.

## Límites
- La zeta de Ihara cuenta los primos de un grafo, no los de los enteros. La conexión con Riemann es de analogía: zeta, primos y espectro.
- El resultado 2 está medido numéricamente en grafos pequeños, no demostrado.
