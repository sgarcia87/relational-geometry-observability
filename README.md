# Relational geometry and observability

**Metric ambiguity, correlation geometry and spectral dimension selection**  
Working research v0.1 · 2026-12-01 · not peer reviewed

This project asks which relational observations determine geometry, and which dynamics can select a geometric dimension. It consolidates AIv1 phases XVI, XVI.1, XVII and XVIII. It is a mathematical and computational investigation, not a theory of emergent physical spacetime or gravity.

## Results

| Problem | Result within the stated model | Note |
|---|---|---|
| Discrete curvature | Two piecewise-Euclidean octahedral metrics share the specified aggregate observer but have different angle-deficit multisets. | [XVI](phases/01-regge/README.md) |
| Minimality | For the specified observer, binary edge lengths 1,t (1<t<2) on simplicial spheres require six vertices for ambiguity of the deficit multiset; labelled ambiguity occurs at five. At t=√2 the two six-vertex triangulations have 72/2757 and 266/3328 ambiguous signatures. The latter count is 270 at generic values studied in the audit. | [XVI.1](phases/02-minimality/README.md), [audit](phases/03-correlations/audit/LEEME.md) |
| Correlation geometry | With unsigned incidence X and C=11ᵀ/4+3XXᵀ/8, affine dimension is n−b(G)−1 for a nonempty simple graph with n latent vertices and b bipartite components (including isolates). Equal aggregate correlations and equal effective dimension need not determine affine rank. | [XVII](phases/03-correlations/README.md) |
| Higher-order visibility | The even-cycle / two odd-cycle family has identical unlabelled submatrix decks through order s−1, but different affine ranks; the first distinguishing deck is order s. | [XVII](phases/03-correlations/README.md) |
| Dimension selection | On the relaxed centered PSD trace-one domain, a cubic–quadratic spectral functional selects a uniform rank-three spectrum for 7/18<α<5/9 (at least four available modes). The replicator flow can approach rank three or four at α=0.45. | [XVIII](phases/04-dimension-dynamics/README.md) |
| Dynamic observability | For the same cycle family, the first unequal derivative of the chosen spectral cost is order (s−3)/2. This is a statement about exact derivatives, not a physical minimum observation time. | [XVIII](phases/04-dimension-dynamics/README.md) |

## Core definitions

For a real symmetric correlation matrix C with unit diagonal, let J=I−11ᵀ/n. The distance convention is dᵢⱼ²=2(1−Cᵢⱼ). The centered Gram matrix B=JCJ is positive semidefinite exactly when these data admit a Euclidean representation; the minimum affine embedding dimension is rank(B). A genuine joint correlation matrix C must itself be positive semidefinite, which is a stronger requirement. Coincident elements are possible.

For nonzero B, put P=B/tr(B). The selected spectral cost and dynamics are

    Fα(P)=tr(P³)/3−α tr(P²)/2
    dP/dτ=−P³+αP²+[tr(P³)−αtr(P²)]P.

These are chosen mathematical rules. The flow preserves the relaxed centered PSD domain, trace and initial eigenspaces; it does not guarantee a unit-diagonal correlation lift at fixed scale and mean, and does not derive locality or spatial orientation. Exact positive eigenvalues disappear only asymptotically. The simulation classification uses inverse purity, not exact rank.

## Reproduction

The four phase directories contain the original notes, scripts, archived results and available audit materials. The original complete ZIPs are preserved byte for byte in `archive/`; the extracted copies omit duplicate nested archives and their original outer manifests. Run `python verify.py` for snapshot integrity and `python verify.py --replay` to execute all four phase scripts in temporary copies and compare their JSON and stdout with the recorded results. The first three require only Python 3; XVIII requires NumPy. Floating-point results may differ across platforms; exact combinatorial counts should not. The original archives retain their own manifests. See [REPRODUCE.md](REPRODUCE.md).

The XVIII run is a reconstructed protocol after an interrupted response; the retained data are the new execution (397/35 out of 432 trajectories at α=0.45), not a claim of byte-identical recovery of the lost run. The independent audit of XVIII is pending. The supplied XVII audit is preserved, including the distinction between Gaussian and Rademacher latent variables; zero covariance need not imply independence outside the Gaussian model.

## Scope and prior art

Regge calculus and angle deficits, Euclidean distance geometry (Schoenberg), the unsigned incidence/signless Laplacian rank identity, Spinoza–West's deck theorem and replicator dynamics are known mathematics. The notes state their applications and particular witnesses without claiming priority. See [REFERENCES.md](REFERENCES.md) and [RESUMEN.md](RESUMEN.md). No human peer review or license selected. The earlier gravitational research III–XVI.1 remains a separate exploratory line; this snapshot does not contain its full consolidation or private correspondence.

## Companion repositories

- [modular-homometry](https://github.com/sgarcia87/modular-homometry): modular composition profiles, exact catalogue constructions, optical selectivity and ABC stacks.
- [cosmological-homometry](https://github.com/sgarcia87/cosmological-homometry): inverse problems on prescribed FLRW backgrounds.

These are conceptually related projects with independent hypotheses and proofs, not code dependencies or a unified physical theory.

Research direction: Sergi Garcia Mecinas. AI-assisted derivations, computations and cross-checks: ChatGPT and Claude. The author is responsible for review and any subsequent publication.
