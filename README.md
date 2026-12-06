# Relational geometry and observability

**Metric ambiguity, correlation geometry, holonomy and spectral observability**  
Working research v0.5 · 2026-12-06 · not peer reviewed

This project asks which relational observations determine geometry, and which dynamics can select a geometric dimension. It consolidates AIv1 phases XVI–XXIII (including XVI.1 and the origins pilot). It is a mathematical and computational investigation, not a theory of emergent physical spacetime or gravity.

## Results

| Problem | Result within the stated model | Note |
|---|---|---|
| Discrete curvature | Two piecewise-Euclidean octahedral metrics share the specified aggregate observer but have different angle-deficit multisets. | [XVI](phases/01-regge/README.md) |
| Minimality | For the specified observer, binary edge lengths 1,t (1<t<2) on simplicial spheres require six vertices for ambiguity of the deficit multiset; labelled ambiguity occurs at five. At t=√2 the two six-vertex triangulations have 72/2757 and 266/3328 ambiguous signatures. The latter count is 270 at generic values studied in the audit. | [XVI.1](phases/02-minimality/README.md), [audit](phases/03-correlations/audit/LEEME.md) |
| Correlation geometry | With unsigned incidence X and C=11ᵀ/4+3XXᵀ/8, affine dimension is n−b(G)−1 for a nonempty simple graph with n latent vertices and b bipartite components (including isolates). Equal aggregate correlations and equal effective dimension need not determine affine rank. | [XVII](phases/03-correlations/README.md) |
| Higher-order visibility | The even-cycle / two odd-cycle family has identical unlabelled submatrix decks through order s−1, but different affine ranks; the first distinguishing deck is order s. | [XVII](phases/03-correlations/README.md) |
| Dimension selection | On the relaxed centered PSD trace-one domain, a cubic–quadratic spectral functional selects a uniform rank-three spectrum for 7/18<α<5/9 (at least four available modes). The replicator flow can approach rank three or four at α=0.45. | [XVIII](phases/04-dimension-dynamics/README.md) |
| Dynamic observability | For the same cycle family, the first unequal derivative of the chosen spectral cost is order (s−3)/2. This is a statement about exact derivatives, not a physical minimum observation time. | [XVIII](phases/04-dimension-dynamics/README.md) |
| Locality and diffusion | Fixed-edge maxdet covariance recovers shortest-path distance in the weak-correlation limit. Equal-size tori with the same induced-subgraph decks below the compactification length have different intermediate diffusion dimensions; the deck is for the simple adjacency-based observer, not the full maxdet covariance. | [XIX](phases/05-locality/README.md) |
| Signed orientations | A frustrated cycle of length n has maximum common edge correlation cos(π/n); local square balance does not ensure global balance. | [Origins pilot](phases/06-signed-holonomy/README.md) |
| Ihara and maxdet | Near zero correlation, the leading correction to the signed Ihara expression is −ρ^(2g−2) Σ_e q_e², where q_e sums signed shortest-cycle incidences. A six-vertex signed witness has identical full zeta but different maxdet entropy (−8ρ⁴−40ρ⁶+O(ρ⁷)). | [XX](phases/07-ihara/README.md) |
| Frame compatibility | Calibrated planar half-turns allow flat triangles in 3D but not 2D; pair traces need not determine the cycle holonomy. A cycle of SO(3) transports has exact feasibility threshold cos(π/n)/cos((π−θ)/n). | [XXI](phases/08-half-turns/README.md) |
| Spin lifts | On the Peres 24-ray orthogonality graph, 2^13 central sign classes are triangle-flat and identical in SO(3). Square holonomies yield a binary [504,13,48] code; a minimum-weight twist changes the real four-component maxdet log determinant at fourth order by 768ρ⁴. | [XXII](phases/09-spin-lifts/README.md) |
| Internal and external observers | In Peres, local radius-one cycle outputs convey 0 of 13 hidden bits; calibrated transports from 7 well-chosen centers suffice, with 312 minimal coalitions in two symmetry orbits. Seven measures access coverage under the stated protocol, not intrinsic information. A greedy 31-edge sufficient subset is not a proven minimum. | [XXIII](phases/10-observers/CONSOLIDATION.md) |

## Mathematical note

[Cycle-overlap corrections to signed Ihara zeta bounds for Gaussian maximum-determinant completions — working draft v0.2](papers/ihara-entropy/note.pdf) ([source](papers/ihara-entropy/note.tex), [verification](papers/ihara-entropy/README.md)). The exact finite census covers 4518 tree-gauge signings of connected cyclic simple graphs up to six vertices, grouped by (edge count, signed zeta). The single exceptional pair is minimal and unique up to switching and isomorphism within that range; the other 68 ambiguous groups have equal signed 2-cores. The paper is independent of the exploratory geometry and physical motivation. No priority claim or human peer review.

## Graph-zeta observability supplement (v0.4)

[Scale holonomy, homometry and quaternionic graph zetas](extensions/graph-zeta/README.md) ([reproducibility archive](archive/2026-12-02-graph-zeta-addendum.zip)). The supplement preserves the core phases and adds exact scale-holonomy and weighted theta-graph identities, a finite K4 switching census, an orthogonal signed-graph control and a quaternionic chirality witness. It explicitly distinguishes the known Bloom homometric pair and McKee–Smyth signed graphs from the particular observer comparisons; priority is not claimed. Independent AI-assisted audits support the examples. The candidate Lean files in this supplement are uncompiled, and nonunitary gains are not covariance data in the earlier maxdet model.

## Nonlinear observability supplement (v0.5)

[Point states, moment data and sign couplings](extensions/nonlinear-observability/README.md) distinguishes point-state fibres, separate expectation data and joint pushforward laws. It gives exact magnitude/sign kernel criteria for real monomial observers and a complete component-sign classification for quadratic graph observations including zeros. Q12 controls show that all pair means can agree while a fourth-order expectation differs; the full joint law of those pairs is strictly stronger. The verifier also checks one representative homometric stacking witness from IA_m M7. Run `python extensions/nonlinear-observability/verify.py`. These are classical mathematical reductions applied to explicit models, with finite independent calculations and a preliminary literature map; general nonlinear field observability, physical validation and priority remain open. The ten original phases and earlier supplement are unchanged.

## Companion result: adaptive observability under mixed-source faults (6 December 2026)

The [mixed-source geometry research pilot in IAM certified reasoning](https://github.com/sgarcia87/iam-certified-reasoning/blob/b15ef149973c989306741798b85d04a0f353b609/research/mixed-source-geometry/README.md) studies a separate finite-field problem. Six distinct labelled linear probes of a state (u,v) in F₁₁², with target v, are divided into three two-probe sources. The two slope lists (0,1,2,3,4,5) and (0,1,2,3,5,7) have the same uniform rank-two matroid (also including the target) and the same nine allowed fault pairs, including the three source pairs. A report may differ from the true readings only on a subset of one allowed pair. Both catalogues require six fixed queries; the reported exact deterministic worst-case adaptive optima are five and six, respectively. All six queries suffice in both cases.

The point is that the rank matroid and fault family alone do not determine the adaptive query cost. The pilot documents a finite minimax census, an explicit upper-bound policy and adversarial lower-bound certificates. Projective invariants such as cross-ratios are a question for further work, not an established general criterion. The canonical code, precise fault family and checks remain in the linked repository; a separate external audit and literature review are pending. This cross-reference does not extend the earlier metric, correlation, holonomy or physical models, and no new result on real sensors or gravity is claimed.

## Core definitions

For a real symmetric correlation matrix C with unit diagonal, let J=I−11ᵀ/n. The distance convention is dᵢⱼ²=2(1−Cᵢⱼ). The centered Gram matrix B=JCJ is positive semidefinite exactly when these data admit a Euclidean representation; the minimum affine embedding dimension is rank(B). A genuine joint correlation matrix C must itself be positive semidefinite, which is a stronger requirement. Coincident elements are possible.

For nonzero B, put P=B/tr(B). The selected spectral cost and dynamics are

    Fα(P)=tr(P³)/3−α tr(P²)/2
    dP/dτ=−P³+αP²+[tr(P³)−αtr(P²)]P.

These are chosen mathematical rules. The flow preserves the relaxed centered PSD domain, trace and initial eigenspaces; it does not guarantee a unit-diagonal correlation lift at fixed scale and mean, and does not derive locality or spatial orientation. Exact positive eigenvalues disappear only asymptotically. The simulation classification uses inverse purity, not exact rank.

## Reproduction and audit status

Run `python verify.py` for snapshot and original archive integrity; `python verify.py --replay` runs all ten main phase scripts in temporary copies. Install `requirements.txt` (NumPy, SciPy, NetworkX, SymPy). Use `OPENBLAS_NUM_THREADS=1` for the archived numerical runs. See [REPRODUCE.md](REPRODUCE.md). Original ZIPs are retained byte for byte; the extracted presentation omits duplicate nested ZIPs and outer manifests. Independent AI-assisted audits of XVIII-GPT, XIX, the origins pilot, XX and XXI are now included. XXII and XXIII have also been independently reproduced. The integral homology control gives H1=Z^13; the distinct-check code is [153,13,33]. See [AUDIT_STATUS.md](AUDIT_STATUS.md).

The XVIII run is a reconstructed protocol after an interrupted response; the retained data are the new execution (397/35 out of 432 trajectories at α=0.45), not a claim of byte-identical recovery of the lost run. The independent audit highlights that spectral rank is not intrinsic spatial dimension. The XVII audit distinguishes Gaussian and Rademacher latent variables; zero covariance need not imply independence outside the Gaussian model.

## Scope and prior art

Regge calculus and angle deficits, Euclidean distance geometry (Schoenberg), the unsigned incidence/signless Laplacian rank identity, Spinoza–West's deck theorem and replicator dynamics are known mathematics. The notes state their applications and particular witnesses without claiming priority. See [REFERENCES.md](REFERENCES.md) and [RESUMEN.md](RESUMEN.md). The maxdet/Ihara connection has explicit prior art in Csikvári–Szegedy (2023); see XX. The matrix witness in XXI is a reducible lift, not an irreducible noncommutative example. The signed six-vertex witness and finite minimality/uniqueness classification are exact for the observer (edge count, signed zeta), as established in the subsequent audits and standalone note. No human peer review. No general open-source license is granted. The earlier gravitational models are a separate exploratory line, not consequences of the results presented here.

## Companion repositories

- [modular-homometry](https://github.com/sgarcia87/modular-homometry): modular composition profiles, exact catalogue constructions, optical selectivity and ABC stacks.
- [cosmological-homometry](https://github.com/sgarcia87/cosmological-homometry): inverse problems on prescribed FLRW backgrounds.

- [spectral-detection-horizons](https://github.com/sgarcia87/spectral-detection-horizons): conditional Toeplitz detection horizons for an artificial off-critical zero quartet. This is a separate spectral-observability problem, not an equivalence with graph zetas.

These are conceptually related projects with independent hypotheses and proofs, not code dependencies or a unified physical theory.

Research direction: Sergi Garcia Mecinas. AI-assisted derivations, computations and cross-checks: ChatGPT and Claude. The author is responsible for review and any subsequent publication.

## Copyright and reuse

**All rights reserved.** See [LICENSE.md](LICENSE.md) for the rights notice, third-party and legal exceptions, and the absence of a general reuse license. Academic citation is welcome; this is a public research repository, not a grant of open-source rights.
