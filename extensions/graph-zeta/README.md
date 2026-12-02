# Scale holonomy, homometry and quaternionic graph zetas

**Working supplement v0.4 · 2 December 2026 · not peer reviewed.** Research direction: Sergi Garcia Mecinas; AI-assisted derivations and computational cross-checks with ChatGPT and Claude. This supplement extends the graph-observability questions of phases XX–XXIII, not their physical interpretation. It does not replace the [Ihara–maxdet note](../../papers/ihara-entropy/README.md).

## 1. Scale holonomy and local observations

On a connected simple graph choose positive reciprocal weights w_uv w_vu = 1, with log weights k_uv = −k_vu. A vertex-unit calibration adds a potential difference to k. The sum around every oriented cycle is invariant; all weights can be calibrated to 1 precisely when all cycle sums vanish (use a rooted spanning tree and path independence). A common angular sign may be treated separately. These are standard gain-graph/switching facts.

For the nonbacktracking matrix B with entry B_(e,f)=w_f for an allowed transition, let P(u)=det(I−uB) and ζ=1/P. On a cycle C_n with oriented holonomy H, the two nonbacktracking directed cycles give P(u)=(1−Hu^n)(1−H^−1u^n). With positive gains its two groups of eigenvalues have radii |H|^(±1/n). For all reciprocal scalar weights, inversion of every weight preserves the polynomial (reverse closed walks). A cycle measurement with retained orientation can distinguish H from H^−1; the zeta cannot.

On the even periodic ladder C_W □ K₂, give the two closing horizontal edges gain b^K in the same orientation and leave all other gains 1. Every elementary square has trivial holonomy, but each horizontal circuit has holonomy b^K. All nonbacktracking traces agree with the flat ladder through length W−1; the difference at W is 2W(b^K+b^−K−2). This is an equality of specified observables, not of all local calibrated measurements. If b=2, K=1, the difference is W.

For the positive weighted adjacency W, ρ(W)≥ρ(A), equality iff the connection is flat. With positive Perron vectors x of W and v of A, put r_i=x_i/v_i; summing the weighted eigenvector equations gives ρ(W)Σv_i²=Σ_{i~j}v_iv_j(w_ij r_j/r_i+w_ji r_i/r_j)≥ρ(A)Σv_i² by AM–GM. Equality gives w_ij=r_i/r_j. The corresponding nonbacktracking result holds on a finite connected graph of minimum degree two that is not a simple cycle. B_0 is irreducible; B_w and B_(w^−1) are isospectral by closed-walk reversal. If x,y are positive right Perron vectors, Cauchy–Schwarz rowwise gives B_0 sqrt(xy)≤ρ(B_w)sqrt(xy), and equality telescopes around each nonbacktracking closed walk. Simple cycles follow by the explicit formula. This argument concerns positive reciprocal gains, not arbitrary phases or quaternionic matrices. A tree has no finite Ihara pole; leaf edges are not recoverable by such a zeta.

The finite K₄ census over the 729 assignments k∈{−1,0,1} on six oriented edges gives 201 switching classes, 12 orbits after automorphisms and inversion, and 12 distinct weighted zetas in base 2. This does not classify general gains or larger graphs. The original audit had a tautological consistency check; the later exact code checks all assignments and confirms the counts.

## 2. Scalar homometry on theta graphs

Take r internally disjoint paths of length two between X and Y, each with reciprocal transport and total gain g_i=b^k_i. Their holonomies are g_i/g_j. Local calibration multiplies every path gain by a common factor. Set S=(Σg_i)(Σg_i^−1). The reciprocal weighted Bass identity follows from B=UV−J, where J reverses arcs with reciprocal weights, J²=I. Sylvester's determinant identity yields P=(1−u²)^(m−n) det(I−uW+u²(D−I)). Eliminating the r internal vertices gives

    P(u)=(1−u⁴)^(r−2)[(1+(r−1)u⁴)²−u⁴ S].

Thus equality of Laurent difference multisets of integer exponents is equivalent to equality of P for all positive bases; for just one base it is sufficient but not necessary. The classical Bloom (1977) pair A=(0,1,4,10,12,17), B=(0,1,8,11,13,17) has identical difference multiset and no translation/reflection equivalence. Their full weighted zetas and weighted adjacency polynomials coincide. The triple pattern {0,1,4} has one translated occurrence in A and none in B. This is a use of a known homometric pair, not discovery of the pair. For arbitrary labelled path exponents, r−1 oriented comparisons forming a spanning tree suffice and are necessary to reconstruct them up to a common translation; that is not a lower bound for binary discrimination of known candidates.

For fixed base 2, the exponent lists (0,0,0,0,6,7) and (0,0,1,2,4,8) collide in the zeta although they are not homometric; base 3 distinguishes them. With mixed path lengths, a collision is given by the length-2 and length-3 exponent lists A: (0,1,3), (1,2,4); B: (0,−1,−3), (1,0,−2). Exact block/determinant checks support the equality; the audit records a rejected equivalent control and corrected distinguishing controls. The original pilot also checked complex scalar powers (2i)^k, a commutative subalgebra, not a genuinely noncommutative case.

## 3. Orthogonal signed adjacency: known witnesses

Let A be a real symmetric signed adjacency matrix of a simple graph with A²=dI, d≥2. The graph is d-regular, N is even, m=Nd/2 and eigenvalues ±√d each occur N/2 times. For prescribed edge covariances ρ A_ij with unit diagonal, the feasible covariance I+ρA is positive definite when |ρ|<1/√d. Its inverse (I−ρA)/(1−dρ²) vanishes on nonedges; hence it is the unique maxdet completion by the standard first-order characterization and strict concavity of log det. Write F=log det(I+ρA) and Z=m log(1−ρ²)−log P(ρ). Signed Bass gives

    P(u)=(1−u²)^(m−N)(1+(d−2)u²+(d−1)²u⁴)^(N/2),
    F−Z=(N/2) log(1−d(d−1)²ρ⁶/(1−ρ²)²).

The gap starts at order ρ⁶, is strictly negative for nonzero admissible ρ, and diverges negatively at the positive-definiteness boundary. F is a Gaussian log determinant, not quantum entropy. The signed triangle sum on each edge is zero; the signed square sum on each edge is −(d−1), by off-diagonal entries of A²=0. When triangles exist, distinguish the square sum from the girth-cycle quantity in phase XX.

The 16-vertex signed Q₄ and signed doubled cycle C₈[2] have N=16, d=4, identical signed zeta and F for every admissible ρ, but nonisomorphic underlying graphs. Their unsigned square counts are 24 and 40, respectively (signed counts 24 negative/0 positive and 32 negative/8 positive); the ordinary unsigned zeta distinguishes them. The independent audit identifies these as S₁₆ and T₁₆ in McKee–Smyth's 2007 classification. The pair is known; it is retained as a control, not a novelty claim. This complements rather than replaces the phase XX equal-zeta/different-F witness.

## 4. Quaternionic theta networks

For r internally disjoint paths of lengths L_i≥2 and total quaternionic gains g_i=s_i q_i, s_i>0 and |q_i|=1, use the standard complex 2×2 representation φ of H. Define the complex determinant of the block nonbacktracking operator, not an ordinary quaternionic determinant. Set x_i=u^L_i, w_i=x_i/(1−x_i²), a=1+Σx_i²/(1−x_i²), Q=Σw_i g_i, R=Σw_i g_i^−1. Compress paths, retaining the nonbacktracking rule and the weights x_i φ(g_i). The reversal block squares to x_i²I on each path pair. Sylvester and Schur complements give the rational identity (which extends as a polynomial):

    P(u)=Π_i(1−x_i²)² det_C(a²I₂−φ(QR)).

The last determinant equals a⁴−2a² Re(QR)+|Q|²|R|². Each term depends only on lengths, scales and the real Gram matrix of the unit quaternions. In particular P is invariant under simultaneous O(4) action, while unit quaternion changes of terminal frames act by SO(4). The witness (1,2i,4j,16k) vs (1,−2i,−4j,−16k) has equal Gram and pair trace/determinant data, but the trace of the ordered product of three normalized holonomies based at a common terminal is −2 vs +2. Distinct asymmetric scales exclude a terminal exchange (inverted exponent set {0,2,3,4} differs from {0,1,2,4}) after common rescaling. Thus the networks are not gauge-equivalent even allowing relabeling. The observable needs a common reference and ordered composition. Four paths are necessary only for this full-rank Gram chirality mechanism, not for all collisions.

The audit also gives (1,i,j,k) vs (1,1,i,−i) at equal scales and equal lengths: |Σq_i|²=4 in both, so P agrees despite different Gram matrices. Unequal lengths (2,3,4,5) distinguish the pair. The K₄ control shows that quaternionic conjugation of every gain is not a universal zeta symmetry: tr B³ changes from −12 to +12. Unlike scalar inversion, the order matters. Prior work on quaternionic weighted graph zetas and Study determinants is direct context; this is not a claim of priority for the formalism.

## 5. Scope, evidence and reproduction

The selected original scripts, output files, audit excerpts/full graph-specific reports, and provenance digests are in [the reproducibility supplement](../../archive/2026-12-02-graph-zeta-addendum.zip). Extract and follow its README. The historical scale pilot recorded 42,497 assertions (41,034 exact, 1,463 numerical), the scalar theta pilot 56 exact assertions, and the quaternion pilot 85 exact assertions; these are code checks, not independent mathematical theorems. Independent AI-assisted audits support the formulas and examples, identify the known signed witness, and correct the finite K₄ census implementation. The archive intentionally omits private continuity material and unrelated physical experiments. Candidate Lean lemmas in this archive have not been compiled. No human peer review or exhaustive priority check has been carried out. The original main phases and their replay protocol are unchanged.

Nonunitary reciprocal gains cannot be inserted into the previous normalized symmetric covariance model merely by multiplying orthogonal transport blocks: reciprocity and transpose symmetry force the scale to 1 for nonzero fixed correlation. No physical law, spacetime dimension, gravity, or proof of the classical Riemann hypothesis follows from these graph examples. The separate [spectral detection horizons](https://github.com/sgarcia87/spectral-detection-horizons) manuscript concerns a different conditional Toeplitz problem, not an equivalence with graph zeta functions.

### References and priority status

- G. S. Bloom, “A counterexample to a theorem of S. Piccard,” J. Combin. Theory A 22 (1977), 378–379. DOI: [10.1016/0097-3165(77)90013-9](https://doi.org/10.1016/0097-3165(77)90013-9).
- J. Rosenblatt and P. D. Seymour, “The structure of homometric sets,” SIAM J. Algebraic Discrete Methods 3 (1982), 343–350.
- J. McKee and C. Smyth, “Integer symmetric matrices having all their eigenvalues in the interval [−2,2],” J. Algebra 317 (2007), 260–290.
- N. Konno, H. Mitsuhashi and I. Sato, “The quaternionic second weighted zeta function of a graph and the Study determinant,” Linear Algebra Appl. 510 (2016), 92–109. DOI: [10.1016/j.laa.2016.08.007](https://doi.org/10.1016/j.laa.2016.08.007).
- R. D. Nussbaum, “Convexity and log convexity for the spectral radius,” Linear Algebra Appl. 73 (1986), 59–122. DOI: [10.1016/0024-3795(86)90233-8](https://doi.org/10.1016/0024-3795(86)90233-8).
- See the phase XX references for the signed Bass and Gaussian maximum-determinant context. The mathematical tools and homometric/orthogonal witnesses have established precedents. The specific theta-observability examples require a fuller literature review before any claim of originality.
