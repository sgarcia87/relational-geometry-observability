# AIv1 — Phase XX: signed Ihara zeta and maximum-determinant covariance

Working note, 1 December 2026. Research continuation of XIX and the origins pilot, not a physical theory. F = log det covariance, twice the variable part of Gaussian differential entropy in nats. Independent human/Claude review pending.

## 1. Main result and scope

Let G be a finite simple undirected graph with n vertices, m edges, signed adjacency A_s (entries ±1 on edges), degree matrix D, and finite girth g. Prescribe Sigma_ii=1, Sigma_ij=rho*s_ij on edges; let Sigma_* be the positive definite maxdet completion and F=log det Sigma_*. The constraint is feasible near rho=0 (I+rho A_s). Write B_s for the directed nonbacktracking matrix with entry s_f when arc e can be followed by f without immediate reversal. Let zeta_s(rho)=det(I-rho B_s)^(-1). Define Z=m log(1-rho²)+log zeta_s(rho). For each unoriented edge e, let q_e be the sum of products of signs h(C) over all unoriented simple g-cycles containing e.

**Theorem (local at rho=0):**

    F-Z = -rho^(2g-2) sum_e q_e² + O(rho^(2g-1)).

In bipartite graphs the remainder is O(rho^(2g)), by switching equivalence of rho and -rho. If G has no cycles, F=Z exactly for |rho|<1. For an unsigned graph with cycles the coefficient is strictly negative. In a signed graph it can vanish. This is a fixed finite graph expansion, not a bound uniform in n or g.

## 2. Proof

The known signed Ihara–Bass formula gives the trial precision

    K_B = (I-rho A_s+rho²(D-I))/(1-rho²),  Z = -log det K_B.

For small rho it is positive definite. With M=I+rho A_s, the sparse dual problem minimizes L(K)=tr(K M)-log det K-n over positive definite symmetric K supported on the diagonal and E. Strict convexity and the optimality condition P_E(K^{-1}-M)=0 (P_E is the orthogonal Frobenius projection onto that support) give K_*=Sigma_*^{-1}. Thus L(K_*)=F. Direct substitution yields tr(K_B M)=n, hence L(K_B)=Z. More generally, whenever the completion is positive definite and K_B is positive definite (and |rho|<1),

    Z-F = 2 D_KL(N(0,Sigma_*) || N(0,K_B^{-1})) >= 0.

Indeed tr(K_B Sigma_*)=tr(K_B M)=n and the Gaussian KL formula yields this identity. The unsigned upper bound itself is already in Csikvari–Szegedy, section 9 (see references); the KL rewrite is elementary.

For the precise coefficient, the inverse of K_B is the generating series of signed nonbacktracking walks (not necessarily closed):

    K_B^{-1} = sum_{k>=0} rho^k W_k,
    W_0=I, W_1=A_s, W_2=A_s²-D,
    W_k=A_s W_{k-1}-(D-I)W_{k-2} (k>=3).

The recurrence follows by excluding the immediate reversal of the first edge, using s_e²=1; multiplying the series by I-rho A_s+rho²(D-I) gives (1-rho²)I. A nonbacktracking walk returning to its initial vertex has length at least g. For endpoints of an edge, no nonbacktracking walk of length 2,...,g-2 is possible: a repeated vertex would give a shorter cycle, and a simple path plus the edge would also do so. At length g-1 the walks are exactly the g-cycles through that edge with it deleted. The signed sum is s_e q_e. Therefore the projected gradient R=P_E(M-K_B^{-1}) has diagonal O(rho^g), and on each edge R_ij=-s_e q_e rho^(g-1)+O(rho^g).

The sparse dual Hessian at K is H_K[X]=P_E(K^{-1} X K^{-1}); at rho=0 and K=I it is the identity on the sparse symmetric space. The analytic implicit function theorem at (I,0) yields K_*=I+O(rho), and Taylor expansion of its first-order condition about K_B yields K_*-K_B=-R+O(rho^g). Expanding L to second order around K_B then gives F-Z=-||R||_F²/2+O(rho^(2g-1)). Every unoriented edge occurs twice in the Frobenius norm; this gives the coefficient in the theorem. If all q_e vanish the gradient is O(rho^g), so F-Z=O(rho^(2g)). For a forest the walk series gives exact prescribed entries, so K_B is the optimum.

For unsigned graphs, sum q_e² = g*c_g + 2 sum_{C<C'} |E(C) intersection E(C')|, with c_g the number of simple g-cycles. Signed version inserts h(C)h(C') in the second term. This is the first overlap correction, rather than an additive contribution of independent primes.

## 3. Exact counterexample: same entire signed zeta, different maxdet

Same six-vertex graph, ten edges in this order:

    01 02 05 12 13 14 25 34 35 45
    A: +  +  +  -  +  +  -  +  -  -
    B: +  +  +  -  +  +  +  -  -  +

Both reciprocal zeta polynomials are exactly

    1+4u^4-8u^6+30u^8-56u^10+4u^12-120u^14+457u^16-456u^18+144u^20.

Proof certificate: integer traces of the signed 20x20 nonbacktracking matrices agree for powers 1 through 20; Newton identities give the displayed polynomial. Since the underlying graph is identical, the ordinary unsigned zeta is also identical. The signed sum of primitive cycles at each length can be recovered from these traces by removing repeated cycles (even repeats use the unsigned counts, odd repeats use the signed sums), so even the positive and negative primitive counts by length agree. Yet g=3, sum q_e²=16 vs 8, hence F_A-F_B=-8 rho^4+O(rho^5). Direct exact series gives -8 rho^4-40 rho^6+O(rho^7), with the odd coefficients up to 6 zero. F_A=-10rho²-25rho^4-(250/3)rho^6+..., F_B=-10rho²-17rho^4-(130/3)rho^6+.... Switching and relabeling preserve F, so these signings are not equivalent even allowing both operations. This is a same-topology, univariate signed-zeta ambiguity; no claim about the fully edge-labelled multivariate zeta, nor minimality. Found by exploratory enumeration of small graphs and gauge-fixed signings; the verifier uses the explicit witness only, not the discovery search.

## 4. Cancellation example

On the octahedron with opposite pairs (0,1),(2,3),(4,5), take edges in lexicographic order and signs [-1,-1,-1,-1,-1,-1,+1,+1,-1,+1,+1,-1]. Every edge belongs to two triangles with opposite sign. All q_e vanish. The first residual is -108 rho^6 (next nonzero term -216 rho^8 in the computed truncation), rather than order 4. Thus girth only sets a lower bound on the error order for signed graphs.

## 5. Isolated ring: proof of Claude's extended series

For the n-cycle with total sign h=±1, introduce an auxiliary t near zero. The nonbacktracking inverse on the diagonal is (1+h t^n)/(1-h t^n), and on an edge divided by its sign is (t+h t^(n-1))/(1-h t^n), by summing the two directions and repeated windings. Normalize the inverse by its common diagonal; the resulting covariance has sparse inverse and unit diagonal. It is the maxdet solution at

    rho=(t+h t^(n-1))/(1+h t^n).
    F_h=n log(1-t²)+(n-2) log(1-h t^n)-n log(1+h t^n).

This parametrization is local near zero; do not extend real t to the full feasible negative-h range without further argument.

Write t=rho+h f(t), f(t)=-t^(n-1)(1-rho t). Expand in the formal auxiliary h, holding rho fixed when differentiating f. The first three coefficients of t are f, f'f, f'^2 f+f''f²/2 evaluated at t=rho. Substitution into F gives its coefficient of h as 2rho^n; its coefficient of h³ as

    n(n-1)rho^(3n-4)-2n²rho^(3n-2)+(n²+n+2/3)rho^(3n).

To bound the other odd powers rigorously put w=h rho^(n-2), t=rho y, so y=1-w y^(n-1)(1-rho² y). The analytic implicit function theorem gives y analytic near (w,rho²)=(0,0). F is rho² times an analytic function of (w,rho²). Thus the coefficient of h^k has order at least 2+k(n-2). Odd k>=5 contribute only O(rho^(5n-8)). For n>=4 this is O(rho^(3n)); for n>=5 it is O(rho^(3n+2)). Taking the difference of h=+1 and -1 establishes Claude's pattern for every n>=4:

    F_+-F_- = 4rho^n + 2n(n-1)rho^(3n-4)-4n²rho^(3n-2)+O(rho^(3n)).

For n>=5 the next coefficient at 3n is 2n²+2n+4/3. For n=4 the higher odd powers already contribute at order 12 (exact coefficient 1216/3). The triangle is separate and exactly solvable from its 3x3 covariance; expansion begins 4rho³+12rho^5+36rho^7+(340/3)rho^9.

## 6. Reproduction

    OPENBLAS_NUM_THREADS=1 python3 -I verify.py

Requires Python 3 and numpy. All Taylor computations use Python integer/Fraction coefficients (object arrays). No floating-point threshold. Exact census: all 1099 labelled simple graphs on 1..5 vertices, 129 signed tests (all 64 signings each of K4 and K2,3 and the octahedral cancellation case), five named positive graph tests, scalar ring series n=4..20 and triangle, crosschecked against sparse inverse recursion for n=3..8, and explicit full zeta witness. 2222 assertions. Counts do not imply novelty. `results.json` and `run.log` are deterministic. `audit/` retains the three user-supplied original ZIPs, whose inner manifests (6+5+5=16 entries) were verified. We did not re-run every historical simulation. Claude's measured compactification order is not promoted to a universal theorem; the reported 2:1 relation is asymptotic, not exact at finite rho (see his archived numerical output). His numerical residuals in long rings reach floating point noise; exact series avoid that issue.

## 7. Literature and limits

- P. Csikvari and B. Szegedy, *On Sidorenko's conjecture for determinants and Gaussian Markov random fields*, Random Structures & Algorithms 62 (2023), 335–375. DOI 10.1002/rsa.21112; https://arxiv.org/abs/1801.08425. Section 9, pp.28–29 of arXiv v8, explicitly proves the unsigned Ihara upper bound for the same maxdet quantity. The proof here refines it locally. Section 11 addresses heterogeneous constraints. This is the closest identified antecedent, not merely an analogy with Bethe free energy.
- Y. Watanabe and K. Fukumizu, *Graph Zeta Function in the Bethe Free Energy and Loopy Belief Propagation*, NeurIPS 2009. https://papers.nips.cc/paper_files/paper/2009/hash/b6f0479ae87d244975439c6124592772-Abstract.html
- J. K. Johnson, V. Y. Chernyak and M. Chertkov, *Orbit-Product Representation and Correction of Gaussian Belief Propagation*, ICML 2009. https://icml.cc/2009/papers/543.pdf. Related determinant expansion for specified precision matrices; our inverse problem fixes covariance constraints instead.
- D. Malioutov, J. Johnson and A. Willsky, *Walk-Sums and Belief Propagation in Gaussian Graphical Models*, JMLR 7 (2006). https://www.jmlr.org/beta/papers/v7/malioutov06a.html

The specific coefficient and signed-zeta counterexample were not located in this directed search; no exhaustive novelty claim. Signed zeta aggregates primitive walks, not a list of labelled cycles. This is not a result about integer primes, physical spacetime, or a mechanism selecting 3D. Ramanujan/Riemann graph equivalence does not imply a universal entropy ordering. The original signed-cycle feasibility limit and earlier graph dimensions are separate results. No repositories modified. Suggested external audit: prove the coefficient independently, verify polynomial by the signed Bass determinant, inspect the ring expansion, and search for existing signed maxdet/zeta examples before claiming priority.

## Later exact classification
The [exact minimality audit](audits/exact-minimality/LEEME.md) and [standalone note v0.2](../../papers/ihara-entropy/note.pdf) establish the finite classification for the observer (edge count, signed univariate zeta). Priority and human review remain open.
