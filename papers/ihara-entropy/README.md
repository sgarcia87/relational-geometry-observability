# AIv1 — Ihara note, working draft v0.2

This package closes the finite minimality question of phase XX (for the observer `(number of edges, univariate signed Ihara zeta)`) and records an integral homology control of phase XXII. It is not a new numbered exploratory phase.

- `note.pdf` and `note.tex`: standalone revised English mathematical draft; author approval and external mathematical review required. No claim of priority.
- `verify.py` and `run.log`: independent exact classification using polynomial determinant subset dynamic programming, BFS tree gauge fixing and GraphMatcher plus vertex-switching propagation; not Claude's determinant evaluation and cycle-basis test. Graph atlas completeness is a standard library dependency. Counts: 129 connected cyclic graphs, 4518 tree-gauge signings, 1043 groups, 69 groups with inequivalent representatives, 68 equivalent signed 2-core groups, one exceptional two-signing group. Trees handled analytically. Includes exact integer Smith normal form of the triangle boundary in the Peres cycle lattice; all 72 nonzero invariant factors are 1, proving H1 = Z^13. Higher homology vanishes because every triangle belongs to exactly one tetrahedron and their boundaries span a primitive rank-24 submodule of the rank-24 kernel. The clique complex has no higher cells (mutually orthogonal rays in R^4).
- `archive/`: unchanged phase XX and XXII originals, XX and XXII audits and exact minimality test. Their own inner manifests are retained. The two newly supplied archives have 11+7 valid manifest entries.
- `min_replay.txt`: output from Claude's `test_nucleos.py`, byte-identical to archive. `spin_replay.txt`, `spin_series.txt`, `spin_entropy.txt`: output from Claude's XXII checks, byte-identical to archive. Not every historical script was replayed.

## Reproduction

    python -m pip install -r requirements.txt
    python -I verify.py
    sha256sum -c SHA256SUMS

`verify.py` uses exact integer arithmetic for the polynomial census and Smith normal form, rather than floating-point approximations. The original XX code in its archive requires NumPy. Audits require NetworkX and NumPy. The code was run with NetworkX 3.6.1 and SymPy (see requirements). To reproduce the PDF: `pdflatex note.tex` twice.

## Interpretation and limitations

Equal zeta alone does **not** imply minimality at six vertices, since tree edges are invisible to Ihara zeta. Fix the edge count, or remove the tree contribution m log(1-rho^2). The classification concerns connected finite simple graphs and their signings, common magnitude and positive definite Gaussian maximum-determinant completions. Equality of analytic functions for the 68 cases follows from exact leaf removal, not Taylor truncation. F is log determinant, twice the variable part of differential entropy. The term in phase XX is a weak-correlation expansion for fixed graphs.

Claude's reduced spin code [153,13,33] corrects up to 16 arbitrary errors among distinct binary parity checks; [504,13,48] corrects 23 among the 504 coordinates, not 23 independently different parity observables. The equivalence of rational and mod-2 Betti numbers alone does not exclude odd torsion; the new integer Smith calculation does. This does not imply a physical spin code or prove contextuality causes the ambiguity.

Literature: the closest antecedent is Csikvari–Szegedy, DOI 10.1002/rsa.21112, arXiv:1801.08425v8, section 9, p. 28. Signed Ihara zeta is established. The signed-zeta article DOI 10.1080/03081087.2023.2296578 was accessible only through its abstract on this pass. Directed search did not locate the specific coefficient or pair, but does not establish novelty. No GitHub writes, journal submission or licensing decisions in this turn.

## Revision v0.2

Based on Claude's suggested revision, preserved verbatim in `audit_v0_1/` and `archive/auditoria_nota_Ihara_v0_1.zip`. The preceding v0.1 is preserved as an original ZIP. Corrected Cooper attribution, Li–Hou–Wang author metadata and the references to Bass and Watanabe–Fukumizu. Checked the primary-source location of the unsigned bound: Csikvári–Szegedy arXiv v8, section 9 (p. 28). Clarified the bipartite remainder separately from the cancellation case; clarified cyclic non-backtracking terminology. No new theorem or claim of novelty. The Peres homology control is ancillary, not part of the Ihara theorem.

The full text of the signed-zeta article remains to be examined. Human review and author approval are pending.

## Repository integration
This extracted presentation retains the final PDF, TeX, verifier, results and text audit. References to its standalone `archive/` and `SHA256SUMS` above concern the complete historical v0.2 paper bundle, not this extracted directory. The original XX/XXII and minimality archives are at repository root `archive/`. The standalone bundle also retains earlier draft and suggested audit PDFs.
