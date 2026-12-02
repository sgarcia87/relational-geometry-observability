# Lean formalization pilot v0.1

**Pending first successful Lean build.** This branch is a staging area, not a certified publication. Existing main-branch research is unchanged.

Two algebraic lemmas and eight finite signed-Bass/overlap certificates. The recursive determinant is not yet linked formally to Matrix.det. The full analytic correction theorem and the minimality census are NOT formalized.

Lean and Mathlib are pinned to v4.19.0. With elan installed, run:

```sh
cd formalization
lake update
lake exe cache get
lake build
lake env lean Axioms.lean
```

The workflow records dependencies of every theorem and fails on sorryAx. Finite certificates use native_decide, so they trust native evaluation; an axiom report is not a kernel-only certificate. Review the formal statements and any compilation errors before merging. No claim about physical spacetime, integer factorization or the classical Riemann hypothesis follows from these files.

Research direction: Sergi Garcia Mecinas. AI-assisted mathematics and verification.
