# Reproduction — v0.4

Install dependencies: `python -m pip install -r requirements.txt`. Run `python verify.py` for snapshot and archive manifest checks; run `OPENBLAS_NUM_THREADS=1 python verify.py --replay` for isolated main-script replay across all ten directories. Cross-platform floating point comparisons may differ; inspect numeric tolerances and exact counts rather than assuming byte identity on other systems. Audit scripts are archived and extracted for consultation; the root replay does not rerun them. Some require input scripts or original local paths: see their LEEME files. Original ZIPs are the authoritative historical snapshots.

| Directory | Original entry point |
|---|---|
| phases/01-regge | python -I verify.py |
| phases/02-minimality | python -I verify.py |
| phases/03-correlations | python -I verify.py |
| phases/04-dimension-dynamics | python -I verify.py |
| phases/05-locality | python -I verify.py |
| phases/06-signed-holonomy | python -I verify.py |
| phases/07-ihara | python -I verify.py |
| phases/08-half-turns | python -I verify.py |
| phases/09-spin-lifts | python -I verify.py |

See [AUDIT_STATUS.md](AUDIT_STATUS.md). Assertions are not counts of independent experiments.

- `phases/10-observers`: `python -I verify.py` (g++ C++17). Audit: see [consolidation](phases/10-observers/CONSOLIDATION.md).
- `papers/ihara-entropy`: `python -I verify.py` with NetworkX and SymPy; compare `run.log`. `pdflatex note.tex` twice for the PDF. This is separate from the main replay.

## Supplement v0.4

Extract `archive/2026-12-02-graph-zeta-addendum.zip` in a temporary directory, run `sha256sum -c SHA256SUMS`, and follow the enclosed README for the individual scripts. The existing root `--replay` procedure still replays the ten original phase directories; it does not rerun this supplement. See [the scope and derivations](extensions/graph-zeta/README.md). Historical floating-point output is not an interval certificate.
