# Reproduction

Python 3; install NumPy for phase XVIII (`python -m pip install -r requirements.txt`). Run `python verify.py` from the root to check the snapshot and every original archive manifest. For computational replay, run `python verify.py --replay`; the scripts are executed in temporary directories, leaving original bytes untouched. Exact stdout/JSON comparison is reported; cross-platform floating-point differences may occur. The potentially long XVII census is not skipped in a full replay.

| Directory | Original entry point |
|---|---|
| phases/01-regge | python -I verify.py |
| phases/02-minimality | python -I verify.py |
| phases/03-correlations | python -I verify.py |
| phases/04-dimension-dynamics | python -I verify.py |

The extracted audit directories are provided as originally supplied. Some audit scripts use relative or original local paths: consult their LEEME files or original ZIPs before executing. The root replay does not rerun these audits. It checks all four main scripts and the integrity of the seven archive files. The original ZIPs are the authoritative historical snapshots, including nested archives, original manifests and reproduction logs. The new top-level SHA256SUMS covers the extracted presentation and all seven archives. The count of assertions in a phase is not a count of statistically independent experiments.
