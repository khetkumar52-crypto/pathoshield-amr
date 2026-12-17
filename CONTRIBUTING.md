# Contributing to PathoShield

Thank you for improving the screen! Research-use-first: every change to detection
behavior must keep the benchmark honest (`python benchmark.py` with the example
FASTAs downloaded, see the README).

## How to submit a change

1. Fork the repo, create a branch from `main` (one change per branch).
2. If you touch `pathoshield_engine.py`, add or update a test in `test_engine.py`;
   if you touch the exports, `test_exports.py` has the same rule.
3. Run locally: `python test_engine.py`, `python test_exports.py`, then
   `python benchmark.py` and confirm matched/missed totals did not get worse.
   The benchmark now compares itself against the previous
   `benchmark_results.json` and flags regressions.
4. Open a pull request. Describe what changed and, for detection-behavior changes,
   which benchmark record exercises it.

## House rules

- Detection thresholds (90% identity AND 90% coverage; partial at 60% coverage)
  follow the ResFinder convention. Propose changes with benchmark evidence.
- Allele and mutation records come from the bundled databases; never hardcode
  a gene call. New tables belong in `refdb/` / `pfdb/` under the same file names.
- Keep the web app offline: no new network calls, no telemetry.
- Every user-visible claim in the UI should name its source (PMID or DOI).

## Report a bug

Open an issue using the bug-report template and include the input FASTA
(Trimmed is fine), the JSON export, and the versions shown in the footer.
