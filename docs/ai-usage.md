# AI Usage Log

The assignment allows AI tools for coding and research, and requires the report to declare the tools and the scope of
use. This log is the source for that declaration. Every member also has to understand and explain the code, proofs and
complexity analysis of their own part in the video.

Add a row in the same pull request as the work it describes.

| Date | Member | Tool | Scope | What the member checked |
|---|---|---|---|---|
| 28/11/2026 | `hoangthieu-bk` (TV3) | Claude Code (Claude Opus 5.5) | Porting `tsp/` and `bircher/` into the repository: English comments, the `identity` method, the TSPLIB reader, fixtures and tests, the fixture study `tsp/study.py` | Unit tests and the 30-seed fixture study executed by the tool; review by the member pending |
| 28/11/2026 | `hoangthieu-bk` (TV3) | Claude Code (Claude Opus 5.5) | LKH-3 on Windows: building LKH-3.0.6 from `c4v4/LKH3` (commit `5bd6368`, build-only changes listed in `tsp/lkh.py`), checking the binary on eil51, the credit note in `tsp/lkh.py`, running the LKH tests. The change to run LKH inside its temp folder with relative file names is the member's | eil51 gives 426 with RUNS = 3; the three LKH tests pass with `LKH_BIN` set |
