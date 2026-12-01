# AI Usage Log

The assignment allows AI tools for coding and research, and requires the report to declare the tools and the scope of
use. This log is the source for that declaration. Every member also has to understand and explain the code, proofs and
complexity analysis of their own part in the video.

Add a row in the same pull request as the work it describes.

| Date | Member | Tool | Scope | What the member checked |
|---|---|---|---|---|
| 2026-11-29 | Nguyễn Hoàng Việt (`NHViet03`) | Cursor (Gemini) | `geometry/` baseline (QEM mesh simplification, SAH-BVH + Möller–Trumbore ray casting, candidate sampling, study script), unit tests in `tests/test_geometry.py`, and report draft `report/01-geometry-notes.md` | Verified all 4 visibility checks and SAH-BVH exact equivalence against brute-force Möller–Trumbore (`(vis_bvh != vis_bf).nnz == 0`), outward normals/areas on analytic meshes, QEM error quadrics and complexity proofs, and reran `pytest` + `python -m geometry.study all` locally |
| 27/11/2026 | `vutranquangminh` (TV4) | Claude Code (Claude Fable 5.2) | First version of `routing/` and `experiments/` and their unit tests, written from the frozen signatures in `PLAN.md`; the routing study script and its runs; the draft of the TV4 tab of the shared report; drafting of the repository documents from the assignment and the team plan | Unit tests, scaling benchmark, routing study and smoke run executed by the tool; review by the member pending |
| 28/11/2026 | `hoangthieu-bk` (TV3) | Claude Code (Claude Opus 5.5) | Porting `tsp/` and `bircher/` into the repository: English comments, the `identity` method, the TSPLIB reader, fixtures and tests, the fixture study `tsp/study.py` | Unit tests and the 30-seed fixture study executed by the tool; review by the member pending |
| 28/11/2026 | `hoangthieu-bk` (TV3) | Claude (claude.ai chat, Claude Opus 5.5) | LKH-3 for Windows: built LKH-3.0.6 from `c4v4/LKH3` (commit `5bd6368`) with three build-only changes (listed in `tsp/lkh.py`), checked the Linux build on eil51 and berlin52; rewrote how `tsp/lkh.py` calls LKH (inside the temporary folder, with relative file names) | Reviewed and accepted the build changes and the new call in `tsp/lkh.py` |
| 28/11/2026 | `hoangthieu-bk` (TV3) | Claude Code (Claude Opus 5.5) | Checked `LKH-3.exe` on Windows (eil51 gives 426 with RUNS = 3), wrote the credit note in `tsp/lkh.py`, ran the unit tests and reran `tsp.study`; added the Wilcoxon + Holm tests, OPT hits, largest gaps and the double-tree / Christofides scaling to `tsp/study.py` | Reviewed and accepted the changes; the three LKH tests pass with `LKH_BIN` set |
| 28/11/2026 | `hoangthieu-bk` (TV3) | Claude (claude.ai chat, Claude Opus 5.5) | Draft of the TV3 report (the TV3 tab of the team Google Doc) and the TV3 video slides, written from the `tsp.study` output | Rechecked the numbers against `results/tv3/` and the proofs |
