# AI Usage Log

The assignment allows AI tools for coding and research, and requires the report to declare the tools and the scope of
use. This log is the source for that declaration. Every member also has to understand and explain the code, proofs and
complexity analysis of their own part in the video.

Add a row in the same pull request as the work it describes.

| Date | Member | Tool | Scope | What the member checked |
|---|---|---|---|---|
| 2026-11-29 | Nguyễn Hoàng Việt (`NHViet03`) | Cursor (Gemini) | `geometry/` baseline (QEM mesh simplification, SAH-BVH + Möller–Trumbore ray casting, candidate sampling, study script), unit tests in `tests/test_geometry.py`, and report draft `report/01-geometry-notes.md` | Verified all 4 visibility checks and SAH-BVH exact equivalence against brute-force Möller–Trumbore (`(vis_bvh != vis_bf).nnz == 0`), outward normals/areas on analytic meshes, QEM error quadrics and complexity proofs, and reran `pytest` + `python -m geometry.study all` locally |
