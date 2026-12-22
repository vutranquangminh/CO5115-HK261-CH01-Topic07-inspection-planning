"""Markdown tables for ``report/01-geometry-notes.md``, read from the CSV files of ``geometry.study``.

Every number in the report's tables comes from this script, so a rerun of the study and of
``python -m geometry.report_tables results/tv1`` is enough to refresh them.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def _vn(x: float, digits: int = 2) -> str:
    """Number with a decimal comma, as the report writes them."""
    return f"{x:,.{digits}f}".replace(",", "_").replace(".", ",").replace("_", ".")


def _table(header: list[str], align: list[str], body: list[list[str]]) -> str:
    sep = {"l": ":----", "r": "----:"}
    lines = ["| " + " | ".join(header) + " |", "| " + " | ".join(sep[a] for a in align) + " |"]
    lines += ["| " + " | ".join(r) + " |" for r in body]
    return "\n".join(lines)


def _iqr(med: str, q1: str, q3: str, digits: int = 2) -> str:
    return f"{_vn(float(med), digits)} `[{_vn(float(q1), digits)}; {_vn(float(q3), digits)}]`"


def scaling_table(d: Path) -> str:
    rows = [r for r in _rows(d / "scaling_faces.csv")]
    by = {}
    for r in rows:
        by.setdefault(int(r["n_faces"]), {})[r["method"]] = r
    body = []
    for n, g in sorted(by.items()):
        bf, bv = g["bruteforce"], g["bvh"]
        body.append([
            f"{n:,}".replace(",", "."), f"{int(bv['rays_cast']):,}".replace(",", "."),
            _vn(float(bf["time_total_s"]), 4), _vn(float(bf["tri_tests_per_ray"]), 1),
            _vn(float(bv["time_total_s"]), 4), _vn(float(bv["time_bvh_build_s"]), 4),
            _vn(float(bv["node_visits_per_ray"]), 2), _vn(float(bv["tri_tests_per_ray"]), 2),
            _vn(float(bf["time_total_s"]) / float(bv["time_total_s"]), 1) + "x",
            _vn(float(bf["ray_tri_tests"]) / float(bv["ray_tri_tests"]), 1) + "x",
            f"{_vn(float(bv['peak_mem_mb']))} / {_vn(float(bf['peak_mem_mb']))}",
        ])
    header = ["Số mặt $`n`$", "Số tia $`R`$", "Vét cạn: thời gian (s)", "Vét cạn: phép thử tam giác / tia",
              "BVH: thời gian tổng (s)", "BVH: dựng cây (s)", "BVH: nút thăm / tia", "BVH: phép thử tam giác / tia",
              "Tăng tốc thời gian", "Giảm phép thử tam giác", "Bộ nhớ đỉnh BVH / Vét cạn (MB)"]
    return _table(header, ["r"] * 11, body)


def ablation_table(d: Path) -> str:
    body = []
    for r in _rows(d / "ablation_summary.csv"):
        body.append([
            f"`{r['mesh']}`", f"`{r['mode']}`", f"{int(r['n_candidates']):,}".replace(",", "."),
            _iqr(r["coverable_med"], r["coverable_q1"], r["coverable_q3"]),
            _vn(float(r["faces_per_view_med"])),
            _iqr(r["greedy_size_med"], r["greedy_size_q1"], r["greedy_size_q3"], 1),
            _vn(float(r["acceptance_rate_med_pct"]), 1), _vn(float(r["time_med_s"]) * 1000, 1),
        ])
    header = ["Mesh", "Chiến lược", "$`m`$", "Diện tích phủ được $`A_{\\mathrm{cov}} / A`$ (%)",
              "Số mặt TB / viewpoint", "$`k_{95\\%}`$ (greedy)", "Tỷ lệ nhận (%)", "Thời gian (ms)"]
    return _table(header, ["l", "l", "r", "l", "r", "l", "r", "r"], body)


def tests_table(d: Path) -> str:
    body = []
    for r in _rows(d / "ablation_tests.csv"):
        body.append([
            f"`{r['mesh']}`", "$`A_{\\mathrm{cov}}`$" if r["metric"] == "coverable_pct" else "$`k_{95\\%}`$",
            f"`{r['a']}` vs `{r['b']}`", _vn(float(r["median_diff"]), 2), r["n"],
            f"{float(r['p']):.2e}", f"{float(r['p_holm']):.2e}", "có" if r["significant"] == "True" else "không",
        ])
    header = ["Mesh", "Đại lượng", "Cặp", "Chênh lệch trung vị", "Số cặp khác nhau", "$`p`$", "$`p_{\\mathrm{Holm}}`$",
              "Khác biệt ($`\\alpha = 0{,}05`$)"]
    return _table(header, ["l", "l", "l", "r", "r", "r", "r", "l"], body)


def simplification_table(d: Path) -> str:
    body = []
    for r in _rows(d / "simplification.csv"):
        body.append([
            f"`{r['mesh']}`", f"{int(r['actual_faces']):,}".replace(",", "."), _vn(float(r["area_m2"]), 1),
            _vn(float(r["area_ratio_pct"])), _vn(float(r["time_qem_s"]) * 1000, 1),
            _vn(float(r["time_vis_med_s"]) * 1000, 2), _vn(float(r["nnz_med"]), 1), _vn(float(r["coverable_med_pct"])),
            _iqr(r["greedy_k95_med"], r["greedy_k95_q1"], r["greedy_k95_q3"], 1),
        ])
    header = ["Mesh", "Số mặt sau QEM", "Diện tích ($`\\mathrm{m}^2`$)", "Bảo toàn diện tích (%)", "Thời gian QEM (ms)",
              "Thời gian $`\\mathrm{Vis}`$ (ms)", "$`\\mathrm{nnz}`$ trung vị", "$`A_{\\mathrm{cov}} / A`$ (%)",
              "$`k_{95\\%}`$ `[Q1; Q3]`"]
    return _table(header, ["l", "r", "r", "r", "r", "r", "r", "r", "l"], body)


def density_table(d: Path) -> str:
    body = []
    for r in _rows(d / "density_summary.csv"):
        body.append([
            f"`{r['mesh']}`", _vn(float(r["density"])), f"{int(r['n']):,}".replace(",", "."),
            _iqr(float(r["coverable_median"]) * 100, float(r["coverable_q1"]) * 100, float(r["coverable_q3"]) * 100),
            _vn(float(r["greedy_size_median"]), 1), _vn(float(r["ilp_size_median"]), 1),
            f"{r['ilp_optimal_runs']}/{r['seeds']}", _vn(float(r["ilp_bound_median"]), 1),
            r["ilp_statuses"], _vn(float(r["ilp_s_median"])),
        ])
    header = ["Mesh", "$`\\rho`$ (ứng viên / $`\\mathrm{m}^2`$)", "$`m`$", "$`A_{\\mathrm{cov}} / A`$ (%)",
              "$`k_{95\\%}`$ greedy", "$`k_{95\\%}`$ ILP", "ILP chứng minh tối ưu", "Cận dưới ILP", "Trạng thái ILP", "Thời gian ILP (s)"]
    return _table(header, ["l", "r", "r", "l", "r", "r", "r", "r", "l", "r"], body)


def main(argv: list[str] | None = None) -> None:
    d = Path((argv or sys.argv[1:] or ["results/tv1"])[0])
    parts = {"scaling": scaling_table, "ablation": ablation_table, "tests": tests_table,
             "simplification": simplification_table, "density": density_table}
    out = {name: fn(d) for name, fn in parts.items()}
    (d / "tables.json").write_text(json.dumps(out, indent=1, ensure_ascii=False), encoding="utf-8")
    print("\n\n".join(f"<!-- {name} -->\n{text}" for name, text in out.items()))


if __name__ == "__main__":
    main()
