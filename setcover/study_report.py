"""Tables (Markdown) and figures (PNG) for the TV2 report section, from the CSVs of setcover.study.

    python -m setcover.study_report [--out results/tv2]

Needs pandas, matplotlib and tabulate in addition to requirements.txt.
"""
from __future__ import annotations

import cProfile
import io
import pstats
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

R = Path("results/tv2")
FIG = R / "figures"
C = {"naive": "#257de0", "incremental": "#f47230", "lazy": "#00b894",
     "L": "#257de0", "U": "#f47230"}
MK = {"naive": "o", "incremental": "s", "lazy": "^", "L": "o", "U": "s"}


def style(ax):
    ax.grid(True, which="major", color="#e4e4e4", lw=0.8)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#9c9c9c")


def q(x):
    return f"{np.median(x):.3g} [{np.percentile(x, 25):.3g}; {np.percentile(x, 75):.3g}]"


def gap_table(df):
    df = df.copy()
    df["gap"] = (df.k_greedy - df.k_ilp) / df.k_ilp * 100
    df["gap_prune"] = (df.k_prune - df.k_ilp) / df.k_ilp * 100
    df["gap_lp"] = (df.k_greedy - df.lp) / df.lp * 100
    df["ilp_lp"] = (df.k_ilp - df.lp) / df.lp * 100
    out = ["| Mesh | τ | Greedy | Greedy + prune | ILP (OPT) | LP | Gap greedy/OPT (%) | Gap greedy+prune/OPT (%) | Gap greedy/LP (%) | Ratio max greedy/OPT | H(Δ) median | ILP time (s) |",
           "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for (mesh, tau), g in df.groupby(["mesh", "tau"], sort=False):
        out.append(f"| {mesh} | {tau:g} | {q(g.k_greedy)} | {q(g.k_prune)} | {q(g.k_ilp)} | {q(g.lp)} | "
                   f"{q(g.gap)} | {q(g.gap_prune)} | {q(g.gap_lp)} | {(g.k_greedy / g.k_ilp).max():.3f} | "
                   f"{np.median(g.H_delta):.2f} | {q(g.t_ilp)} |")
    stats = []
    for (mesh, tau), g in df.groupby(["mesh", "tau"], sort=False):
        w1 = wilcoxon(g.k_greedy, g.k_ilp, zero_method="wilcox")
        w2 = wilcoxon(g.k_greedy, g.k_prune, zero_method="wilcox")
        stats.append(dict(mesh=mesh, tau=tau,
                          greedy_eq_opt=int((g.k_greedy == g.k_ilp).sum()),
                          p_greedy_vs_ilp=w1.pvalue, prune_helped=int((g.k_prune < g.k_greedy).sum()),
                          p_prune=w2.pvalue if (g.k_prune != g.k_greedy).any() else 1.0,
                          lp_integral=int((np.abs(g.lp - g.k_ilp) < 1e-6).sum()),
                          max_ratio=(g.k_greedy / g.k_ilp).max(), min_Hdelta=g.H_delta.min(),
                          max_ratio_lp=(g.k_greedy / g.lp).max(),
                          count_med=np.median(g.k_greedy_count), count_vs_area_p=(wilcoxon(g.k_greedy_count, g.k_greedy).pvalue if (g.k_greedy_count != g.k_greedy).any() else 1.0),
                          count_better=int((g.k_greedy_count < g.k_greedy).sum()), count_worse=int((g.k_greedy_count > g.k_greedy).sum())))
    st = pd.DataFrame(stats)
    # Holm over the 8 tests (4 groups x 2 comparisons)
    ps = np.concatenate([st.p_greedy_vs_ilp.values, st.p_prune.values])
    order = np.argsort(ps)
    adj = np.empty_like(ps)
    run = 0.0
    for r, i in enumerate(order):
        run = max(run, min(1.0, (len(ps) - r) * ps[i]))
        adj[i] = run
    st["p_greedy_vs_ilp_holm"] = adj[: len(st)]
    st["p_prune_holm"] = adj[len(st):]
    return "\n".join(out), st


def ablation_tables(df):
    df = df.copy()
    df["gap"] = (df.k_greedy - df.k_ilp) / df.k_ilp * 100
    txt = {}
    for exp, label in [("tau", "τ"), ("theta", "θ (độ)"), ("V", "|V|")]:
        d = df[df.exp == exp]
        rows = [f"| Mesh | {label} | Diện tích phủ được (%) | nnz(Vis) | Greedy | ILP (OPT) | LP | Gap greedy/OPT (%) | Số pop heap | Thời gian ILP (s) |",
                "|---|---|---|---|---|---|---|---|---|---|"]
        for (mesh, lv), g in d.groupby(["mesh", "level"]):
            rows.append(f"| {mesh} | {lv:g} | {np.median(g.coverable_frac) * 100:.1f} | {np.median(g.nnz):.0f} | "
                        f"{q(g.k_greedy)} | {q(g.k_ilp)} | {q(g.lp)} | {q(g.gap)} | {q(g.heap_pops)} | {q(g.t_ilp)} |")
        txt[exp] = "\n".join(rows)
    return txt


def slope(x, y):
    return np.polyfit(np.log(x), np.log(y), 1)[0]


def scaling_table(df):
    med = df.groupby(["method", "n"]).median(numeric_only=True).reset_index()
    rows = ["| n = \\|F\\| | m = \\|V\\| | nnz | k | naive: thời gian (s) | naive: phần tử Vis đã đọc | incremental: thời gian (s) | incremental: số lần cập nhật | lazy: thời gian (s) | lazy: số pop | lazy: phần tử Vis đã đọc |",
            "|---|---|---|---|---|---|---|---|---|---|---|"]
    for n in sorted(med.n.unique()):
        g = med[med.n == n].set_index("method")
        nv = g.loc["naive"] if "naive" in g.index else None
        rows.append(f"| {n:,} | {int(g.loc['lazy','m']):,} | {int(g.loc['lazy','nnz']):,} | {int(g.loc['lazy','k']):,} | "
                    + (f"{nv.time:.4f} | {int(nv.c_entries_touched):,} | " if nv is not None else "– | – | ")
                    + f"{g.loc['incremental','time']:.4f} | {int(g.loc['incremental','c_gain_updates']):,} | "
                    f"{g.loc['lazy','time']:.4f} | {int(g.loc['lazy','c_heap_pops']):,} | {int(g.loc['lazy','c_entries_touched']):,} |")
    sl = {}
    for meth in ["naive", "incremental", "lazy"]:
        g = med[med.method == meth]
        sl[meth] = dict(time=slope(g.n, g.time),
                        work=slope(g.n, g.c_entries_touched if meth != "incremental" else g.c_gain_updates))
    lz = med[med.method == "lazy"]
    sl["lazy_pops_per_m"] = (lz.c_heap_pops / lz.m).round(2).tolist()
    sl["lazy_pops_per_k"] = (lz.c_heap_pops / lz.k).round(1).tolist()
    sl["k_slope"] = slope(lz.n, lz.k)
    return "\n".join(rows), sl, med


def fig_scaling(med):
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    for meth in ["naive", "incremental", "lazy"]:
        g = med[med.method == meth]
        work = g.c_entries_touched if meth != "incremental" else g.c_gain_updates
        axes[0].loglog(g.n, g.time, marker=MK[meth], color=C[meth], lw=2, ms=7, label=meth)
        axes[1].loglog(g.n, work, marker=MK[meth], color=C[meth], lw=2, ms=7, label=meth)
    n = np.array(sorted(med.n.unique()), float)
    w0 = med[(med.method == "naive") & (med.n == n[0])].c_entries_touched.iloc[0]
    w1 = med[(med.method == "lazy") & (med.n == n[0])].c_entries_touched.iloc[0]
    axes[1].loglog(n[:5], w0 * (n[:5] / n[0]) ** 2, ls=":", color="#6b6b6b", lw=1.2, label="hệ số góc 2")
    axes[1].loglog(n, w1 * (n / n[0]), ls="--", color="#6b6b6b", lw=1.2, label="hệ số góc 1")
    axes[0].set(xlabel="số tam giác n (m = n/4)", ylabel="thời gian (s)", title="Thời gian, trung vị 3 seed")
    axes[1].set(xlabel="số tam giác n (m = n/4)", ylabel="số phần tử Vis đã đọc / cập nhật", title="Bộ đếm độc lập ngôn ngữ")
    for ax in axes:
        style(ax)
        ax.legend(frameon=False, fontsize=9)
    fig.tight_layout()
    fig.savefig(FIG / "tv2_scaling_loglog.png", dpi=200)
    plt.close(fig)


def fig_ablation(df):
    fig, axes = plt.subplots(1, 3, figsize=(13, 3.8))
    for ax, (exp, lab) in zip(axes, [("tau", "τ"), ("theta", "θ (độ)"), ("V", "|V|")]):
        d = df[df.exp == exp]
        for mesh in ["L", "U"]:
            g = d[d.mesh == mesh].groupby("level")
            lv = np.array(sorted(d.level.unique()))
            for col, ls, lbl in [("k_greedy", "-", "greedy"), ("k_ilp", "--", "ILP")]:
                med = g[col].median().reindex(lv)
                lo, hi = g[col].quantile(.25).reindex(lv), g[col].quantile(.75).reindex(lv)
                ax.plot(lv, med, ls=ls, marker=MK[mesh], color=C[mesh], lw=2, ms=7, label=f"{mesh}, {lbl}")
                ax.fill_between(lv, lo, hi, color=C[mesh], alpha=.12, lw=0)
        ax.set(xlabel=lab, ylabel="số viewpoint chọn", title=f"Ablation {lab}")
        if exp == "V":
            ax.set_xscale("log", base=2)
        style(ax)
    axes[0].legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "tv2_ablation.png", dpi=200)
    plt.close(fig)


def fig_gap(df):
    df = df.copy()
    df["gap"] = (df.k_greedy - df.k_ilp) / df.k_ilp * 100
    df["gap_prune"] = (df.k_prune - df.k_ilp) / df.k_ilp * 100
    groups = list(df.groupby(["mesh", "tau"], sort=False))
    fig, ax = plt.subplots(figsize=(7, 3.8))
    pos = np.arange(len(groups))
    for off, col, colr, lab in [(-0.18, "gap", "#257de0", "greedy"), (0.18, "gap_prune", "#f47230", "greedy + prune")]:
        b = ax.boxplot([g[col] for _, g in groups], positions=pos + off, widths=0.3, patch_artist=True,
                       medianprops=dict(color="#191919"), showfliers=True)
        for p in b["boxes"]:
            p.set(facecolor=colr, alpha=.55, edgecolor=colr)
        ax.plot([], [], color=colr, lw=8, alpha=.55, label=lab)
    ax.set_xticks(pos, [f"{m}, τ={t:g}" for (m, t), _ in groups])
    ax.set(ylabel="gap so với ILP (%)", title="Optimality gap pha 1, 30 seed mỗi nhóm")
    style(ax)
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(FIG / "tv2_gap_box.png", dpi=200)
    plt.close(fig)


def profile_lazy():
    from setcover import SetCoverInstance, greedy_lazy
    from setcover.standin_geometry import facade_disk_instance
    vis, area = facade_disk_instance(128000, 32000, 4.0, np.random.default_rng(0))
    inst = SetCoverInstance(vis, area)
    pr = cProfile.Profile()
    pr.enable()
    greedy_lazy(inst, 1.0)
    pr.disable()
    s = io.StringIO()
    st = pstats.Stats(pr, stream=s)
    total = st.total_tt
    rows = {}
    for (fn, line, name), (cc, nc, tt, ct, callers) in st.stats.items():
        rows[f"{Path(fn).name}:{name}"] = tt
    agg = {"heappop/heappush": sum(v for k, v in rows.items() if "heappop" in k or "heappush" in k),
           "heapify": sum(v for k, v in rows.items() if "heapify" in k),
           "tính lại gain (sum trên một hàng)": sum(v for k, v in rows.items() if k.endswith(":_sum") or ":sum" in k or "reduce" in k),
           "nhân ma trận khởi tạo + chuyển kiểu": sum(v for k, v in rows.items() if "matmul" in k or "_mul" in k or "astype" in k or "_matmul" in k),
           }
    agg["thân vòng lặp greedy_lazy (Python)"] = rows.get("greedy.py:greedy_lazy", 0.0)
    agg["còn lại"] = total - sum(agg.values())
    return total, {k: v / total * 100 for k, v in agg.items()}


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(R))
    R = Path(ap.parse_args().out)
    FIG = R / "figures"
    FIG.mkdir(parents=True, exist_ok=True)
    gap = pd.read_csv(R / "gap.csv")
    abl = pd.read_csv(R / "ablation.csv")
    sca = pd.read_csv(R / "scaling.csv")
    for table in (gap, abl):
        if not table.ilp_status.eq("optimal").all() or table.lp.isna().any():
            raise ValueError("Cannot label interrupted solves as OPT or LP bounds. Check the raw CSV.")
    t_gap, st = gap_table(gap)
    t_abl = ablation_tables(abl)
    t_sca, sl, med = scaling_table(sca)
    fig_scaling(med)
    fig_ablation(abl)
    fig_gap(gap)
    total, prof = profile_lazy()
    with open(R / "tables_tv2.md", "w") as f:
        f.write("## Gap\n\n" + t_gap + "\n\n" + st.to_markdown(index=False) + "\n\n")
        for k, v in t_abl.items():
            f.write(f"## Ablation {k}\n\n{v}\n\n")
        f.write("## Scaling\n\n" + t_sca + "\n\n" + repr(sl) + "\n\n")
        f.write(f"## Profile lazy (n=128000), total {total:.3f}s\n\n" + "\n".join(f"- {k}: {v:.1f}%" for k, v in prof.items()) + "\n")
    print(open(R / "tables_tv2.md").read())
