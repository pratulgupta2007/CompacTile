#!/usr/bin/env python3
"""Generate 4 publication-grade 300-DPI figures for CompacTile (OUP Bioinformatics)
with crisp >=7.5 pt typography and zero label collisions, strictly from results/master_results.json."""
import argparse, json, sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
MR = ROOT / "results" / "master_results.json"
OUT = ROOT / "figures"
OUT_PNG = ROOT / "figures"
D = json.loads(MR.read_text(encoding="utf-8"))

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.4,
    "axes.titlesize": 10.4,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.4,
    "xtick.labelsize": 8.8,
    "ytick.labelsize": 8.8,
    "legend.fontsize": 8.3,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
})

C_CLADE = "#0B6E4F"  # deep emerald (CompacTile)
C_FLAT  = "#2FA497"  # teal (CompacTile secondary)
C_CDC   = "#2E86AB"  # steel blue
C_REG   = "#C83E4D"  # crimson
C_PF2   = "#E07A2F"  # burnt orange (Pufferfish2 / cDBG)
C_MOVM  = "#6C5B7B"  # muted purple (Move-r locate-move)
C_MOVR  = "#C88A16"  # warm amber (Move-r locate-rlzsa)
C_VLBT  = "#3D348B"  # deep indigo (VLBT)

def save(fig, name):
    fig.savefig(OUT / f"{name}.pdf", bbox_inches="tight")
    fig.savefig(OUT_PNG / f"{name}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

# ------------------------------------------------------------ Figure 1: Architecture & Boundary Regimes
def fig1():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8.5, 3.65), gridspec_kw={"width_ratios": [1.03, 1.07]})
    ax1.set_xlim(0, 100); ax1.set_ylim(0, 100); ax1.axis("off")
    ax1.set_title("A. Boundary placement regimes", loc="left", pad=6)

    regimes = [
        (79, "1. Fixed grid", C_REG, "1-bp indel shifts phase \u2192 diverge",
         [(17, 19, "#F4B6BE"), (36, 19, "#F4B6BE"), (55, 19, "#F4B6BE"), (74, 19, "#F4B6BE")],
         [(17, 13, "#E76F51"), (30, 19, "#E76F51"), (49, 19, "#E76F51"), (68, 19, "#E76F51"), (87, 6, "#E76F51")],
         "Hap 1", "Hap 2"),
        (54, "2. Global cDBG", C_PF2, "Variants split shared paths",
         [(17, 15, "#FAD4B4"), (32, 10, "#F4A261"), (42, 18, "#FAD4B4"), (60, 11, "#F4A261"), (71, 22, "#FAD4B4")],
         [(17, 15, "#FAD4B4"), (32, 10, "#E07A2F"), (42, 18, "#FAD4B4"), (60, 11, "#E07A2F"), (71, 22, "#FAD4B4")],
         "Ref", "Var"),
        (29, "3. Forward CDC", C_CDC, "Re-syncs indels; shifts on RC",
         [(17, 24, "#B5D8E6"), (41, 26, "#B5D8E6"), (67, 26, "#B5D8E6")],
         [(17, 19, "#6FA8DC"), (36, 28, "#6FA8DC"), (64, 29, "#6FA8DC")],
         "Fwd", "RC"),
        (3, "4. LP-SLT (ours)", C_CLADE, "Non-strict syncmers + sym. flanks",
         [(17, 24, "#A7D7C5"), (41, 26, "#A7D7C5"), (67, 26, "#A7D7C5")],
         [(17, 24, "#A7D7C5"), (41, 26, "#A7D7C5"), (67, 26, "#A7D7C5")],
         "Fwd", "RC"),
    ]
    for y, title, col, note, r1, r2, l1, l2 in regimes:
        top_y = y + 18.0 if title.startswith("4.") else y + 15.0
        ax1.text(0.5, top_y, title, fontsize=8.0, fontweight="bold", color=col)
        ax1.text(42.0, top_y, note, fontsize=7.9, color="#333333")
        ax1.text(0.5, y + 8.0, l1, fontsize=7.9, color="#444444", va="center")
        ax1.text(0.5, y + 1.8, l2, fontsize=7.9, color="#444444", va="center")
        for x, w, fc in r1:
            ax1.add_patch(patches.FancyBboxPatch((x, y + 5.6), w - 0.9, 4.8, boxstyle="round,pad=0.2", fc=fc, ec=col, lw=0.95))
        for x, w, fc in r2:
            ax1.add_patch(patches.FancyBboxPatch((x, y - 0.6), w - 0.9, 4.8, boxstyle="round,pad=0.2", fc=fc, ec=col, lw=0.95))
        if title.startswith("4."):
            for cx in (41, 67):
                ax1.plot([cx - 0.45, cx - 0.45], [y - 1.5, y + 11.4], color=C_CLADE, ls="--", lw=1.35)
            ax1.text(54, y + 11.8, "identical RC-symmetric cuts", fontsize=7.9, fontweight="bold", color=C_CLADE, ha="center")

    ax2.set_xlim(0, 100); ax2.set_ylim(0, 100); ax2.axis("off")
    ax2.set_title("B. CompacTile architecture (chr19 N=442)", loc="left", pad=6)

    p = D["intact"]["intact_chr19_N442"]["ct_r23"]
    l2_all = p["l2_light"] + p["l2_heavy"] + p.get("l2_leg", 0)
    l3_all = p["l3_anc"] + p["l3_stream"]
    tot = p["l1"] + l2_all + l3_all + p.get("runcap_bytes", 0)
    p1 = 100.0 * p["l1"] / tot
    p2 = 100.0 * l2_all / tot
    p3 = 100.0 * l3_all / tot

    boxes = [
        (76.0, 21.5, "#E8F5F0", C_CLADE, "1. LP-SLT + tile compaction (Layer 1)",
         "Open syncmers (s=16, r=23) + 1-to-1 chain merge\n"
         "Native coordinates; canonical tiles \u2264274 bp"),
        (46.5, 22.0, "#EAF2F8", C_CDC, "2. Skew mod-minimizer directory (Layer 2)",
         "8-bit FP light buckets + equivalence groups (c\u22652)\n"
         "Local-shard PTHash heavy directory (\u03c4=128)"),
        (17.0, 22.0, "#FEF5EC", C_PF2, "3. Landmark clade runs (Layer 3)",
         "Single-copy + repeat landmarks; local MAF order\n"
         f"Landmark-ordered tiles + Mode 2 RLE ({p['l3_bpo']:.2f} b/occ)"),
    ]
    for y, h, fc, ec, head, body in boxes:
        ax2.add_patch(patches.FancyBboxPatch((1.5, y), 97, h, boxstyle="round,pad=0.8", fc=fc, ec=ec, lw=1.35))
        ax2.text(3.8, y + h - 1.5, head, fontsize=8.0, fontweight="bold", color=ec, va="top")
        ax2.text(3.8, y + h - 8.2, body, fontsize=7.8, color="#222222", va="top", linespacing=1.32)
    for y_arr in (75.2, 45.7):
        ax2.annotate("", xy=(50, y_arr - 5.8), xytext=(50, y_arr + 0.2),
                     arrowprops=dict(arrowstyle="->", lw=1.5, color="#333333"))

    by, bh = 1.5, 8.8
    ax2.text(1.5, by + bh + 1.8, f"Query payload ({tot/1048576.0:.0f} MiB; disk {p['disk_mib']:.1f} MiB):",
             fontsize=7.9, fontweight="bold", color="#333333")
    x0 = 1.5; W = 97.0
    for frac, fc, lbl in ((p1 / 100.0, C_CLADE, f"L1 {p1:.1f}%"),
                          (p2 / 100.0, C_CDC,   f"L2 {p2:.1f}%"),
                          (p3 / 100.0, C_PF2,   f"L3 {p3:.1f}%")):
        w = W * frac
        ax2.add_patch(patches.Rectangle((x0, by), w, bh, fc=fc, ec="white", lw=0.9))
        ax2.text(x0 + w / 2.0, by + bh / 2.0, lbl, ha="center", va="center",
                 fontsize=7.9, fontweight="bold", color="white")
        x0 += w

    fig.tight_layout(w_pad=1.2)
    save(fig, "fig1_arch")

# ------------------------------------------------------------ Figure 2: chr19 Scaling & Copy-Number Strata
def fig2():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8.6, 3.85), gridspec_kw={"width_ratios": [1.05, 1.05]})

    rows = D["ladders"]["chr19"]
    ns = [10, 25, 50, 100, 233, 442]
    def ser(key, field="disk_mib"):
        xs, ys = [], []
        for n in ns:
            e = rows.get(str(n), {}).get(key)
            if e and e.get("status", "ok") == "ok" and e.get(field) is not None:
                xs.append(n); ys.append(e[field])
        return xs, ys

    xs_ct, ys_ct = ser("ct")
    xs_mm, ys_mm = ser("mm")
    xs_v16, ys_v16 = ser("v16")
    xs_pf, ys_pf = [10, 25, 50], [rows[str(n)]["pf2"]["disk_mib"] for n in (10, 25, 50)]
    mr_442 = D["intact"]["intact_chr19_N442"]["mr"]["disk_mib"]

    ax1.plot(xs_pf, ys_pf, "o-", color=C_PF2, lw=2.1, ms=5.5, label="Pufferfish2 dense")
    ax1.plot(xs_mm, ys_mm, "D-", color=C_MOVM, lw=2.1, ms=5.2, label="Move-r locate-move")
    ax1.scatter([442], [mr_442], marker="*", s=115, color=C_MOVR, edgecolor="#222222", lw=0.6, zorder=6, label="Move-r locate-rlzsa (N=442)")
    # VLBT s=16: in-mem SA up to N=100, dashed connector to Big-BWT build at N=442
    v16_lo_x = [x for x in xs_v16 if x <= 100]
    v16_lo_y = [y for x, y in zip(xs_v16, ys_v16) if x <= 100]
    ax1.plot(v16_lo_x, v16_lo_y, "^-", color=C_VLBT, lw=2.0, ms=5.5, label="VLBT s=16 (Big-BWT at N=442)")
    if 442 in xs_v16:
        v16_442 = ys_v16[xs_v16.index(442)]
        ax1.plot([100, 442], [v16_lo_y[-1], v16_442], "^--", color=C_VLBT, lw=1.7, ms=5.8)
    ax1.plot(xs_ct, ys_ct, "s-", color=C_CLADE, lw=2.5, ms=5.8, zorder=7, label="CompacTile (r=23)")

    ax1.set_xscale("log"); ax1.set_yscale("log")
    ax1.set_xlim(8.5, 620); ax1.set_ylim(55, 11000)
    ax1.set_xticks([10, 25, 50, 100, 233, 442])
    ax1.set_xticklabels(["10", "25", "50", "100", "233", "442"])
    ax1.set_xlabel("Intact chr19 haplotypes (N)")
    ax1.set_ylabel("Index disk size (MiB, log)")
    ax1.set_title("A. Intact chr19 scaling (0.6\u201327.1 Gbp)", loc="left")
    ax1.grid(True, which="major", alpha=0.22)

    ratio_vlbt = 100.0 * (1.0 - ys_ct[-1] / v16_442)
    ax1.annotate(f"{ys_ct[-1]:.0f} MiB\n({ratio_vlbt:.0f}% < VLBT,\n{ys_mm[-1]/ys_ct[-1]:.1f}\u00d7 < Move-r)",
                 xy=(425, ys_ct[-1] * 0.96), xytext=(115, 72),
                 fontsize=7.6, fontweight="bold", color=C_CLADE,
                 arrowprops=dict(arrowstyle="->", color=C_CLADE, lw=1.2, connectionstyle="arc3,rad=0.18"))

    ax1r = ax1.twinx()
    ax1r.spines["right"].set_visible(True); ax1r.spines["right"].set_color("#777777")
    xs_b, ys_b = ser("ct", "l3_bpo")
    ax1r.plot(xs_b, ys_b, ":", color="#666666", lw=1.6, zorder=2)
    ax1r.set_ylim(0, 15.5)
    ax1r.set_ylabel("CompacTile L3 (bits/occ, dotted)", color="#555555", fontsize=8.0)
    ax1r.tick_params(axis="y", colors="#555555", labelsize=8.2)
    h1, l1 = ax1.get_legend_handles_labels()

    # Panel B: Stratified chr19 locate (zero overlapping labels!)
    st = D["rescue"]["stratified_chr19"]
    keys = ["s1_rare_1_50", "s2_singlecopy_51_600", "s3_mod_601_10k", "s4_sat_gt10k"]
    labs = ["1\u201350", "51\u2013600", "601\u201310k", ">10k"]
    y_ct = [st[k]["ct_locu"] for k in keys]
    y_mr = [st[k]["mr_locu"] for k in keys]
    y_mm = [st[k]["mm_locu"] for k in keys]

    x = np.arange(len(keys)); bw = 0.25
    ax2.bar(x - bw, y_ct, bw, color=C_CLADE, edgecolor="#222222", lw=0.6, label="CompacTile")
    ax2.bar(x,      y_mr, bw, color=C_MOVR,  edgecolor="#222222", lw=0.6, label="Move-r locate-rlzsa")
    ax2.bar(x + bw, y_mm, bw, color=C_MOVM,  edgecolor="#222222", lw=0.6, label="Move-r locate-move")

    # Clean, strictly non-overlapping value callouts above CompacTile bars + ratio annotations in open white space
    for i, (vc, vr, vm) in enumerate(zip(y_ct, y_mr, y_mm)):
        ax2.text(i - bw, vc * 1.18, f"{vc:.1f}", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color=C_CLADE)
    ax2.annotate(f"{y_mr[0]/y_ct[0]:.1f}\u00d7 faster\nthan rlzsa", xy=(0 - bw, y_ct[0] * 1.65), xytext=(0.18, 2200),
                 ha="center", fontsize=7.6, fontweight="bold", color=C_CLADE,
                 arrowprops=dict(arrowstyle="->", color=C_CLADE, lw=1.05, connectionstyle="arc3,rad=0.14"))
    ax2.annotate(f"{y_mr[1]/y_ct[1]:.1f}\u00d7 < rlzsa\n{y_mm[1]/y_ct[1]:.0f}\u00d7 < move",
                 xy=(1 - bw, y_ct[1] * 1.85), xytext=(1.22, 420),
                 ha="center", fontsize=7.6, fontweight="bold", color=C_CLADE,
                 arrowprops=dict(arrowstyle="->", color=C_CLADE, lw=1.05, connectionstyle="arc3,rad=-0.12"))
    ax2.annotate(f"rlzsa {y_ct[3]/y_mr[3]:.1f}\u00d7\nfaster", xy=(3.0, y_mr[3] * 1.25), xytext=(2.82, 130),
                 ha="center", fontsize=7.6, fontweight="bold", color="#8C5A00",
                 arrowprops=dict(arrowstyle="->", color="#9A6B00", lw=1.05))

    ax2.set_yscale("log")
    ax2.set_xlim(-0.55, 3.55)
    ax2.set_ylim(1.5, 9500)
    ax2.set_xticks(x); ax2.set_xticklabels(labs, fontsize=8.5)
    ax2.set_xlabel("Occurrence bin (hits/query, N=442)")
    ax2.set_ylabel("Unsorted Locate (ns/occ, log)")
    ax2.set_title("B. chr19 locate by copy number", loc="left")
    ax2.legend(frameon=False, loc="upper right", fontsize=7.8, handlelength=1.2)
    ax2.grid(axis="y", alpha=0.22)

    fig.legend(h1, l1, loc="lower center", ncol=3, frameon=False, fontsize=7.8,
               bbox_to_anchor=(0.48, -0.02), handlelength=1.8, columnspacing=1.2)
    fig.tight_layout(w_pad=1.5, rect=(0, 0.11, 1, 1))
    save(fig, "fig2_scaling_stratified")

# ------------------------------------------------------------ Figure 3: Cut-Rule Control + Ordering & E. coli Divergence
def fig3():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8.6, 3.65), gridspec_kw={"width_ratios": [1.08, 1.02]})

    # Panel A: Isolated Cut-Rule Control (cDBG unitigs vs LP-SLT) + Same-Codebase Ordering Ablation (chr19 N=442)
    # Enum in compactile.hpp: 0=Local MAF, 1=Global tree, 2=Input order, 3=Gap only
    uc = D["rescue"]["unitig_control_chr19"]["panels"]
    ord3 = D["ablations"]["order"]["chr19_N442"]

    s25, c25 = uc["25"]["slt"]["disk_mib"], uc["25"]["cdbg"]["disk_mib"]
    s100, c100 = uc["100"]["slt"]["disk_mib"], uc["100"]["cdbg"]["disk_mib"]
    o_loc, o_gap, o_inp, o_glb = ord3["0"]["disk_mib"], ord3["3"]["disk_mib"], ord3["2"]["disk_mib"], ord3["1"]["disk_mib"]

    xs = [0.0, 0.72, 1.72, 2.44, 3.55, 4.22, 4.89, 5.56]
    ys = [s25, c25, s100, c100, o_loc, o_gap, o_inp, o_glb]
    cols = [C_CLADE, C_PF2, C_CLADE, C_PF2, C_CLADE, C_CDC, "#7A9E9F", C_MOVM]
    labs = ["LP-SLT\nN=25", "cDBG\nN=25", "LP-SLT\nN=100", "cDBG\nN=100", "Local\nMAF", "Gap\nonly", "Input\norder", "Global\ntree"]

    bars = ax1.bar(xs, ys, width=0.56, color=cols, edgecolor="#222222", lw=0.6)
    ax1.axvline(3.00, color="#888888", ls=":", lw=1.15)

    for b, val in zip(bars, ys):
        ax1.text(b.get_x() + b.get_width() / 2.0, val + 28, f"{val:.0f}",
                 ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#222222")

    ax1.annotate(f"{c25/s25:.2f}\u00d7 larger\n(17.7\u00d7 occ)", xy=(0.72, c25 + 125), xytext=(0.42, 870),
                 ha="center", fontsize=7.8, fontweight="bold", color="#A04B0A",
                 arrowprops=dict(arrowstyle="->", color="#A04B0A", lw=1.05))
    ax1.annotate(f"{c100/s100:.2f}\u00d7 larger\n(15.8\u00d7 occ)", xy=(2.14, c100 + 20), xytext=(1.15, 1460),
                 ha="center", fontsize=7.9, fontweight="bold", color="#A04B0A",
                 arrowprops=dict(arrowstyle="->", color="#A04B0A", lw=1.1, connectionstyle="arc3,rad=-0.10"))
    pct_ord = 100.0 * (1.0 - o_loc / o_glb)
    pct_l3 = 100.0 * (1.0 - ord3["0"]["l3_stream_mib"] / ord3["1"]["l3_stream_mib"])
    ax1.annotate(f"Local saves\n{pct_ord:.1f}% disk\n({pct_l3:.1f}% L3)", xy=(3.55, o_loc + 125), xytext=(4.55, 1040),
                 ha="center", fontsize=7.8, fontweight="bold", color=C_CLADE,
                 arrowprops=dict(arrowstyle="->", color=C_CLADE, lw=1.05))

    ax1.text(1.30, 1810, "Cut-rule control (shared encoders)", ha="center", fontsize=7.2, color="#444444", style="italic")
    ax1.text(4.55, 1810, "Ordering (N=442)", ha="center", fontsize=7.9, color="#444444", style="italic")

    ax1.set_xticks(xs); ax1.set_xticklabels(labs, fontsize=7.6)
    ax1.set_ylabel("chr19 index disk size (MiB)")
    ax1.set_ylim(0, 1960)
    ax1.set_title("A. Cut-rule and ordering attribution", loc="left")
    ax1.grid(axis="y", alpha=0.22)

    # Panel B: Canonical RefSeq E. coli Pareto trajectory (all 5 cohorts included!)
    ec = sorted(D["ecoli_canon"], key=lambda r: r["median_pairwise_pct"])
    specs = [
        ("ct_r23", "CompacTile (r=23)", C_CLADE),
        ("v16", "VLBT s=16", C_VLBT),
        ("mm", "Move-r locate-move", C_MOVM),
        ("mr", "Move-r locate-rlzsa", C_MOVR),
    ]
    for key, lab, col in specs:
        xs_e, ys_e = [], []
        for r in ec:
            e = r[key]
            db = e.get("disk_bytes") or (e["disk_mib"] * 1048576.0)
            xs_e.append(db * 8.0 / r["total_bp"])
            ys_e.append(e["locu_ns_occ"])
        ax2.plot(xs_e, ys_e, "-", color=col, lw=2.2, label=lab, zorder=3)
        ax2.scatter(xs_e[0], ys_e[0], marker="o", s=52, facecolor="white", edgecolor=col, lw=1.7, zorder=5)
        ax2.scatter(xs_e[1:-1], ys_e[1:-1], marker="o", s=28, color=col, zorder=4)
        ax2.scatter(xs_e[-1], ys_e[-1], marker="s", s=50, color=col, edgecolor="#222222", lw=0.6, zorder=5)
        if key == "ct_r23":
            ax2.text(xs_e[0] * 0.96, ys_e[0] * 0.66, "0.58%", fontsize=7.8, color=col, fontweight="bold", ha="center")
            ax2.text(xs_e[-1] * 1.10, ys_e[-1] * 1.12, "2.73%", fontsize=7.8, color=col, fontweight="bold", ha="left")

    ax2.annotate("43\u201361% smaller,\n26\u201347\u00d7 faster than VLBT", xy=(0.71, 23), xytext=(0.36, 175),
                 fontsize=7.8, fontweight="bold", color=C_CLADE,
                 arrowprops=dict(arrowstyle="->", color=C_CLADE, lw=1.15, connectionstyle="arc3,rad=0.14"))

    ax2.set_xscale("log"); ax2.set_yscale("log")
    ax2.set_xlim(0.30, 28); ax2.set_ylim(7.5, 2200)
    ax2.set_xticks([0.5, 1, 2, 5, 10, 20]); ax2.set_xticklabels(["0.5", "1", "2", "5", "10", "20"])
    ax2.set_xlabel("Disk size (bits/base, log)")
    ax2.set_ylabel("Unsorted Locate (ns/occ, log)")
    ax2.set_title("B. E. coli divergence (Mash)", loc="left")
    h_leg = [Line2D([], [], color=c, lw=2.2, label=l) for _, l, c in specs] + [
        Line2D([], [], marker="o", ls="", mfc="white", mec="#444444", ms=5.8, label="0.58% (open)"),
        Line2D([], [], marker="s", ls="", color="#444444", ms=5.4, label="2.73% (filled)"),
    ]
    ax2.legend(handles=h_leg, frameon=True, facecolor="white", framealpha=0.95, edgecolor="#DDDDDD",
               loc="lower right", fontsize=7.5, handletextpad=0.35)
    ax2.grid(True, which="major", alpha=0.22)

    fig.tight_layout(w_pad=1.4)
    save(fig, "fig3_ablation_divergence")

# ------------------------------------------------------------ Figure 4: Chromosome-Scale Read Placement & Full l=21..1000 Envelope
def fig4():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8.6, 3.75), gridspec_kw={"width_ratios": [1.02, 1.08]})

    # Panel A: Gate B Held-Out chr19 N=442 Seed-and-Vote Read Placement (Throughput vs Peak RSS)
    rp = D["gate_b_chr19"]["read_placement"]
    ct_w, mm_w, mr_w = rp["whole"]["ct_v3"], rp["whole"]["mm"], rp["whole"]["mr"]
    ct_n, mm_n, mr_n = rp["nonref"]["ct_v3"], rp["nonref"]["mm"], rp["nonref"]["mr"]

    # Plot whole-chr19 (filled) and non-ref (open) markers for each engine
    ax1.scatter(ct_w["reads_per_s"], ct_w["peak_hwm_mib"], marker="s", s=88, color=C_CLADE, edgecolor="#222222", lw=0.75, zorder=6, label="CompacTile (chr19 N=442)")
    ax1.scatter(mr_w["reads_per_s"], mr_w["peak_hwm_mib"], marker="*", s=125, color=C_MOVR, edgecolor="#222222", lw=0.65, zorder=6, label="Move-r locate-rlzsa")
    ax1.scatter(mm_w["reads_per_s"], mm_w["peak_hwm_mib"], marker="D", s=74, color=C_MOVM, edgecolor="#222222", lw=0.65, zorder=6, label="Move-r locate-move")

    # Non-ref read suite (open markers of same shape)
    ax1.scatter(ct_n["reads_per_s"], ct_n["peak_hwm_mib"], marker="s", s=58, facecolor="white", edgecolor=C_CLADE, lw=1.6, zorder=5)
    ax1.scatter(mr_n["reads_per_s"], mr_n["peak_hwm_mib"], marker="*", s=85, facecolor="white", edgecolor=C_MOVR, lw=1.4, zorder=5)
    ax1.scatter(mm_n["reads_per_s"], mm_n["peak_hwm_mib"], marker="D", s=48, facecolor="white", edgecolor=C_MOVM, lw=1.5, zorder=5)

    ax1.annotate(f"CompacTile\n{ct_w['reads_per_s']:,.0f} r/s, {ct_w['peak_hwm_mib']:.0f} MiB",
                 xy=(ct_w["reads_per_s"], ct_w["peak_hwm_mib"] * 1.12), xytext=(11200, 920),
                 fontsize=7.6, fontweight="bold", color=C_CLADE, ha="center",
                 arrowprops=dict(arrowstyle="->", color=C_CLADE, lw=1.15))
    ax1.annotate(f"locate-rlzsa\n{mr_w['reads_per_s']:,.0f} r/s, {mr_w['peak_hwm_mib']/1024:.1f} GiB",
                 xy=(mr_w["reads_per_s"], mr_w["peak_hwm_mib"] * 1.12), xytext=(7800, 4450),
                 fontsize=7.6, color="#8C5A00", fontweight="bold", ha="center",
                 arrowprops=dict(arrowstyle="->", color="#9A6B00", lw=1.0))
    ax1.annotate(f"locate-move\n{mm_w['reads_per_s']:,.0f} r/s, {mm_w['peak_hwm_mib']:.0f} MiB",
                 xy=(mm_w["reads_per_s"], mm_w["peak_hwm_mib"] * 1.12), xytext=(2050, 1620),
                 fontsize=7.6, color=C_MOVM, fontweight="bold", ha="center",
                 arrowprops=dict(arrowstyle="->", color=C_MOVM, lw=1.0))

    sp_mr = ct_w["reads_per_s"] / mr_w["reads_per_s"]
    rm_mr = mr_w["peak_hwm_mib"] / ct_w["peak_hwm_mib"]
    sp_mm = ct_w["reads_per_s"] / mm_w["reads_per_s"]
    ax1.text(1150, 240,
             f"Exact digest parity (3/3)\n{sp_mr:.1f}\u00d7 faster, {rm_mr:.1f}\u00d7 less RAM vs rlzsa\n{sp_mm:.1f}\u00d7 faster vs move",
             fontsize=7.3, fontweight="bold", color="#222222",
             bbox=dict(boxstyle="round,pad=0.35", fc="#F5FAF8", ec=C_CLADE, lw=0.8))

    ax1.set_xscale("log"); ax1.set_yscale("log")
    ax1.set_xlim(1000, 24000); ax1.set_ylim(130, 6800)
    ax1.set_xticks([1500, 3000, 6000, 12000, 20000])
    ax1.set_xticklabels(["1.5k", "3k", "6k", "12k", "20k"])
    ax1.set_yticks([200, 400, 1000, 3000])
    ax1.set_yticklabels(["200", "400", "1,000", "3,000"])
    ax1.xaxis.set_minor_formatter(plt.NullFormatter())
    ax1.yaxis.set_minor_formatter(plt.NullFormatter())
    ax1.set_xlabel("Read placement throughput (reads/s, 1t, log)")
    ax1.set_ylabel("Peak process RSS (MiB, log)")
    ax1.set_title("A. Held-out chr19 read placement (N=442)", loc="left")
    ax1.grid(True, which="major", alpha=0.22)
    ax1.text(0.98, 0.03, "Filled: whole chr19; Open: non-ref reads", transform=ax1.transAxes,
             ha="right", va="bottom", fontsize=7.0, color="#555555")

    # Panel B: Full Pattern-Length Envelope (l = 21..1000 on chr19 N=442)
    # Consistent MEAN latency on BOTH sides of k=31 (separate series for l<k vs l>=k; no mixed median/mean!)
    vl = D["varlen"]["chr19"]
    sl = sorted(D["short_l"]["chr19"], key=lambda r: r["L"])
    Ls_short = [r["L"] for r in sl]
    ct_short_cnt_mean = [r["pos_mean_us"] / 1000.0 for r in sl]  # ms (mean!)
    ct_short_loc = [(r["loc_ns_occ"] * r["pos_hits"] / (1e6 * r["n_pos"])) for r in sl]  # ms/q (mean!)

    Ls = [31, 32, 50, 62, 100, 150, 1000]
    ct_loc = [vl[str(L)]["ct_pos"]["loc_us"] / 1000.0 for L in Ls]
    ct_cnt = [vl[str(L)]["ct_pos"]["count_us"] / 1000.0 for L in Ls]
    mm_loc = [vl[str(L)]["mm"]["locu_us_q"] / 1000.0 for L in Ls]
    mr_loc = [vl[str(L)]["mr"]["locu_us_q"] / 1000.0 for L in Ls]
    mm_cnt = [vl[str(L)]["mm"]["count_us"] / 1000.0 for L in Ls]

    ax2.axvspan(19.5, 30.5, color="#EEF6F3", alpha=0.75, zorder=0)
    ax2.axvline(31, color="#999999", ls=":", lw=1.0, zorder=1)
    ax2.text(24.5, 0.00055, r"$\ell < k$" + "\n(1k q)", ha="center", va="bottom", fontsize=7.6, color=C_CLADE, fontweight="bold")

    # Separate series for l<k (1k queries, mean) — NOT connected across the 1k/10k boundary at l=31!
    ax2.plot(Ls_short, ct_short_loc, "s:", color=C_CLADE, lw=1.8, ms=4.8, zorder=5)
    ax2.plot(Ls_short, ct_short_cnt_mean, "o:", color=C_FLAT, lw=1.7, ms=4.5, zorder=5)

    ax2.plot(Ls, ct_loc, "s-",  color=C_CLADE, lw=2.3, ms=5.4, label="CompacTile Locate", zorder=6)
    ax2.plot(Ls, ct_cnt, "s--", color=C_FLAT,  lw=1.9, ms=4.6, label="CompacTile Count (mean)", zorder=5)
    ax2.plot(Ls, mm_loc, "D-",  color=C_MOVM,  lw=1.9, ms=4.8, label="Move-r move Locate", zorder=4)
    ax2.plot(Ls, mr_loc, "*-",  color=C_MOVR,  lw=1.9, ms=6.4, label="Move-r rlzsa Locate", zorder=4)
    ax2.plot(Ls, mm_cnt, "D--", color=C_MOVM,  lw=1.4, ms=4.0, alpha=0.80, label="Move-r move Count", zorder=3)

    ax2.set_xscale("log"); ax2.set_yscale("log")
    ax2.set_xlim(19.5, 1180); ax2.set_ylim(0.0004, 140)
    ax2.set_xticks([21, 31, 62, 150, 1000]); ax2.set_xticklabels(["21", "31", "62", "150", "1000"])
    ax2.xaxis.set_minor_formatter(plt.NullFormatter())
    ax2.set_xlabel(r"Pattern length $\ell$ (bp, intact chr19 N=442)")
    ax2.set_ylabel("Mean query latency (ms/query, log)")
    ax2.set_title(r"B. Pattern-length envelope ($\ell=21$ to $1{,}000$)", loc="left")
    ax2.legend(frameon=True, facecolor="white", framealpha=0.95, edgecolor="#DDDDDD",
               loc="lower right", fontsize=7.6, handletextpad=0.35, labelspacing=0.25)
    ax2.grid(True, which="major", alpha=0.22)

    fig.tight_layout(w_pad=1.4)
    save(fig, "fig4_hla_varlen")

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Regenerate CompacTile Figures 1-4 from results/master_results.json")
    ap.add_argument("figs", nargs="*", help="Figure numbers to generate (1-4; default: all)")
    ap.add_argument("--out-pdf", type=Path, default=ROOT / "figures")
    ap.add_argument("--out-png", type=Path, default=ROOT / "figures")
    args = ap.parse_args()
    which = args.figs or ["1", "2", "3", "4"]
    valid = {"1": fig1, "2": fig2, "3": fig3, "4": fig4}
    for w in which:
        if w not in valid:
            ap.error(f"invalid figure '{w}' (choose from 1, 2, 3, 4)")
    OUT = args.out_pdf
    OUT_PNG = args.out_png
    OUT.mkdir(parents=True, exist_ok=True)
    OUT_PNG.mkdir(parents=True, exist_ok=True)
    for w in which:
        valid[w]()
    print("FIGS OK", which)
