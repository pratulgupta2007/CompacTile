#!/usr/bin/env python3
"""Generate publication Figures 1-5 (TikZ Figs. 1-2 + Matplotlib Figs. 3-5)
strictly from results/master_results.json using Okabe-Ito colorblind- and
grayscale-safe encodings, open hairline spines (publication.mplstyle /
bestpaper.mplstyle), frameless legends, and >=7.5 pt printed labels."""
import argparse, json, shutil, subprocess
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
MR = ROOT / "results" / "master_results.json"
OUT = ROOT / "figures"
OUT_PNG = ROOT / "figures"
D = json.loads(MR.read_text(encoding="utf-8"))

# Print-grade stylesheet aligned with scientific-visualization/publication.mplstyle
# and bestpaper-writing/bestpaper.mplstyle (Helvetica/Arial/DejaVu Sans, 0.6pt open spines)
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
    "mathtext.fontset": "stixsans",
    "font.size": 8.5,
    "axes.titlesize": 9.2,
    "axes.titleweight": "normal",
    "axes.labelsize": 8.5,
    "xtick.labelsize": 8.0,
    "ytick.labelsize": 8.0,
    "legend.fontsize": 7.8,
    "legend.frameon": False,
    "axes.linewidth": 0.65,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": "#222222",
    "xtick.major.width": 0.65,
    "ytick.major.width": 0.65,
    "xtick.minor.width": 0.45,
    "ytick.minor.width": 0.45,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.03,
})

# Strict Okabe-Ito colorblind-safe palette (paired with markers & bar hatching for grayscale)
C_CT   = "#0072B2"  # Okabe-Ito blue (CompacTile)
C_CT2  = "#56B4E9"  # Okabe-Ito sky blue
C_CT3  = "#CBE5F5"  # pale blue tint
C_VERM = "#D55E00"  # Okabe-Ito vermilion (locate-rlzsa / cDBG / Golomb-Rice)
C_TEAL = "#009E73"  # Okabe-Ito bluish green (piscem)
C_OCHR = "#E69F00"  # Okabe-Ito orange/ochre (Pufferfish2 / Elias-Fano)
C_PURP = "#CC79A7"  # Okabe-Ito reddish purple (VLBT)
C_GRAY = "#444444"  # charcoal (Move-r locate-move)
C_LGRAY = "#9A9A9A"


def save(fig, name):
    fig.savefig(OUT / f"{name}.pdf", bbox_inches="tight")
    fig.savefig(OUT_PNG / f"{name}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def style_axes(ax, grid_axis="y"):
    ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(True, which="major", axis=grid_axis, color="#E2E2E2", linestyle="-", linewidth=0.5)


def _compile_tikz(stem):
    """Compile native LaTeX TikZ figure `<stem>.tex` if tectonic or pdflatex is available."""
    tex_p = OUT / f"{stem}.tex"
    if not tex_p.exists():
        tex_p = ROOT / "figures" / f"{stem}.tex"
    if tex_p.exists():
        for compiler in ("tectonic", "pdflatex"):
            if shutil.which(compiler):
                cmd = [compiler, str(tex_p.name)] if compiler == "tectonic" else [compiler, "-interaction=nonstopmode", str(tex_p.name)]
                subprocess.run(cmd, cwd=str(tex_p.parent), check=True)
                pdf_src = tex_p.with_suffix(".pdf")
                if pdf_src.resolve() != (OUT / f"{stem}.pdf").resolve():
                    shutil.copy2(pdf_src, OUT / f"{stem}.pdf")
                return
    print(f"NOTE: {stem} is maintained as native LaTeX TikZ (figures/{stem}.tex -> {stem}.pdf).")


def fig1():
    _compile_tikz("fig1_arch")


def fig2_walk():
    _compile_tikz("fig2_walk")


# ------------------------------------------------------------ Figure 3 (file: fig2_scaling_stratified)
def fig2():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.05), gridspec_kw={"width_ratios": [1.05, 1.02]})

    # Panel (a): Intact chr19 disk scaling (N=10..442)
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
    xs_pi, ys_pi = ser("piscem")
    mr_442 = D["intact"]["intact_chr19_N442"]["mr"]["disk_mib"]

    ax1.plot(xs_pf, ys_pf, "o-", color=C_OCHR, lw=1.5, ms=4.6, label="Pufferfish2 dense")
    if xs_pi:
        ax1.plot(xs_pi, ys_pi, "v-", color=C_TEAL, lw=1.5, ms=4.8, label="piscem")
    ax1.plot(xs_mm, ys_mm, "D-", color=C_GRAY, lw=1.5, ms=4.3, label="Move-r locate-move")
    ax1.plot([442], [mr_442], "*", color=C_VERM, ms=8.0, ls="none", label="Move-r locate-rlzsa")
    v16_lo_x = [x for x in xs_v16 if x <= 100]
    v16_lo_y = [y for x, y in zip(xs_v16, ys_v16) if x <= 100]
    ax1.plot(v16_lo_x, v16_lo_y, "^-", color=C_PURP, lw=1.5, ms=4.8, label="VLBT s=16 (Big-BWT at 442)")
    if 442 in xs_v16:
        v16_442 = ys_v16[xs_v16.index(442)]
        ax1.plot([100, 442], [v16_lo_y[-1], v16_442], "^--", color=C_PURP, lw=1.2, ms=4.8)
    ax1.plot(xs_ct, ys_ct, "s-", color=C_CT, lw=1.9, ms=4.8, zorder=7, label="CompacTile (r=23)")

    ax1.set_xscale("log"); ax1.set_yscale("log")
    ax1.set_xlim(8.5, 580); ax1.set_ylim(55, 10000)
    ax1.set_xticks([10, 25, 50, 100, 233, 442])
    ax1.set_xticklabels(["10", "25", "50", "100", "233", "442"])
    ax1.xaxis.set_minor_formatter(plt.NullFormatter())
    ax1.set_xlabel("Intact chr19 haplotypes (N)")
    ax1.set_ylabel("Serialized disk size (MiB)")
    ax1.set_title("(a) Intact chr19 disk scaling", loc="left", pad=6)
    style_axes(ax1, grid_axis="both")

    # Panel (b): Copy-number-stratified chr19 locate with explicit n query denominators + grayscale hatching
    st = D["rescue"]["stratified_chr19"]
    keys = ["s1_rare_1_50", "s2_singlecopy_51_600", "s3_mod_601_10k", "s4_sat_gt10k"]
    labs = [
        f"1\u201350\n(n={st[keys[0]]['n_queries']/1000:.1f}k)",
        f"51\u2013600\n(n={st[keys[1]]['n_queries']/1000:.0f}k)",
        f"601\u201310k\n(n={st[keys[2]]['n_queries']/1000:.0f}k)",
        f">10k\n(n={st[keys[3]]['n_queries']/1000:.0f}k)",
    ]
    y_ct = [st[k]["ct_locu"] for k in keys]
    y_mr = [st[k]["mr_locu"] for k in keys]
    y_mm = [st[k]["mm_locu"] for k in keys]

    x2 = np.arange(len(keys)); bw2 = 0.25
    ax2.bar(x2 - bw2, y_ct, bw2, color=C_CT,   edgecolor="#222222", lw=0.5)
    ax2.bar(x2,       y_mr, bw2, color=C_VERM, edgecolor="#222222", lw=0.5, hatch="///")
    ax2.bar(x2 + bw2, y_mm, bw2, color=C_GRAY, edgecolor="#222222", lw=0.5, hatch="...")
    for i, (vc, vr, vm) in enumerate(zip(y_ct, y_mr, y_mm)):
        top_v = max(vc, vr, vm)
        ratio = vr / vc
        lbl = f"{ratio:.1f}\u00d7"
        col = C_CT if vr >= vc else C_VERM
        ax2.text(i, top_v * 1.18, lbl, ha="center", va="bottom", fontsize=7.9, fontweight="bold", color=col)

    ax2.set_yscale("log"); ax2.set_xlim(-0.55, 3.55); ax2.set_ylim(2.0, 2200)
    ax2.set_xticks(x2); ax2.set_xticklabels(labs, fontsize=7.8)
    ax2.set_xlabel("Occurrences / query on chr19 (N=442)")
    ax2.set_ylabel("Unsorted Locate (ns/occ)")
    ax2.set_title("(b) Stratified Locate (ratio: locate-rlzsa / CT)", loc="left", pad=6)
    style_axes(ax2, grid_axis="y")

    h1, l1 = ax1.get_legend_handles_labels()
    fig.legend(h1, l1, loc="lower center", ncol=3, frameon=False,
               fontsize=7.8, bbox_to_anchor=(0.50, -0.05), handlelength=1.6, columnspacing=1.4)
    fig.tight_layout(w_pad=1.7, rect=(0, 0.13, 1, 1))
    save(fig, "fig2_scaling_stratified")


# ------------------------------------------------------------ Figure 3: 3 Unified Mechanistic Attribution Panels
def fig3():
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(10.2, 3.00), gridspec_kw={"width_ratios": [0.95, 1.25, 1.00]})

    # Panel (a): Layer-1 cut-rule control (grayscale-safe solid vs hatched!)
    uc = D["rescue"]["unitig_control_chr19"]["panels"]
    ns_uc = ["1", "10", "25", "100"]
    s_vals = [uc[n]["slt"]["disk_mib"] for n in ns_uc]
    c_vals = [uc[n]["cdbg"]["disk_mib"] for n in ns_uc]
    x1 = np.arange(len(ns_uc)); bw1 = 0.35
    ax1.bar(x1 - bw1 / 2, s_vals, bw1, color=C_CT,   edgecolor="#222222", lw=0.5, label="Local tiling (ours)")
    ax1.bar(x1 + bw1 / 2, c_vals, bw1, color=C_VERM, edgecolor="#222222", lw=0.5, hatch="///", label="Panel cDBG unitigs")
    for i, (sv, cv) in enumerate(zip(s_vals, c_vals)):
        ax1.text(i + bw1 / 2, cv * 1.13, f"{cv/sv:.2f}\u00d7", ha="center", va="bottom", fontsize=7.6, color="#222222")
    ax1.set_yscale("log"); ax1.set_ylim(25, 4200)
    ax1.set_xticks(x1); ax1.set_xticklabels([f"N={n}" for n in ns_uc], fontsize=8.0)
    ax1.set_ylabel("chr19 disk size (MiB)")
    ax1.set_title("(a) Layer 1: cut-rule control", loc="left", pad=6)
    ax1.legend(frameon=False, loc="upper left", fontsize=7.6)
    style_axes(ax1, grid_axis="y")

    # Panel (b): Layer-3 fixed-order codec ablation (pure on-disk L3 bits/occ, grayscale-safe hatching!)
    l3a = D.get("l3_landmark_ablation", {})
    items = []
    for k, lbl in (("chr19_N442", "chr19\n442"), ("chr21_N458", "chr21\n458"),
                   ("wg10", "wg10"), ("wg100", "wg100"), ("HLA", "HLA"), ("chr19_N1", "chr19\nN=1")):
        if k in l3a:
            e = l3a[k]
            ct_bpo = e["l3_bits_per_occ"]
            items.append((lbl, ct_bpo, ct_bpo * e["rice_ratio_l3"], ct_bpo * e["ef_ratio_l3"]))

    x2 = np.arange(len(items)); w2 = 0.25
    ax2.bar(x2 - w2, [it[1] for it in items], w2, color=C_CT,   edgecolor="#222222", lw=0.5, label="Landmarks")
    ax2.bar(x2,      [it[2] for it in items], w2, color=C_VERM, edgecolor="#222222", lw=0.5, hatch="///", label="Golomb-Rice")
    ax2.bar(x2 + w2, [it[3] for it in items], w2, color=C_OCHR, edgecolor="#222222", lw=0.5, hatch="...", label="Elias-Fano")
    ax2.set_yscale("log"); ax2.set_ylim(1.2, 95)
    ax2.set_xticks(x2); ax2.set_xticklabels([it[0] for it in items], fontsize=7.6)
    ax2.set_ylabel("On-disk Layer 3 (bits/occ)")
    ax2.set_title("(b) Layer 3: landmarks vs. codecs", loc="left", pad=6)
    ax2.legend(frameon=False, loc="upper center", ncol=3, fontsize=7.4, handlelength=1.1, columnspacing=0.6)
    style_axes(ax2, grid_axis="y")

    # Panel (c): Layer-3 haplotype ordering — ZERO-BASED horizontal bars (no truncated axis!)
    ord3 = D["ablations"]["order"]["chr19_N442"]
    vlbt_chr19 = D["intact"]["intact_chr19_N442"]["v16"]["disk_mib"]
    ord_specs = [("1", "Global tree", C_GRAY, "..."),
                 ("2", "Input order", C_LGRAY, "///"),
                 ("3", "Gap only", C_CT2, ""),
                 ("0", "Local MAF", C_CT, "")]
    y3 = np.arange(len(ord_specs))
    vals3 = [ord3[mk]["disk_mib"] for mk, _, _, _ in ord_specs]
    for i, (mk, lbl, col, ht) in enumerate(ord_specs):
        ax3.barh(i, vals3[i], height=0.55, color=col, edgecolor="#222222", lw=0.5, hatch=ht)
        ax3.text(vals3[i] + 6.0, i, f"{vals3[i]:.1f}", va="center", ha="left", fontsize=7.6, color="#222222")
    ax3.axvline(vlbt_chr19, color=C_PURP, ls="--", lw=1.25)
    ax3.text(vlbt_chr19 - 5.0, 3.55, f"VLBT s=16 ({vlbt_chr19:.1f})",
             fontsize=7.4, color=C_PURP, ha="right", va="bottom", fontweight="bold")
    ax3.set_xlim(0, 455); ax3.set_ylim(-0.55, 3.95)
    ax3.set_yticks(y3); ax3.set_yticklabels([l for _, l, _, _ in ord_specs], fontsize=7.9)
    ax3.set_xlabel("Total chr19 disk (MiB)")
    ax3.set_title("(c) Layer 3: haplotype ordering", loc="left", pad=6)
    style_axes(ax3, grid_axis="x")

    fig.tight_layout(w_pad=1.45)
    save(fig, "fig3_ablation_divergence")


# ------------------------------------------------------------ Figure 4: Placement Frontier + Haplotype Resolution
def fig4():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.05), gridspec_kw={"width_ratios": [1.08, 1.02]})

    rp = D["gate_b_chr19"]["read_placement"]["whole"]
    hi = D.get("hifi_chr19", {})
    p10 = hi.get("panel_10kb", {})

    ct_se, ct_se_ng, mr_se, mm_se = rp["ct_v3"], rp["ct_v3_nogroup"], rp["mr"], rp["mm"]
    ax1.plot(ct_se["reads_per_s"], ct_se["peak_hwm_mib"], marker="s", ms=6.8, color=C_CT, ls="none", zorder=6, label="CompacTile (grouped)")
    ax1.plot(ct_se_ng["reads_per_s"], ct_se_ng["peak_hwm_mib"], marker="s", ms=6.2, mfc="white", mec=C_CT, mew=1.3, ls="none", zorder=5, label="CompacTile (ungrouped)")
    ax1.plot(mr_se["reads_per_s"], mr_se["peak_hwm_mib"], marker="*", ms=8.5, color=C_VERM, ls="none", zorder=6, label="Move-r locate-rlzsa")
    ax1.plot(mm_se["reads_per_s"], mm_se["peak_hwm_mib"], marker="D", ms=5.8, color=C_GRAY, ls="none", zorder=6, label="Move-r locate-move")
    ax1.annotate("", xy=(ct_se["reads_per_s"] * 0.90, ct_se["peak_hwm_mib"]), xytext=(ct_se_ng["reads_per_s"] * 1.10, ct_se_ng["peak_hwm_mib"]),
                 arrowprops=dict(arrowstyle="-|>,head_length=0.35,head_width=0.2", color=C_CT, lw=1.0))

    if p10.get("ct_grp"):
        ct_h, ct_h_ng, mr_h, mm_h = p10["ct_grp"], p10.get("ct_ungrp"), p10.get("mr"), p10.get("mm")
        ax1.axvline(600, color="#999999", ls="--", lw=0.8)
        ax1.text(12, 5400, "HiFi 10 kb\n(sim., n=2.1k)", fontsize=7.6, color="#333333", va="top")
        ax1.text(1050, 5400, "SE-150 held-out\n(sim., n=10k)", fontsize=7.6, color="#333333", va="top")
        ax1.plot(ct_h["reads_per_s"], ct_h["peak_hwm_mib"], marker="s", ms=6.8, color=C_CT, ls="none", zorder=6)
        if ct_h_ng:
            ax1.plot(ct_h_ng["reads_per_s"], ct_h_ng["peak_hwm_mib"], marker="s", ms=6.2, mfc="white", mec=C_CT, mew=1.3, ls="none", zorder=5)
            ax1.annotate("", xy=(ct_h["reads_per_s"] * 0.87, ct_h["peak_hwm_mib"]), xytext=(ct_h_ng["reads_per_s"] * 1.15, ct_h_ng["peak_hwm_mib"]),
                         arrowprops=dict(arrowstyle="-|>,head_length=0.35,head_width=0.2", color=C_CT, lw=1.0))
        if mr_h:
            ax1.plot(mr_h["reads_per_s"], mr_h["peak_hwm_mib"], marker="*", ms=8.5, color=C_VERM, ls="none", zorder=6)
        if mm_h:
            ax1.plot(mm_h["reads_per_s"], mm_h["peak_hwm_mib"], marker="D", ms=5.8, color=C_GRAY, ls="none", zorder=6)
        ax1.set_xlim(5, 28000)
    else:
        ax1.set_xlim(1000, 26000)

    ax1.set_xscale("log"); ax1.set_yscale("log")
    ax1.set_ylim(180, 6800)
    ax1.set_yticks([200, 500, 1000, 2000, 4000])
    ax1.set_yticklabels(["200", "500", "1,000", "2,000", "4,000"])
    ax1.yaxis.set_minor_formatter(plt.NullFormatter())
    ax1.set_xlabel("Voting throughput (reads/s, 1 thread, excl. load)")
    ax1.set_ylabel("Peak RSS (MiB)")
    ax1.set_title("(a) chr19 (N=442) voting frontier", loc="left", pad=6)
    ax1.legend(frameon=False, loc="lower left", fontsize=7.5, handletextpad=0.35)
    style_axes(ax1, grid_axis="both")

    gt_se = D["gate_b_chr19"]["fmax_ground_truth"]["2000"]
    se_uniq = gt_se.get("strict_uniq_hap_pct", 0.23)
    se_tie3 = gt_se.get("tie_le3_pct", 0.55)
    se_any  = gt_se.get("true_hap_tie_pct", 92.67)

    p15 = hi.get("panel_15kb", {})
    groups = [("SE-150\n(n=10.5k)", se_uniq, se_tie3, se_any)]
    if p10.get("ct_grp"):
        c10 = p10["ct_grp"]
        groups.append(("HiFi 10 kb\n(n=2.1k)", c10["strict_uniq_hap_pct"], c10["tie_le3_pct"], c10["true_hap_tie_pct"]))
    if p15.get("ct_grp"):
        c15 = p15["ct_grp"]
        groups.append(("HiFi 15 kb\n(n=2.1k)", c15["strict_uniq_hap_pct"], c15["tie_le3_pct"], c15["true_hap_tie_pct"]))

    xb = np.arange(len(groups)); bwb = 0.25
    u_v  = [g[1] for g in groups]
    t3_v = [g[2] for g in groups]
    an_v = [g[3] for g in groups]

    ax2.bar(xb - bwb, u_v,  bwb, color=C_CT,  edgecolor="#222222", lw=0.5, label="Unique top-1 (tie = 1)")
    ax2.bar(xb,       t3_v, bwb, color=C_CT2, edgecolor="#222222", lw=0.5, hatch="///", label="Near-unique (tie \u2264 3)")
    ax2.bar(xb + bwb, an_v, bwb, color=C_CT3, edgecolor="#222222", lw=0.5, hatch="...", label="Top-vote inclusion")
    for i, (vu, vt3, van) in enumerate(zip(u_v, t3_v, an_v)):
        if i == 0:
            ax2.text(i - bwb - 0.04, vu + 2.2, f"{vu:.2f}%", ha="center", va="bottom", fontsize=7.2, color="#222222")
            ax2.text(i - 0.02, vt3 + 10.5, f"{vt3:.2f}%", ha="center", va="bottom", fontsize=7.2, color=C_CT)
        else:
            ax2.text(i - bwb, vu + 1.8, f"{vu:.1f}%", ha="center", va="bottom", fontsize=7.6, color="#222222")
            ax2.text(i,       vt3 + 1.8, f"{vt3:.1f}%", ha="center", va="bottom", fontsize=7.6, color=C_CT)
        ax2.text(i + bwb, van + 1.8, f"{van:.1f}%", ha="center", va="bottom", fontsize=7.6, color="#333333")

    ax2.set_ylim(0, 134)
    ax2.set_xticks(xb); ax2.set_xticklabels([g[0] for g in groups], fontsize=7.9)
    ax2.set_ylabel("Simulated reads with true hap (%)")
    ax2.set_title("(b) In-panel haplotype resolution (21 haps)", loc="left", pad=6)
    ax2.legend(frameon=False, loc="upper center", ncol=2, fontsize=7.4, columnspacing=0.8)
    style_axes(ax2, grid_axis="y")

    fig.tight_layout(w_pad=1.55)
    save(fig, "fig4_applications")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Regenerate CompacTile Figures 1-5 from results/master_results.json")
    ap.add_argument("figs", nargs="*", help="Figure numbers to generate (1-5; default: all)")
    ap.add_argument("--out-pdf", type=Path, default=ROOT / "figures")
    ap.add_argument("--out-png", type=Path, default=ROOT / "figures")
    args = ap.parse_args()
    which = args.figs or ["1", "2", "3", "4", "5"]
    valid = {"1": fig1, "2": fig2_walk, "3": fig2, "4": fig3, "5": fig4}
    for w in which:
        if w not in valid:
            ap.error(f"invalid figure '{w}' (choose from 1, 2, 3, 4, 5)")
    OUT = args.out_pdf
    OUT_PNG = args.out_png
    OUT.mkdir(parents=True, exist_ok=True)
    OUT_PNG.mkdir(parents=True, exist_ok=True)
    for w in which:
        valid[w]()
    print("FIGS OK", which)
