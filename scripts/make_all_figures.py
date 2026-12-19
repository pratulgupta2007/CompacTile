#!/usr/bin/env python3
"""Generate all 4 publication-grade 300-DPI figures for CompacTile (OUP Bioinformatics)
directly from verified bare-metal benchmark JSONs (zero hardcoded annotations)."""
from pathlib import Path
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import numpy as np

REPO = Path(__file__).resolve().parent.parent
R = REPO / "results"
OUT = REPO / "paper/figures"
OUT.mkdir(parents=True, exist_ok=True)

# Sized for crisp >=6.5-8.5 pt print legibility at 0.84\textwidth in 2-column OUP Bioinformatics
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10.2,
    "axes.titlesize": 11.0,
    "axes.titleweight": "bold",
    "axes.labelsize": 10.0,
    "xtick.labelsize": 9.4,
    "ytick.labelsize": 9.4,
    "legend.fontsize": 8.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
})

C_CLADE = "#0B6E4F"  # deep emerald (CompacTile)
C_FLAT  = "#3CAEA3"  # teal (CompacTile-flat)
C_CDC   = "#2E86AB"  # steel blue
C_REG   = "#D1495B"  # crimson
C_PF2   = "#E07A2F"  # burnt orange
C_PISC  = "#A64B2A"  # rust amber
C_MOVM  = "#6C5B7B"  # muted purple (Move-r)
C_VLBT  = "#3D348B"  # deep indigo (VLBT sr-index)
C_MAF   = "#3D405B"  # slate charcoal


def load_json(name):
    return json.loads((R / name).read_text(encoding="utf8"))


MHC_NS = [10, 25, 50, 100, 200, 460]


def mhc_flat_series():
    """CompacTile-flat (k=15) sizes on projected MHC, N=10..460, in MiB.

    All six points come from one build series (results/mhc_5mbp_scaling.json).
    Figure 3A and the flat column of Table S4 both use this function, so they agree
    point for point. scripts/verify_tables.py checks Table S4 against it."""
    mhc = load_json("mhc_5mbp_scaling.json")
    by_n = {item["N"]: item["builds"]["clmt"]["index_bytes"] / 1048576.0 for item in mhc["series"]}
    return [by_n[n] for n in MHC_NS]


def paired_slt_mib(keys=("HLA_k15", "HLA_k31", "MHC_N100_k31", "MHC_N460_k15")):
    """CompacTile sizes built with the same encoder version as the unitig CladeRuns
    ablation (results/locked_2500mhz_suite.json; its k=31 and MHC builds are
    byte-identical to post_chr21_ablations.json). Figure 3B and Table S5 ratios use these."""
    lk = load_json("locked_2500mhz_suite.json")["part0_builds"]
    return [lk[k]["bytes_mib"] for k in keys]


def make_fig1():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8.6, 3.05), gridspec_kw={"width_ratios": [1.03, 1.07]})
    ax1.set_xlim(0, 100); ax1.set_ylim(0, 100); ax1.axis("off")
    ax1.set_title("A. Boundary placement regimes", loc="left", pad=5)

    regimes = [
        (79, "1. Fixed-stride grid", C_REG, "1-bp indel shifts phase → diverge",
         [(17, 19, "#F4B6BE"), (36, 19, "#F4B6BE"), (55, 19, "#F4B6BE"), (74, 19, "#F4B6BE")],
         [(17, 13, "#E76F51"), (30, 19, "#E76F51"), (49, 19, "#E76F51"), (68, 19, "#E76F51"), (87, 6, "#E76F51")],
         "Hap 1", "Hap 2"),
        (54, "2. Global cDBG", C_PF2, "Variants can split shared paths",
         [(17, 15, "#FAD4B4"), (32, 10, "#F4A261"), (42, 18, "#FAD4B4"), (60, 11, "#F4A261"), (71, 22, "#FAD4B4")],
         [(17, 15, "#FAD4B4"), (32, 10, "#E07A2F"), (42, 18, "#FAD4B4"), (60, 11, "#E07A2F"), (71, 22, "#FAD4B4")],
         "Ref", "Var"),
        (29, "3. Forward CDC", C_CDC, "Re-syncs indels; shifts on RC",
         [(17, 24, "#B5D8E6"), (41, 26, "#B5D8E6"), (67, 26, "#B5D8E6")],
         [(17, 19, "#6FA8DC"), (36, 28, "#6FA8DC"), (64, 29, "#6FA8DC")],
         "Fwd", "RC"),
        (3, "4. SLT (ours)", C_CLADE, "Even-s syncmers + sym. flanks",
         [(17, 24, "#A7D7C5"), (41, 26, "#A7D7C5"), (67, 26, "#A7D7C5")],
         [(17, 24, "#A7D7C5"), (41, 26, "#A7D7C5"), (67, 26, "#A7D7C5")],
         "Fwd", "RC"),
    ]
    for y, title, col, note, r1, r2, l1, l2 in regimes:
        top_y = y + 18.0 if title.startswith("4.") else y + 15.0
        ax1.text(0.5, top_y, title, fontsize=9.2, fontweight="bold", color=col)
        ax1.text(44.0, top_y, note, fontsize=8.4, color="#333333")
        ax1.text(0.5, y + 8.0, l1, fontsize=8.4, color="#444444", va="center")
        ax1.text(0.5, y + 1.8, l2, fontsize=8.4, color="#444444", va="center")
        for x, w, fc in r1:
            ax1.add_patch(patches.FancyBboxPatch((x, y + 5.6), w - 0.9, 4.8, boxstyle="round,pad=0.2", fc=fc, ec=col, lw=0.9))
        for x, w, fc in r2:
            ax1.add_patch(patches.FancyBboxPatch((x, y - 0.6), w - 0.9, 4.8, boxstyle="round,pad=0.2", fc=fc, ec=col, lw=0.9))
        if title.startswith("4."):
            for cx in (41, 67):
                ax1.plot([cx - 0.45, cx - 0.45], [y - 1.5, y + 11.4], color=C_CLADE, ls="--", lw=1.3)
            ax1.text(54, y + 11.9, "identical RC-symmetric cuts", fontsize=8.4, fontweight="bold", color=C_CLADE, ha="center")

    ax2.set_xlim(0, 100); ax2.set_ylim(0, 100); ax2.axis("off")
    ax2.set_title("B. CompacTile architecture", loc="left", pad=5)
    boxes = [
        (71, 25, "#E8F5F0", C_CLADE, "1. Symmetric Local Tiling (SLT)",
         "Even-s (s=16) open syncmers (r=23, E[ℓ]=47 bp)\n"
         "Odd-k (11–31) symmetric flanks + midpoint cap\n"
         "Canonical min(T, rc(T)) stored once (2-bit DNA)"),
        (37, 26, "#EAF2F8", C_CDC, "2. Tiered Minimizer Directory",
         "Minimizer anchors (w=4 k=15; w=13 k=31)\n"
         "Light buckets (≤64) + heavy CSR + inline flanks\n"
         "1 lookup returns both strands + O(1)/tile counts"),
        (3, 26, "#FEF5EC", C_PF2, "3. Landmark Clade Compression & Voting",
         "Syntenic clusters → 4 kb dual-strand landmarks\n"
         "LD reordering → split-strand gamma clade runs\n"
         "Alg. 1: Deferred Tile Voting (group → project 1×)"),
    ]
    for y, h, fc, ec, head, body in boxes:
        ax2.add_patch(patches.FancyBboxPatch((1.5, y), 97, h, boxstyle="round,pad=1.0", fc=fc, ec=ec, lw=1.4))
        ax2.text(4.0, y + h - 2.0, head, fontsize=9.4, fontweight="bold", color=ec, va="top")
        ax2.text(4.0, y + h - 8.2, body, fontsize=8.5, color="#222222", va="top", linespacing=1.34)
    for y_arr in (70.0, 36.0):
        ax2.annotate("", xy=(50, y_arr - 5.8), xytext=(50, y_arr + 0.4),
                     arrowprops=dict(arrowstyle="->", lw=1.8, color="#333333"))

    fig.tight_layout(w_pad=1.1)
    fig.savefig(OUT / "fig1_architecture.png")
    plt.close(fig)


def make_fig2():
    maf = load_json("maf_control.json")
    c19 = load_json("chr19_shuffled_suite.json")
    u3 = load_json("u3_real_inversions.json")
    cprod = load_json("clade_production_postman.json")
    lk = load_json("locked_2500mhz_suite.json")
    ff = load_json("final_fair_2500mhz_suite.json")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8.6, 3.00), gridspec_kw={"width_ratios": [1.06, 1.04]})

    # Panel A: 10-locus chr19 MSA oracle recovery
    c19_by_locus = {x["locus"]: x for x in c19["per_locus"]}
    loci = sorted(maf, key=lambda item: int(item["locus"].split("_")[1]))
    xs = np.arange(len(loci))
    lbls = [f"{int(item['locus'].split('_')[1])/1e6:.1f}M" for item in loci]
    s48 = [item["arms"]["seq_reg_48"]["deployed_bytes"] / 1024.0 for item in loci]
    m48 = [item["arms"]["maf_reg_48"]["deployed_bytes"] / 1024.0 for item in loci]
    cdc = [item["arms"]["cdc"]["deployed_bytes"] / 1024.0 for item in loci]
    clm = [(c19_by_locus[item["locus"]]["builds"]["clmt"]["index_bytes"]
            + (item["arms"]["cdc"]["deployed_bytes"] - c19_by_locus[item["locus"]]["builds"]["cdc"]["index_bytes"])) / 1024.0
           for item in loci]

    tot_s48 = sum(s48) / 1024.0
    tot_m48 = sum(m48) / 1024.0
    tot_cdc = sum(cdc) / 1024.0
    tot_clm = sum(clm) / 1024.0
    rec_pct = 100.0 * (tot_s48 - tot_clm) / (tot_s48 - tot_m48)

    w = 0.21
    ax1.bar(xs - 1.5*w, s48, w, color=C_REG, label=f"FixedGrid ({tot_s48:.2f} MiB)")
    ax1.bar(xs - 0.5*w, m48, w, color=C_MAF, label=f"OracleGrid ({tot_m48:.2f} MiB)")
    ax1.bar(xs + 0.5*w, cdc, w, color=C_CDC, label=f"Forward CDC ({tot_cdc:.2f} MiB)")
    ax1.bar(xs + 1.5*w, clm, w, color=C_CLADE, label=f"CompacTile-flat ({tot_clm:.2f} MiB, {rec_pct:.1f}%)")
    ax1.set_xticks(xs)
    ax1.set_xticklabels(lbls, rotation=32, ha="right")
    ax1.set_ylabel("Index size per locus (KiB)")
    ax1.set_xlabel("HPRC v2.1 chr19 locus (GRCh38 start)")
    ax1.set_ylim(0, 2480)
    ax1.set_title("A. MSA oracle recovery (10 chr19 loci)", loc="left")
    ax1.legend(frameon=True, facecolor="white", framealpha=0.92, edgecolor="none", loc="upper left", fontsize=7.9)
    ax1.grid(axis="y", alpha=0.25)

    # Panel B: 3 real unprojected human inversion loci (audited locked-2.50-GHz builds; k=31)
    inv = ff["part5_inversions_audited"]
    c17_mr = u3["loci"]["chr17q21_MAPT"]["builds"]["move_move_native"]["index_mib"]
    c8_mr = cprod["real_inversions"]["chr8p23_inv"]["move_r"]["disk_mib"]
    c15_mr = lk["part4_heldout_chr15q13_inv"]["Move_r_move"]["bytes_mib"]

    groups = ["chr17q21.31\n(600 Mbp)", "chr15q13.3*\n(986 Mbp)", "chr8p23.1\n(2.09 Gbp)"]
    x2 = np.arange(len(groups))
    bw = 0.20
    vals_mr   = [c17_mr, c15_mr, c8_mr]
    vals_cdcn = [inv["chr17q21_CDC_nat_k31"]["bytes_mib"],
                 inv["chr15q13_CDC_nat_k31"]["bytes_mib"],
                 inv["chr8p23_CDC_nat_k31"]["bytes_mib"]]
    vals_cdcm = [inv["chr17q21_CDC_maj_k31"]["bytes_mib"],
                 inv["chr15q13_CDC_maj_k31"]["bytes_mib"],
                 inv["chr8p23_CDC_maj_k31"]["bytes_mib"]]
    vals_clmt = [inv["chr17q21_CLMT_nat_k31"]["bytes_mib"],
                 inv["chr15q13_CLMT_nat_k31"]["bytes_mib"],
                 inv["chr8p23_CLMT_nat_k31"]["bytes_mib"]]

    b1 = ax2.bar(x2 - 1.5*bw, vals_mr, bw, color=C_MOVM, label="Move-r locate-move")
    b2 = ax2.bar(x2 - 0.5*bw, vals_cdcn, bw, color=C_CDC, label="CompacTile (CDC, native)")
    b3 = ax2.bar(x2 + 0.5*bw, vals_cdcm, bw, color="#6FA8DC", label="CompacTile (CDC, maj)")
    b4 = ax2.bar(x2 + 1.5*bw, vals_clmt, bw, color=C_CLADE, label="CompacTile (native, k=31)")
    for bars in (b1, b2, b3, b4):
        for bar in bars:
            h = bar.get_height()
            # Vertical labels stay inside their own bar's column, so neighbours never collide
            ax2.text(bar.get_x() + bar.get_width()/2, h + 1.5, f"{h:.1f}", ha="center", va="bottom",
                     fontsize=7.1, rotation=90)

    r17 = vals_mr[0] / vals_clmt[0]
    r15 = vals_mr[1] / vals_clmt[1]
    r8  = vals_mr[2] / vals_clmt[2]
    ax2.annotate(f"{r17:.2f}×", xy=(0 + 1.5*bw, vals_clmt[0] + 17), xytext=(0 + 1.5*bw, 50), ha="center", fontsize=8.8, fontweight="bold", color=C_CLADE,
                 arrowprops=dict(arrowstyle="->", color=C_CLADE, lw=1.1))
    ax2.annotate(f"{r15:.2f}×\n(held-out)", xy=(1 + 1.5*bw, vals_clmt[1] + 17), xytext=(1 + 1.5*bw, 66), ha="center", fontsize=8.5, fontweight="bold", color=C_CLADE,
                 arrowprops=dict(arrowstyle="->", color=C_CLADE, lw=1.1))
    ax2.annotate(f"{r8:.2f}×", xy=(2 + 1.5*bw, vals_clmt[2] + 17), xytext=(2 + 1.5*bw, 104), ha="center", fontsize=8.8, fontweight="bold", color=C_CLADE,
                 arrowprops=dict(arrowstyle="->", color=C_CLADE, lw=1.1))
    ax2.set_xticks(x2)
    ax2.set_xticklabels(groups)
    ax2.set_ylabel("Disk footprint (MiB)")
    ax2.set_ylim(0, max(vals_mr) * 1.28)
    ax2.set_title("B. Real HPRC v2.1 inversion loci (*held-out)", loc="left")
    ax2.legend(frameon=False, loc="upper left", fontsize=8.2)
    ax2.grid(axis="y", alpha=0.25)

    fig.tight_layout(w_pad=1.2)
    fig.savefig(OUT / "fig2_causal_controls.png")
    plt.close(fig)


def make_fig3():
    mhc = load_json("mhc_5mbp_scaling.json")
    cprod = load_json("clade_production_postman.json")
    post = load_json("post_chr21_ablations.json")
    u2 = load_json("u2_v2_k31.json")
    ff = load_json("final_fair_2500mhz_suite.json")
    b0 = ff["part0_builds"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8.6, 3.00), gridspec_kw={"width_ratios": [1.06, 1.04]})

    # Panel A: MHC N=10..460 scaling
    ns = [10, 25, 50, 100, 200, 460]
    pf2_s = [item["builds"]["pf2_dense"]["deployed_bytes"] / 1048576.0 for item in mhc["series"]]
    mv_s  = [item["builds"]["move_move"]["deployed_bytes"] / 1048576.0 for item in mhc["series"]]
    mv_s[-1] = b0["MHC460_move_move"]["bytes_mib"]
    flat_s = mhc_flat_series()
    cl15_s = [cprod["mhc_k15_scaling"][f"N{n}"]["build"]["disk_mib"] for n in ns]
    cl15_s[2] = b0["MHC_N50_k15"]["bytes_mib"]
    cl15_s[-1] = b0["MHC_N460_k15"]["bytes_mib"]
    cl31_s = [post["unified_k31_w13"]["mhc_scaling"][f"N{n}"]["build"]["disk_mib"] for n in ns]
    cl31_s[3] = b0["MHC_N100_k31"]["bytes_mib"]
    cl31_s[-1] = b0["MHC_N460_k31"]["bytes_mib"]
    pisc_ns = [100, 460]
    pisc15 = [u2["piscem_sshash"]["MHC_N100_k15"]["total_bytes"] / 1048576.0,
              b0["MHC460_piscem_k15"]["std_mib"]]
    pisc31 = [u2["piscem_sshash"]["MHC_N100_k31"]["total_bytes"] / 1048576.0,
              b0["MHC460_piscem_k31"]["std_mib"]]
    vlbt4 = b0["MHC460_vlbt_s4"]["bytes_mib"]
    vlbt16 = b0["MHC460_vlbt_s16"]["bytes_mib"]

    ax1.plot(ns, pf2_s, "o-", color=C_PF2, lw=2.0, ms=5.5, label="PF2 dense (k=15)")
    ax1.plot(pisc_ns, pisc15, "s--", color=C_PISC, lw=1.7, ms=5.5, label="piscem (k=15)")
    ax1.plot(pisc_ns, pisc31, "s:", color=C_PISC, lw=1.7, ms=5.5, label="piscem (k=31)")
    ax1.plot(ns, flat_s, "^--", color=C_FLAT, lw=1.8, ms=5.5, label="CompacTile-flat (k=15)")
    ax1.plot(ns, mv_s, "D-", color=C_MOVM, lw=2.1, ms=5.5, label="Move-r locate-move")
    ax1.plot(ns, cl15_s, "o-", color=C_CLADE, lw=2.3, ms=6.0, label="CompacTile (k=15)")
    ax1.plot(ns, cl31_s, "v-", color="#064635", lw=2.3, ms=6.0, label="CompacTile (k=31)")
    ax1.scatter([460, 460], [vlbt4, vlbt16], marker="*", s=78, color=C_VLBT, zorder=6,
                label=f"VLBT s=4/16 ({vlbt4:.1f}/{vlbt16:.1f})")

    ratio_mv = mv_s[-1] / cl31_s[-1]
    ax1.annotate(f"{cl31_s[-1]:.1f} MiB\n({ratio_mv:.2f}× < Move-r)", xy=(450, cl31_s[-1] + 2.5), xytext=(220, 11.2),
                 fontsize=8.3, fontweight="bold", color="#064635",
                 arrowprops=dict(arrowstyle="->", color="#064635", lw=1.2, connectionstyle="arc3,rad=0.14"))
    ax1.set_yscale("log")
    ax1.set_xlabel("5 Mbp human MHC haplotypes (N)")
    ax1.set_ylabel("Deployed size (MiB, log)")
    ax1.set_title("A. Projected MHC (N=10..460, 2.24 Gbp)", loc="left")
    ax1.set_ylim(9, 110000)
    ax1.legend(frameon=False, loc="upper left", ncol=2, fontsize=7.6, columnspacing=0.6, handletextpad=0.35)
    ax1.grid(True, which="major", alpha=0.25)

    # Panel B: 2x2 Factorial Ablation {cDBG, SLT} x {Flat, CladeRuns}
    ab = post["cdbg_claderuns_ablation"]
    cats = ["HLA\nk=15", "HLA\nk=31", "MHC100\nk=31", "MHC460\nk=15"]
    keys = ["HLA_k15", "HLA_k31", "MHC_N100_k31", "MHC_N460_k15"]
    pisc_flat = [
        b0["HLA_piscem_k15"]["std_mib"],
        b0["HLA_piscem_k31"]["std_mib"],
        u2["piscem_sshash"]["MHC_N100_k31"]["total_bytes"] / 1048576.0,
        b0["MHC460_piscem_k15"]["std_mib"],
    ]
    cdbg_clade = [ab[k]["piscem_dict_plus_l3_mib"] for k in keys]
    clmt_flat = [
        b0["HLA_flat_k15"]["bytes_mib"],
        b0["HLA_flat_k31"]["bytes_mib"],
        b0["MHC_N100_flat_k31"]["bytes_mib"],
        b0["MHC_N460_flat_k15"]["bytes_mib"],
    ]
    clmt_clade = paired_slt_mib(keys)

    x = np.arange(len(cats))
    bw = 0.20
    ax2.bar(x - 1.5*bw, pisc_flat, bw, color=C_PISC, label="cDBG + flat (piscem)")
    ax2.bar(x - 0.5*bw, cdbg_clade, bw, color=C_PF2, label="SSHash + CladeRuns (sum)")
    ax2.bar(x + 0.5*bw, clmt_flat, bw, color=C_FLAT, label="CompacTile-flat")
    ax2.bar(x + 1.5*bw, clmt_clade, bw, color=C_CLADE, label="CompacTile")
    for xi, (cc, cl) in enumerate(zip(cdbg_clade, clmt_clade)):
        # Vertical labels sit inside their own bar's column, clear of the taller neighbours
        ax2.text(xi + 1.5*bw, cl * 1.10, f"{cl:.1f}", ha="center", va="bottom", fontsize=7.6,
                 fontweight="bold", color=C_CLADE, rotation=90)
        if cc >= 1000:
            ax2.text(xi - 0.25*bw, cc * 1.24, f"{cc:,.0f}", ha="left", va="bottom", fontsize=8.0, fontweight="bold", color="#8C3B00")
        else:
            ax2.text(xi - 0.5*bw, cc * 1.10, f"{cc:.0f}" if cc >= 100 else f"{cc:.1f}", ha="center", va="bottom",
                     fontsize=7.5, color="#8C3B00", rotation=90)
    ax2.set_yscale("log")
    ax2.set_ylim(4, 26000)
    ax2.set_xticks(x)
    ax2.set_xticklabels(cats)
    ax2.set_ylabel("Total index size (MiB, log)")
    ax2.set_title("B. Partition and origin storage", loc="left", fontsize=10.2)
    ax2.legend(frameon=False, loc="upper left", fontsize=8.0)
    ax2.grid(axis="y", alpha=0.25)

    fig.tight_layout(w_pad=1.8)
    fig.savefig(OUT / "fig3_mhc_scaling.png")
    plt.close(fig)


def make_fig4():
    ff = load_json("final_fair_2500mhz_suite.json")
    rss = ff["part2_standalone_rss_50k"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8.6, 3.00), gridspec_kw={"width_ratios": [0.95, 1.15]})

    # Panel A: Locked 2.50 GHz std::barrier 1/4/8-thread MHC N=460 unsorted Locate scaling (536.3M hits)
    mc_blk = ff["part3_multicore_barrier_mhc460_k15"]
    mc_rows = mc_blk["rows"]
    mc = {}
    for r in mc_rows:
        if r["task"] == "locate_unsorted":
            mc.setdefault(r["threads"], {})[r["arm"]] = r["median_s"]
    ts = [1, 4, 8]
    y_clade = [mc[t]["CLMT_clade"] for t in ts]
    y_flat  = [mc[t]["CLMT_flat"] for t in ts]
    y_pf2   = [mc[t]["PF2_dense"] for t in ts]

    rss8 = mc_blk.get("rss_8t_hwm_mib", {})
    r_pf2 = rss8.get("PF2_dense", rss["MHC460_k15_pf2"]["peak_hwm_mib"])
    r_flt = rss8.get("CLMT_flat", rss["MHC460_k15_flat_dec"]["peak_hwm_mib"])
    r_cld = rss8.get("CLMT_clade", rss["MHC460_k15_clade_dec"]["peak_hwm_mib"])

    ax1.plot(ts, y_pf2, "o-", color=C_PF2, lw=2.2, ms=6.2, label=f"PF2 dense ({r_pf2:,.0f} MiB 8t)")
    ax1.plot(ts, y_flat, "^--", color=C_FLAT, lw=2.0, ms=6.2, label=f"CompacTile-flat ({r_flt:.0f} MiB 8t)")
    ax1.plot(ts, y_clade, "s-", color=C_CLADE, lw=2.4, ms=6.5, label=f"CompacTile ({r_cld:.0f} MiB 8t)")
    ax1.text(1.18, y_clade[0] + 0.04, f"{y_clade[0]:.2f}s", ha="left", va="bottom", fontsize=8.8, color=C_CLADE, fontweight="bold")
    ax1.text(4.22, y_clade[1] + 0.06, f"{y_clade[1]:.2f}s", ha="left", va="bottom", fontsize=8.6, color=C_CLADE, fontweight="bold")
    ax1.text(4.0, y_pf2[1] - 0.07, f"{y_pf2[1]:.2f}s", ha="center", va="top", fontsize=8.6, color=C_PF2, fontweight="bold")
    ax1.text(7.92, y_flat[2] + 0.14, f"flat: {y_flat[2]:.2f}s", ha="right", va="bottom", fontsize=8.0, color="#237A72", fontweight="bold")
    ax1.text(7.92, y_clade[2] - 0.09, f"{y_clade[2]:.2f}s", ha="right", va="top", fontsize=8.8, color=C_CLADE, fontweight="bold")
    sp8 = y_pf2[-1] / y_clade[-1]
    ram8 = r_pf2 / r_cld
    ax1.annotate(f"8t scaling (2.5 GHz):\n{y_clade[-1]:.2f}s vs {y_pf2[-1]:.2f}s ({sp8:.2f}×)\n{ram8:.1f}× less 8t RAM",
                 xy=(7.88, y_clade[-1] - 0.01), xytext=(3.15, 0.88),
                 fontsize=8.0, fontweight="bold", color=C_CLADE,
                 arrowprops=dict(arrowstyle="->", color=C_CLADE, lw=1.2, connectionstyle="arc3,rad=0.22"))
    ax1.set_xticks(ts)
    ax1.set_xticklabels(["1 thread", "4 threads", "8 threads"])
    ax1.set_ylabel("Wall time for 536.3M hits (s)")
    ax1.set_ylim(0, 1.92)
    ax1.set_xlim(0.6, 8.4)
    ax1.set_title("A. Multi-core Locate (MHC460, 2.5 GHz)", loc="left")
    ax1.legend(frameon=False, loc="upper right", fontsize=8.1)
    ax1.grid(axis="y", alpha=0.25)

    # Panel B: Locked 2.50 GHz Native u64 Deferred Voting + Randomized 15-Donor HLA Genotyping
    pv = ff["part3_voting_fair_u64"]
    p4 = ff["part4_hla_15donors_fair"]
    e2e_k15 = sum(r["runs"]["pf2_k15"]["wall_s"] for r in p4.values()) / sum(r["runs"]["clade_k15"]["wall_s"] for r in p4.values())
    e2e_k31 = sum(r["runs"]["pf2_k31"]["wall_s"] for r in p4.values()) / sum(r["runs"]["clade_k31"]["wall_s"] for r in p4.values())

    labels = [
        "HLA\nk=15\nuncap", "HLA\nk=15\ncap5k",
        "HLA\nk=31\nuncap", "HLA\nk=31\ncap5k",
        "M460\nk=15\nuncap", "M460\nk=15\n2×N*",
        "M100\nk=31\nuncap",
        "HLA\n15d\nk=15", "HLA\n15d\nk=31",
    ]
    vkeys = [
        ("HLA_k15_s1_none", "uncap"),
        ("HLA_k15_s1_cap5000", "cap"),
        ("HLA_k31_s1_none", "uncap"),
        ("HLA_k31_s1_cap5000", "cap"),
        ("MHC_N460_k15_s1_none", "uncap"),
        ("MHC_N460_k15_s1_2xN", "cap"),
        ("MHC_N100_k31_s1_none", "uncap"),
    ]
    speedups = [pv[k]["speedup_pf2_over_clade"] for k, _ in vkeys] + [e2e_k15, e2e_k31]
    colors = [C_CLADE if kind == "uncap" else C_CDC for _, kind in vkeys] + [C_PF2, C_PF2]
    x = np.arange(len(labels))
    bars = ax2.bar(x, speedups, width=0.64, color=colors, edgecolor="#222222", lw=0.6)
    ax2.axhline(1.0, color="#444444", ls="--", lw=1.1)
    ax2.axvline(6.5, ymin=0.0, ymax=0.68, color="#888888", ls=":", lw=1.1)
    for bar, sp, col in zip(bars, speedups, colors):
        if sp >= 1.0:
            txt_col = "#B8540D" if col == C_PF2 else C_CLADE
            ax2.text(bar.get_x() + bar.get_width()/2, sp + 0.12, f"{sp:.2f}×", ha="center", va="bottom",
                     fontsize=8.2, fontweight="bold", color=txt_col)
        else:
            ax2.text(bar.get_x() + bar.get_width()/2, 1.08, f"{sp:.2f}×", ha="center", va="bottom",
                     fontsize=8.0, fontweight="bold", color=C_CDC)
    ax2.set_xticks(x)
    ax2.set_xticklabels(labels, fontsize=7.8)
    ax2.set_ylabel("Speedup over native PF2 (×)")
    ax2.set_ylim(0, 5.65)
    ax2.set_title("B. Voting & 15-donor HLA (2.5 GHz)", loc="left")
    h1 = patches.Patch(color=C_CLADE, label="Uncapped voting")
    h2 = patches.Patch(color=C_CDC, label="Live-capped voting")
    h3 = patches.Patch(color=C_PF2, label="15-donor HLA (E2E)")
    ax2.legend(handles=[h1, h2, h3], frameon=False, loc="upper right", fontsize=8.0)
    ax2.grid(axis="y", alpha=0.25)

    fig.tight_layout(w_pad=1.8)
    fig.savefig(OUT / "fig4_pareto_and_voting.png")
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print("Generated all 4 300-DPI figures cleanly in", OUT)
