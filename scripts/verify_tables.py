#!/usr/bin/env python3
"""Check archived numbers, selected source text, citations and PDF layout.
Run with assertions enabled. These tests cannot remeasure historical timings."""
from pathlib import Path
import csv
import json
import re
import statistics as st

REPO = Path(__file__).resolve().parent.parent
RES = REPO / "results"
PAPER = REPO / "paper"


def lj(name: str):
    return json.loads((RES / name).read_text(encoding="utf8"))


def check_printed_times(tex, builds, locate, voting):
    """Check both fixed-layout tables at the precision printed in each cell."""
    first, second = re.findall(r"\\begin\{tabular\}.*?\\hline(.*?)\\end\{tabular\}", tex, re.S)
    def rows(table):
        return [[c.strip() for c in line.split("&")] for line in table.splitlines()
                if "&" in line and line.split("&")[1].strip()]

    def check(label, cell, values):
        numbers = re.findall(r"\d+(?:\.\d+)?", cell.replace(",", ""))
        assert len(numbers) == len(values), (label, cell, values)
        for num, value in zip(numbers, values):
            scale = 10 ** len(num.partition(".")[2])
            assert abs(float(num) - value) * scale <= .500001, (label, num, value)

    for name, b in builds.items():
        if "flat_build_s" in b:
            stages = b["flat_build_s"] + b["clade_enc_save_s"]
            assert abs(stages - b["total_build_s"]) <= 1.51e-6, (name, stages)

    # Panel, k order and variant names match Table 1. Dagger builds predate the locked suite.
    pf = {"MHC460": [next(x for x in lj("mhc_5mbp_scaling.json")["series"]
                          if x["N"] == 460)["builds"]["pf2_dense"]["build_s"]],
          "HLA": [lj("HLA.json")["builds"]["pf2_dense"]["build_seconds"],
                  lj("closeout_job3_results.json")["hla"]["builds"]["pf2_k31"]["build_s"]]}
    table = rows(first)[1:]
    for prefix, panel, ks in [("chr21", "chr21_N100", [31]), ("MHC460", "MHC_N460", [15,31]),
                              ("HLA", "HLA", [15,31])]:
        arms = [("CLMT_clade", [k]) for k in ks]
        arms += [(a,ks) for a in ("CLMT_flat","move_move","move_rlzsa","vlbt_s4","piscem")]
        if prefix in pf:
            arms.append(("PF2_dense", [15] if prefix == "MHC460" else ks))
        for arm, kvals in arms:
            row = table.pop(0)
            label = (panel, arm, kvals)
            if arm == "CLMT_clade":
                times = [builds[f"{panel}_k{kvals[0]}"]["total_build_s"]]
            elif arm == "CLMT_flat":
                times = [builds[f"{'chr21' if prefix == 'chr21' else panel}_flat_k{k}"]["wall_s"] for k in kvals]
            elif arm == "PF2_dense":
                times = pf[prefix]
            elif arm == "piscem":
                times = [builds[f"{prefix}_piscem_k{k}"]["wall_s"] for k in kvals]
            else:
                variants = ["vlbt_s4","vlbt_s16"] if arm == "vlbt_s4" else [arm]
                times = [builds[f"{prefix}_{a}"]["build_s"] for a in variants]
            check(label, row[1].split(";" if ";" in row[1] else "/")[0], times)
            if arm == "piscem":
                continue
            for cell, task in zip(row[4:8], ("locate_sorted","locate_unsorted","count","absent")):
                vals = []
                for k in kvals:
                    rec = locate[f"{panel}_k{k}_50k"]
                    metric = (rec[arm]["tasks"][task] if arm in rec else
                              rec["clade_flat_pf2"]["tasks"][task][arm])
                    vals.append(metric["median_s" if task.startswith("locate") else "ns_per_q"])
                check((*label, task), cell, vals)
    assert not table
    keys = ["HLA_k15_s1_none","HLA_k15_s1_cap5000","HLA_k31_s1_none","HLA_k31_s1_cap5000",
            "MHC_N460_k15_s1_none","MHC_N460_k15_s1_2xN","MHC_N100_k31_s1_none","MHC_N100_k31_s1_2xN"]
    for name, v in voting.items():
        digests = {a["digest"] for group in v["aggs"].values() for a in group.values()}
        assert len(digests) == 1 and int(next(iter(digests)),16), (name, digests)
    for key,row in zip(keys, rows(second)[1:], strict=True):
        groups = voting[key]["aggs"].values()
        times = [min(g[a]["median_s"] for g in groups if a in g)
                 for a in ("CLMT_clade","CLMT_flat","PF2_unitig_chain")]
        for cell, value in zip(row[1:], times + [times[2]/times[0]], strict=True):
            check(key,cell.split("(")[0].rstrip("\\"),[value])
    print("[PASS] Printed Tables 1 and 2 times, build sums, speedups and voting digests.")


def main():
    if not __debug__:
        raise RuntimeError("Verification requires Python assertions (unset PYTHONOPTIMIZE).")
    j1 = lj("clmt_job1_results.json")
    mhc = lj("mhc_5mbp_scaling.json")
    maf = lj("maf_control.json")
    c19 = lj("chr19_shuffled_suite.json")
    e2e = lj("e2e_rows.json")
    u2 = lj("u2_v2_k31.json")
    u3 = lj("u3_real_inversions.json")
    p1 = lj("p1_capped_voting.json")
    cprod = lj("clade_production_postman.json")
    c21 = lj("chr21_full_k31.json")
    post = lj("post_chr21_ablations.json")
    kd = lj("k_decomp_verified.json")["k_decomp"]
    pg = lj("pigeonhole_filter.json")["panels"]
    om = lj("orientation_matched.json")
    c21r = lj("chr21_rlzsa_and_scaling.json")
    ocv2 = lj("orientation_coherent_v2.json")
    loa = lj("layer3_orientation_audit.json")
    lk = lj("locked_2500mhz_suite.json")
    ff = lj("final_fair_2500mhz_suite.json")

    b0 = ff["part0_builds"]
    p1_loc = ff["part1_table2_locate"]
    p2_rss = ff["part2_standalone_rss_50k"]
    p3_vot = ff["part3_voting_fair_u64"]
    p3_mc = ff["part3_multicore_barrier_mhc460_k15"]
    p4_hla = ff["part4_hla_15donors_fair"]
    p5_inv = ff["part5_inversions_audited"]

    # 1. Synthetic controls & 10-locus chr19 MAF oracle (Table 1, Fig 2A, Table S2)
    pc = j1["part_c_snp_inversion"]
    for r in [x for x in pc if x["treatment"] == "aligned"]:
        assert r["pf2_occs"] == r["N"] * (2 * r["B"] + 1)
    sh = {r["B"]: r for r in pc if r["treatment"] == "shifted48"}
    inv_syn = {r["B"]: r for r in pc if r["treatment"] == "shifted48_inv50"}
    for B, sr in sh.items():
        assert inv_syn[B]["clmt_tiles"] == sr["clmt_tiles"] and inv_syn[B]["clmt_bytes"] == sr["clmt_bytes"]
        assert inv_syn[B]["cdc_tiles"] > sr["cdc_tiles"]

    sr48 = sum(r["arms"]["seq_reg_48"]["deployed_bytes"] for r in maf)
    mr48 = sum(r["arms"]["maf_reg_48"]["deployed_bytes"] for r in maf)
    cdc_b = sum(r["arms"]["cdc"]["deployed_bytes"] for r in maf)
    by_loc = {x["locus"]: x for x in c19["per_locus"]}
    clm_b = sum(
        by_loc[r["locus"]]["builds"]["clmt"]["index_bytes"]
        + (r["arms"]["cdc"]["deployed_bytes"] - by_loc[r["locus"]]["builds"]["cdc"]["index_bytes"])
        for r in maf
    )
    rec_clmt = 100.0 * (sr48 - clm_b) / (sr48 - mr48)
    assert abs(rec_clmt - 97.90) < 0.02
    assert cdc_b > clm_b
    assert abs(post["unified_k31_w13"]["chr19"]["k15_w4"]["pooled_clade_mib"] - 0.97) < 0.01
    assert abs(post["unified_k31_w13"]["chr19"]["k31_w13"]["pooled_clade_mib"] - 0.81) < 0.01
    assert ocv2["chr19_v2"]["total_k31_tiles"] == 6970
    print(f"[PASS] 1. Synthetic controls & 10-locus chr19 MSA oracle verified ({rec_clmt:.2f}% deployed recovery, 0.97/0.81 MiB clade, 6,970 k=31 tiles).")

    # 2. Audited real unprojected human inversions at locked 2.50 GHz (Fig 2B, Table S3)
    assert abs(p5_inv["chr17q21_CLMT_nat_k15"]["bytes_mib"] - 16.95) < 0.02
    assert abs(p5_inv["chr17q21_CLMT_nat_k31"]["bytes_mib"] - 15.68) < 0.02
    assert p5_inv["chr17q21_CLMT_nat_k31"]["n_clusters"] == 2
    assert p5_inv["chr17q21_CLMT_nat_k15"]["M_anc"] == 553 and p5_inv["chr17q21_CLMT_nat_k31"]["M_anc"] == 555
    assert abs(p5_inv["chr17q21_CDC_nat_k31"]["bytes_mib"] - 19.13) < 0.02
    assert abs(p5_inv["chr17q21_CDC_maj_k31"]["bytes_mib"] - 22.14) < 0.02
    assert abs(u3["loci"]["chr17q21_MAPT"]["builds"]["move_move_native"]["index_mib"] - 23.25) < 0.02
    p5_ver = ff["part5_inversions_audited_verify"]
    for vk in ("chr17q21_k31", "chr15q13_k31", "chr8p23_k31"):
        assert "LOCATE_VERIFY=PASS" in p5_ver[vk]["verify"]

    assert abs(p5_inv["chr15q13_CLMT_nat_k15"]["bytes_mib"] - 27.11) < 0.02
    assert abs(p5_inv["chr15q13_CLMT_nat_k31"]["bytes_mib"] - 24.50) < 0.02
    assert p5_inv["chr15q13_CLMT_nat_k31"]["n_clusters"] == 2
    assert abs(p5_inv["chr15q13_CDC_nat_k31"]["bytes_mib"] - 28.67) < 0.02
    assert abs(p5_inv["chr15q13_CDC_maj_k31"]["bytes_mib"] - 28.25) < 0.02
    assert abs(lk["part4_heldout_chr15q13_inv"]["Move_r_move"]["bytes_mib"] - 44.28) < 0.02

    assert abs(p5_inv["chr8p23_CLMT_nat_k15"]["bytes_mib"] - 67.28) < 0.02
    assert abs(p5_inv["chr8p23_CLMT_nat_k31"]["bytes_mib"] - 63.12) < 0.02
    assert p5_inv["chr8p23_CLMT_nat_k31"]["n_clusters"] == 2
    assert abs(p5_inv["chr8p23_CDC_nat_k31"]["bytes_mib"] - 81.59) < 0.02
    assert abs(p5_inv["chr8p23_CDC_maj_k31"]["bytes_mib"] - 72.87) < 0.02
    assert abs(cprod["real_inversions"]["chr8p23_inv"]["move_r"]["disk_mib"] - 117.63) < 0.02

    assert abs(loa["hla_all_flip_delta_pct"] - 5.99) < 0.05 and abs(loa["chr19_half_flip_delta_pct"] - 8.09) < 0.05
    print("[PASS] 2. Audited locked-2.50-GHz real inversions (chr17q21.31 15.68, held-out chr15q13.3 24.50, chr8p23.1 63.12 MiB) verified.")

    # 3. Locked-2.50-GHz builds (including VLBT s=4/16 & piscem) & scaling series (Fig 3A, Table 2, Table S4)
    assert abs(cprod["mhc_k15_scaling"]["N10"]["build"]["disk_mib"] - 22.50) < 0.02
    assert abs(b0["MHC_N460_k15"]["bytes_mib"] - 44.59) < 0.02
    assert abs(b0["MHC_N460_k31"]["bytes_mib"] - 39.96) < 0.02
    assert abs(b0["MHC460_move_move"]["bytes_mib"] - 68.57) < 0.02
    assert abs(b0["MHC460_move_rlzsa"]["bytes_mib"] - 199.42) < 0.02
    assert abs(b0["MHC460_vlbt_s4"]["bytes_mib"] - 33.22) < 0.02
    assert abs(b0["MHC460_vlbt_s16"]["bytes_mib"] - 22.29) < 0.02
    assert abs(b0["MHC460_piscem_k15"]["std_mib"] - 2066.87) < 0.1
    assert abs(b0["MHC460_piscem_k31"]["std_mib"] - 636.58) < 0.1
    assert abs(b0["chr21_N100_k31"]["bytes_mib"] - 177.62) < 0.02
    assert abs(b0["chr21_N100_cdc"]["bytes_mib"] - 201.56) < 0.02
    assert abs(b0["chr21_move_move"]["bytes_mib"] - 417.70) < 0.02
    assert abs(b0["chr21_move_rlzsa"]["bytes_mib"] - 808.64) < 0.05
    assert abs(b0["chr21_vlbt_s4"]["bytes_mib"] - 184.01) < 0.05
    assert abs(b0["chr21_vlbt_s16"]["bytes_mib"] - 112.10) < 0.05
    assert b0["chr21_N100_k31"]["bytes_mib"] < b0["chr21_vlbt_s4"]["bytes_mib"]
    assert abs(b0["chr21_piscem_k31"]["std_mib"] - 815.71) < 0.05
    assert abs(b0["HLA_k15"]["bytes_mib"] - 8.42) < 0.02
    assert abs(b0["HLA_k31"]["bytes_mib"] - 8.89) < 0.02
    assert abs(b0["HLA_move_move"]["bytes_mib"] - 8.14) < 0.02
    assert abs(b0["HLA_vlbt_s4"]["bytes_mib"] - 4.78) < 0.02
    assert abs(b0["HLA_vlbt_s16"]["bytes_mib"] - 4.01) < 0.02
    c21s = c21r["chr21_unprojected_scaling"]
    assert abs(c21s["N10"]["CLMT_clade"]["bytes_mib"] - 112.25) < 0.02
    assert abs(c21s["N25"]["CLMT_clade"]["bytes_mib"] - 133.58) < 0.02
    assert abs(c21s["N50"]["CLMT_clade"]["bytes_mib"] - 151.33) < 0.02
    comp_v2 = ocv2["composite_4panel_v2"]["composite"]
    assert comp_v2["n_clusters"] == 6 and abs(comp_v2["bytes_mib"] - 241.24) < 0.02 and abs(comp_v2["overhead_vs_sum_pct"] - 2.77) < 0.02
    print("[PASS] 3. All 32 locked-2.50-GHz builds (CLMT, CDC, Move-r, VLBT s=4/16, piscem), scaling series, & 4-panel composite verified.")

    # 4. 7-arm bit-for-bit Locate parity & standalone 50k VmHWM RSS (Table 2, Table S4B)
    expected_hits = {
        "HLA_k15_NA11995": 75836770,
        "HLA_k15_50k": 361584404,
        "HLA_k31_50k": 218711078,
        "MHC_N460_k15_50k": 536296044,
        "MHC_N460_k31_50k": 36843662,
        "chr21_N100_k31_50k": 17338896,
    }
    for panel, ehits in expected_hits.items():
        pv = p1_loc[panel]
        assert pv["clade_flat_pf2"]["verify"]["LOCATE_VERIFY"] == "PASS"
        assert pv["clade_flat_pf2"]["verify"]["total_hits"] == ehits
        dig = pv["hit_digest_verified_all"]
        assert pv["clade_flat_pf2"]["verify"]["hit_digest"] == dig, panel
        for bwt_arm in ("move_move", "move_rlzsa", "vlbt_s4", "vlbt_s16"):
            assert pv[bwt_arm]["load"]["hit_digest"] == dig, f"Digest mismatch on {panel} {bwt_arm}"
            assert pv[bwt_arm]["load"]["total_hits"] == ehits
    c21_lk = p1_loc["chr21_N100_k31_50k"]
    c21_cl_s = c21_lk["clade_flat_pf2"]["tasks"]["locate_sorted"]["CLMT_clade"]["median_s"]
    c21_cl_u = c21_lk["clade_flat_pf2"]["tasks"]["locate_unsorted"]["CLMT_clade"]["median_s"]
    sp_mv_s = c21_lk["move_move"]["tasks"]["locate_sorted"]["median_s"] / c21_cl_s
    sp_mv_u = c21_lk["move_move"]["tasks"]["locate_unsorted"]["median_s"] / c21_cl_u
    sp_vl_s = c21_lk["vlbt_s4"]["tasks"]["locate_sorted"]["median_s"] / c21_cl_s
    sp_vl_u = c21_lk["vlbt_s4"]["tasks"]["locate_unsorted"]["median_s"] / c21_cl_u
    assert abs(sp_mv_s - 4.08) < 0.03 and abs(sp_mv_u - 9.88) < 0.05
    assert abs(sp_vl_s - 7.84) < 0.03 and abs(sp_vl_u - 20.59) < 0.05
    # Standalone 50k kernel VmHWM RSS spot checks
    assert abs(p2_rss["chr21_k31_clade_pak"]["peak_hwm_mib"] - 253.51) < 0.2
    assert abs(p2_rss["chr21_k31_move_move"]["peak_hwm_mib"] - 439.85) < 0.5
    assert abs(p2_rss["chr21_k31_vlbt_s4"]["peak_hwm_mib"] - 201.97) < 0.5
    assert abs(p2_rss["chr21_k31_vlbt_s16"]["peak_hwm_mib"] - 130.23) < 0.5
    assert abs(p2_rss["MHC460_k31_clade_pak"]["peak_hwm_mib"] - 68.32) < 0.2
    assert abs(p2_rss["MHC460_k15_pf2"]["peak_hwm_mib"] - 8551.48) < 1.0
    assert abs(p2_rss["HLA_k15_vlbt_s16"]["peak_hwm_mib"] - 10.89) < 0.2
    print(f"[PASS] 4. All 6 panels, participating arms, 64-bit Locate parity (chr21 {sp_mv_s:.2f}x/{sp_mv_u:.2f}x Move-r, {sp_vl_s:.2f}x/{sp_vl_u:.2f}x VLBT) & standalone 50k VmHWM RSS verified.")

    # 5. 2x2 isolation & Layer-3 internal ablations (Fig 3B, Table S2B, Table S5)
    ab = post["cdbg_claderuns_ablation"]
    for k in ("HLA_k15", "HLA_k31", "MHC_N100_k31", "MHC_N460_k15"):
        assert ab[k]["CDBG_CLADERUNS_VERIFY"] == "PASS"
    assert abs(ab["MHC_N460_k15"]["l3_total_mib"] - 1323.84) < 0.1
    assert abs(ab["MHC_N460_k15"]["piscem_dict_plus_l3_mib"] - 1334.37) < 0.1
    l3a = post["layer3_internal_ablation"]
    ld_red = 100.0 * (l3a["ld_vs_input"]["ld_0_input_order"]["build"]["disk_mib"] - l3a["W_anchor_sweep"]["4096"]["build"]["disk_mib"]) / l3a["ld_vs_input"]["ld_0_input_order"]["build"]["disk_mib"]
    assert abs(ld_red - 16.20) < 0.05
    print("[PASS] 5. 2x2 cDBG+CladeRuns isolation (1,323.8 MiB L3) and Layer-3 ablations (16.2% LD) verified.")

    # 6. std::barrier pinned multicore (reps=5 + 8t VmHWM) & native Rocket Lake u64 PF2 voting (Fig 4, Table 3, Tables S6-S7)
    mc_u8 = {r["arm"]: r["median_s"] for r in p3_mc["rows"] if r["task"] == "locate_unsorted" and r["threads"] == 8}
    assert abs(mc_u8["CLMT_clade"] - 0.2637) < 0.002
    assert abs(mc_u8["PF2_dense"] - 0.2851) < 0.002
    assert mc_u8["CLMT_clade"] < mc_u8["PF2_dense"] < mc_u8["CLMT_flat"]
    assert abs(p3_mc["rss_8t_hwm_mib"]["CLMT_clade"] - 417.88) < 1.0
    assert abs(p3_mc["rss_8t_hwm_mib"]["PF2_dense"] - 8550.33) < 2.0
    assert abs(p2_rss["MHC460_k31_flat_dec"]["peak_hwm_mib"] - 606.92) < 1.0

    vote_checks = [
        ("HLA_k15_s1_none", 4.50),
        ("HLA_k15_s4_none", 2.46),
        ("HLA_k15_s1_cap5000", 1.99),
        ("HLA_k15_s1_cap1000", 0.37),
        ("HLA_k31_s1_none", 4.18),
        ("HLA_k31_s1_cap5000", 2.51),
        ("HLA_k31_s1_cap1000", 0.50),
        ("MHC_N50_k15_s1_none", 1.39),
        ("MHC_N50_k15_s1_2xN", 0.55),
        ("MHC_N460_k15_s1_none", 2.65),
        ("MHC_N460_k15_s1_2xN", 0.70),
        ("MHC_N100_k31_s1_none", 1.64),
        ("MHC_N100_k31_s1_2xN", 1.19),
    ]
    for vk, exp_sp in vote_checks:
        assert "ELEMENTWISE_VERIFY=PASS" in p3_vot[vk]["verify"]
        sp = p3_vot[vk]["speedup_pf2_over_clade"]
        assert abs(sp - exp_sp) < 0.02, f"{vk}: expected {exp_sp}, got {sp:.3f}"
    print("[PASS] 6. Pinned std::barrier 8-thread reversal (0.264 vs 0.285 s, reps=5, 418 vs 8,550 MiB 8t) and all 13/13 native u64 PF2 voting workloads verified.")

    # 7. Pigeonhole, k_decomp, 24/24 orientation, T1K 36-run audit, & 15-donor randomized HLA genotyping
    assert pg["HLA_3.66"]["CLMT_r23"]["t21_fn"] == 0 and abs(pg["HLA_3.66"]["CLMT_r23"]["t21_drop"] * 100 - 23.56) < 0.05
    assert pg["MHC_N50"]["CLMT_r23"]["t28_fn"] == 0 and abs(pg["MHC_N50"]["CLMT_r23"]["t28_drop"] * 100 - 51.18) < 0.05
    for panel, timed, reads in [("HLA_3.66", "HLA_bal2k", 1000), ("MHC_N50", "MHC_N50", 500)]:
        audit = pg[panel]["CLMT_r23"]
        assert audit["reads"] == reads
        for theta in (21, 28):
            assert audit[f"t{theta}_fn"] == 0
            run = p1["pigeonhole_timed"][timed][f"theta_{theta}"]
            assert int(run["verified"]["reads"]) == 2000
    assert abs(p1["pigeonhole_timed"]["HLA_bal2k"]["theta_21"]["speedup_pf2_over_clmt"] - 5.75) < 0.05
    for grp in ("hla", "mhc", "chr19_pooled"):
        for r in kd[grp]:
            assert r["u_dir"] == r["t_dir"]
    assert len(e2e) == 36
    for donor in ("NA12812", "HG00096", "NA06984"):
        st_rss = st.median(x["rss_kib"] for x in e2e if x["donor"] == donor and x["arm"] == "stock") / 1024
        tc_rss = st.median(x["rss_kib"] for x in e2e if x["donor"] == donor and x["arm"] == "tile_content") / 1024
        assert 384.0 <= (st_rss - tc_rss) <= 390.0

    assert len(p4_hla) == 15
    assert sum(r["runs"]["clade_k15"]["correct"] for r in p4_hla.values()) == 83
    for dn, rec in p4_hla.items():
        r = rec["runs"]
        assert r["clade_k15"]["digest"] == r["pf2_k15"]["digest"]
        assert r["clade_k31"]["digest"] == r["pf2_k31"]["digest"]
        if "move_rlz_k15" in r:
            assert r["clade_k15"]["digest"] == r["move_rlz_k15"]["digest"]
    sp_w15 = sum(r["runs"]["pf2_k15"]["wall_s"] for r in p4_hla.values()) / sum(r["runs"]["clade_k15"]["wall_s"] for r in p4_hla.values())
    sp_w31 = sum(r["runs"]["pf2_k31"]["wall_s"] for r in p4_hla.values()) / sum(r["runs"]["clade_k31"]["wall_s"] for r in p4_hla.values())
    assert abs(sp_w15 - 2.39) < 0.02 and abs(sp_w31 - 1.66) < 0.02

    om_wins = 0
    for bdict in (om["hla"]["builds"], om["chr19"]["pooled_builds"]):
        for tr in ("orig", "flip5", "flip50", "inv30_half"):
            for r_k, c_k in (("clmt_r15", "cdc_m16"), ("clmt_r23", "cdc_m32"), ("clmt_r31", "cdc_m48")):
                if bdict[tr][r_k]["index_bytes"] < bdict[tr][c_k]["index_bytes"]:
                    om_wins += 1
    assert om_wins == 24
    print(f"[PASS] 7. Pigeonhole, k_decomp, 24/24 orientation, T1K 36-run audit, & 15-donor HLA genotyping ({sp_w15:.2f}x k=15, {sp_w31:.2f}x k=31, 83/90) verified.")

    # 8. Manuscript, Supplement, Bibliography (Main + Supp) & Pure OUP PDF compliance
    def plain(tex: str) -> str:
        """Undo the LaTeX markup that numeric spot checks would otherwise trip on."""
        for a, b in ((r"\(\times\)", "\u00d7"), (r"$\times$", "\u00d7"), (r"\times", "\u00d7"),
                     (r"\allowbreak{}", ""), (r"\%", "%"), (r"\_", "_"), ("{,}", ","), ("--", "\u2013")):
            tex = tex.replace(a, b)
        return tex

    ms_raw = (PAPER / "oup" / "CompacTile.tex").read_text(encoding="utf8")
    sp_raw = (PAPER / "oup" / "Supplement.tex").read_text(encoding="utf8")
    ms_text, sp_text = plain(ms_raw), plain(sp_raw)
    check_printed_times(ms_raw, b0, p1_loc, p3_vot)
    # The encoder comparison and directed graph decomposition used different panels.
    assert post["cdbg_claderuns_ablation"]["MHC_N460_k15"]["occs"] == 522508131
    assert ff["part0_builds"]["MHC_N460_k15"]["origins"] == 47318916
    u = post["cdbg_claderuns_ablation"]["MHC_N460_k15"]
    t = b0["MHC_N460_k15"]
    assert (u["N"], u["k"], u["W_anc"]) == (t["N"], t["k"], t["W_anc"]) == (460, 15, 4096)
    for size, count in [(u["l3_total_bytes"], u["occs"]), (t["bytes"], t["origins"])]:
        assert f"{size:,} bytes for {count:,} origins" in sp_text
        assert f"{size/count:.3f} bytes per origin" in sp_text
    assert {r["seqs"] for r in kd["mhc"]} == {10, 50, 100}
    row, = [r for r in kd["mhc"] if r["seqs"] == 100 and r["k"] == 15]
    share = row["solo_u_occs_est"] / row["pooled_u_occs"]
    assert round(100 * share, 1) == 85.8
    with (REPO / "data/chr21_panel.csv").open(newline="") as stream:
        *panel, holdout = list(csv.DictReader(stream))
    assert holdout["source"] == "NA18906.1#JAHEOO020000080.1"
    assert len(panel) == 100 and all(int(r["gap_joins"]) > 0 for r in panel)
    assert all(int(r["native_end_exclusive"]) - int(r["native_start"]) ==
               sum(int(r[k]) for k in ("retained_bp", "removed_non_acgt", "skipped_bp"))
               for r in panel + [holdout])
    for key, expected in (("retained_bp", 3442309338), ("gap_joins", 458187),
                          ("skipped_bp", 338384961), ("removed_non_acgt", 1),
                          ("windows_crossing_gaps", 13604867)):
        assert sum(int(r[key]) for r in panel) == expected, key
    with (REPO / "data/chr21_crossings.csv").open(newline="") as stream:
        crossings = list(csv.DictReader(stream))
    assert len(crossings) == 258
    # Figure 3A and Table S4 draw the MHC CompacTile-flat series from one receipt
    import sys
    sys.path.insert(0, str(REPO / "scripts"))
    from make_all_figures import MHC_NS, mhc_flat_series, paired_slt_mib
    s4_flat = {int(n): v for n, v in re.findall(
        r"MHC \$N=(\d+)\$ \([\d.]+\)\}? & (?:\\textbf\{)?[\d.]+\}? & \\textbf\{[\d.]+\} & ([\d.]+) &", sp_raw)}
    assert sorted(s4_flat) == MHC_NS, s4_flat
    for n, mib in zip(MHC_NS, mhc_flat_series()):
        assert s4_flat[n] == f"{mib:.2f}", (n, s4_flat[n], mib)
    ab_keys = ("HLA_k15", "HLA_k31", "MHC_N100_k31", "MHC_N460_k15")
    paired = paired_slt_mib(ab_keys)
    ratios = [ab[k]["piscem_dict_plus_l3_mib"] / v for k, v in zip(ab_keys, paired)]
    assert [f"{r:.2f}" for r in ratios] == ["1.90", "3.16", "2.48", "29.90"], ratios
    assert "1.90\u00d7 and 3.16\u00d7 on HLA" in ms_text and "2.48\u00d7 on MHC" in ms_text
    assert "29.9\u00d7" in ms_text and "3.27\u00d7" not in ms_text and "1.95\u00d7" not in ms_text
    for v in paired:
        assert f"\\textbf{{{v:.2f}}}\\\\" in sp_raw, v
    print("[PASS] Fig 3A = Table S4 flat series; paired unitig/SLT ratios 1.90/3.16/2.48/29.90x.")
    for width, expected, total in ((31, 225, 50000), (150, 33, 2000)):
        rows = [r for r in crossings if int(r["width"]) == width]
        assert len(rows) == len({r["sample_index"] for r in rows}) == expected
        assert all(0 <= int(r["sample_index"]) < total and
                   0 < int(r["first_join"]) - int(r["start_in_concatenation"]) < width
                   for r in rows)
        assert f"{expected} of {total:,}" in sp_text
    assert "0.395%" in sp_text and "458,187" in ms_text
    print("[PASS] MHC panel attribution, origin counts and chr21 gap/window totals.")
    # Abstract word count <= 250 (both body and full block)
    m_ab_body = re.search(r"\\abstract\{(.*?)\\textbf\{Availability", ms_raw, re.S)
    m_ab_full = re.search(r"\\abstract\{(.*?)\\keywords", ms_raw, re.S)
    words = lambda s: len(re.findall(r"\S+", re.sub(r"\\[A-Za-z]+\*?|[{}]|\\\\", " ", plain(s))))
    ab_body_words = words(m_ab_body.group(1))
    ab_full_words = words(m_ab_full.group(1))
    assert ab_body_words < 250 and ab_full_words < 250, f"Abstract exceeds 250 words: body={ab_body_words}, full={ab_full_words}"

    # Every citation resolves; entries cited by neither file are reported (BibTeX skips them)
    bib_keys = set(re.findall(r"@\w+\{(ref\d+),", (PAPER / "oup" / "refs.bib").read_text(encoding="utf8")))
    tex_text, supp_tex = ms_raw, sp_raw
    cite_re = r"\\cite(?:p|t|alp|alt)\{([^}]+)\}"
    cited_main = {k.strip() for grp in re.findall(cite_re, tex_text) for k in grp.split(",")}
    cited_supp = {k.strip() for grp in re.findall(cite_re, supp_tex) for k in grp.split(",")}
    assert cited_main <= bib_keys, f"Unknown main bib keys: {cited_main - bib_keys}"
    assert cited_supp <= bib_keys, f"Unknown supplement bib keys: {cited_supp - bib_keys}"
    uncited = sorted(bib_keys - cited_main - cited_supp, key=lambda k: int(k[3:]))
    if uncited:
        print(f"[NOTE] refs.bib entries cited nowhere (not printed): {', '.join(uncited)}")

    # Pure OUP defaults & zero \resizebox on main-paper tables
    assert "bibsep" not in tex_text and "bibfont" not in tex_text and "AtBeginEnvironment{thebibliography}" not in tex_text
    assert "\\resizebox" not in tex_text, "Main CompacTile.tex must not use \\resizebox on tables"

    # PDF compliance on BOTH CompacTile.pdf and Supplement.pdf
    import pymupdf
    d_main = pymupdf.open(PAPER / "oup" / "CompacTile.pdf")
    d_supp = pymupdf.open(PAPER / "oup" / "Supplement.pdf")
    abstract_pdf = d_main[0].get_text()
    supplement_pdf = " ".join(pg.get_text() for pg in d_supp)
    for token in ("44.6", "1,323.8", "concatenations", "4.1", "9.9"):
        assert token in abstract_pdf, f"Stale main PDF, missing {token}"
    for token in ("458,187", "13,604,867", "3,442,306,338", "85.8%", "28,533", "1,323.84"):
        assert token in supplement_pdf, f"Stale supplement PDF, missing {token}"
    assert len(d_main) <= 9, f"Main PDF exceeds 9 pages: {len(d_main)}"
    min_word_pt = 999.0
    max_x1_main = 0.0
    for pg in d_main:
        for blk in pg.get_text("dict")["blocks"]:
            for ln in blk.get("lines", []):
                for sp in ln.get("spans", []):
                    t = sp["text"].strip()
                    if not t:
                        continue
                    if sp["bbox"][1] > 45 and sp["bbox"][3] < pg.rect.height - 35:
                        max_x1_main = max(max_x1_main, sp["bbox"][2])
                        if len(t) >= 4 and not sp["font"].startswith(("LMSans8", "CM", "LC", "MS", "EU", "SFSS", "SFSI")) and not re.match(r"^[\d.,×–-]+$", t):
                            min_word_pt = min(min_word_pt, sp["size"])
    max_x1_supp = 0.0
    for pg in d_supp:
        for blk in pg.get_text("dict")["blocks"]:
            for ln in blk.get("lines", []):
                for sp in ln.get("spans", []):
                    if sp["text"].strip() and sp["bbox"][1] > 45 and sp["bbox"][3] < pg.rect.height - 35:
                        max_x1_supp = max(max_x1_supp, sp["bbox"][2])
    assert min_word_pt >= 6.99, f"Main PDF contains shrunken text below 7.0 pt: {min_word_pt:.2f} pt"
    assert max_x1_main <= 556.0, f"Main PDF overflows right margin: max_x1={max_x1_main:.1f} pt"
    assert max_x1_supp <= 556.0, f"Supplement PDF overflows right margin: max_x1={max_x1_supp:.1f} pt"
    for lbl, doc in (("CompacTile.pdf", d_main), ("Supplement.pdf", d_supp)):
        txt = "\n".join(p.get_text() for p in doc)
        assert not re.findall(r"\(\?\)|\[\?\]|\?\?", txt), f"Undefined citation in {lbl}"

    print(
        f"[PASS] 8. Submission checks passed: main={len(d_main)} pp (<=9), supp={len(d_supp)} pp, "
        f"abstract={ab_body_words}/{ab_full_words} words (<=250), min_font={min_word_pt:.2f}pt (>=7.0), "
        f"max_x1_main={max_x1_main:.1f}pt, max_x1_supp={max_x1_supp:.1f}pt, citations={len(cited_main)}/{len(bib_keys)}, pure OUP defaults."
    )
    print("\nALL 8 VERIFICATION SUITES PASSED.")


if __name__ == "__main__":
    main()
