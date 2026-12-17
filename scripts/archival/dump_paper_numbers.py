#!/usr/bin/env python3
"""Print every exact verified figure and table cell from results/*.json."""
from pathlib import Path
import json

R = Path(__file__).resolve().parent.parent / "results"
j1 = json.loads((R / "clmt_job1_results.json").read_text())
j2 = json.loads((R / "mhc_5mbp_scaling.json").read_text())
j3 = json.loads((R / "closeout_job3_results.json").read_text())
j3b = json.loads((R / "job3b_agg_and_k_results.json").read_text())
maf = json.loads((R / "maf_control.json").read_text())

print("=== HOST ===", j3["host"])

print("\n=== TABLE 1: 10-LOCUS CHR19 MAF ORACLE + CLMT ===")
# maf_control_results.json structure check
maf_rows = maf
reg48_b = sum(r["arms"]["seq_reg_48"]["deployed_bytes"] for r in maf_rows)
maf48_b = sum(r["arms"]["maf_reg_48"]["deployed_bytes"] for r in maf_rows)
cdc_b = sum(r["arms"]["cdc"]["deployed_bytes"] for r in maf_rows)
reg20_b = sum(r["arms"]["seq_reg_20"]["deployed_bytes"] for r in maf_rows)
maf20_b = sum(r["arms"]["maf_reg_20"]["deployed_bytes"] for r in maf_rows)
clmt_b = sum(x["summary"]["clmt_packed"]["deployed_bytes"] for x in j1["part_ab"]["chr19_suite1"])
cdc_j1_b = sum(x["summary"]["content_packed"]["deployed_bytes"] for x in j1["part_ab"]["chr19_suite1"])
assert cdc_b == cdc_j1_b, (cdc_b, cdc_j1_b)
clmt_t = sum(x["builds"]["clmt"]["tiles"] for x in j1["part_ab"]["chr19_suite1"])
cdc_t = sum(x["builds"]["cdc"]["tiles"] for x in j1["part_ab"]["chr19_suite1"])
maf48_t = sum(r["arms"]["maf_reg_48"]["distinct_tiles"] for r in maf_rows)
reg48_t = sum(r["arms"]["seq_reg_48"]["distinct_tiles"] for r in maf_rows)
reg20_t = sum(r["arms"]["seq_reg_20"]["distinct_tiles"] for r in maf_rows)
maf20_t = sum(r["arms"]["maf_reg_20"]["distinct_tiles"] for r in maf_rows)
clmt_h = sum(x["builds"]["clmt"]["heavy"] for x in j1["part_ab"]["chr19_suite1"])
cdc_h = sum(x["builds"]["cdc"]["heavy"] for x in j1["part_ab"]["chr19_suite1"])
maf48_h = sum(r["arms"]["maf_reg_48"]["heavy_anchors"] for r in maf_rows)
reg48_h = sum(r["arms"]["seq_reg_48"]["heavy_anchors"] for r in maf_rows)
reg20_h = sum(r["arms"]["seq_reg_20"]["heavy_anchors"] for r in maf_rows)
maf20_h = sum(r["arms"]["maf_reg_20"]["heavy_anchors"] for r in maf_rows)
print(f"reg20={reg20_b:,}({reg20_t}t,{reg20_h}h) maf20={maf20_b:,}({maf20_t}t,{maf20_h}h)")
print(f"reg48={reg48_b:,}({reg48_t}t,{reg48_h}h) maf48={maf48_b:,}({maf48_t}t,{maf48_h}h)")
print(f"cdc  ={cdc_b:,}({cdc_t}t,{cdc_h}h) clmt ={clmt_b:,}({clmt_t}t,{clmt_h}h)")
print(f"MAF48 red={(1-maf48_b/reg48_b)*100:.2f}% | CDC rec={(reg48_b-cdc_b)/(reg48_b-maf48_b)*100:.2f}% | CLMT rec={(reg48_b-clmt_b)/(reg48_b-maf48_b)*100:.2f}%")
print(f"CLMT tile delta vs MAF48: {(clmt_t/maf48_t - 1)*100:+.2f}% | vs CDC: {(clmt_t/cdc_t - 1)*100:+.2f}%")

print("\n=== TABLE 2: CO-ROTATED HLA + CHR19 TOTAL + MHC N=460 ===")
hb = j3["hla"]["builds"]
print(f"HLA PF2 ctable={hb['pf2_dense']['ctable_bytes']/1048576:.2f}MiB, k=31 dense={hb['pf2_k31']['dense_bytes']/1048576:.2f}MiB ctable={hb['pf2_k31']['ctable_bytes']/1048576:.2f}MiB occs={hb['pf2_k31']['contig_vec_entries']:,}")
for arm, s in j3["hla"]["suite1_corotated"]["summary"].items():
    bk = {"clmt_packed":"clmt","clmt_decoded":"clmt","content_decoded":"cdc","regular_packed":"reg20","move_rlzsa":"move_rlzsa","move_move":"move_move","pf2_dense":"pf2_dense","pf2_sbv4":"pf2_sbv4"}[arm]
    bs = hb[bk].get("build_s", hb[bk].get("sparsify_s", 0) + hb["pf2_dense"]["build_s"])
    br = hb[bk].get("build_rss_kib", max(hb[bk].get("sparsify_rss_kib", 0), hb["pf2_dense"]["build_rss_kib"]))
    neg = j3["hla"]["negative_1M"]["summary"][arm]["median_query_s"] * 1e3
    cnt = j3["hla"]["positive_count_1M"]["summary"][arm]["median_query_s"] * 1e3 if arm in j3["hla"]["positive_count_1M"]["summary"] else -1
    print(f"HLA {arm:16s}: build={bs:6.2f}s/{br/1024:6.1f}MiB disk={s['deployed_bytes']/1048576:6.2f}MiB load={s['median_load_ms']:6.2f}ms q={s['median_query_s']:.3f}s wall={s['median_wall_s']:.3f}s rss={s['median_rss_kib']/1024:6.1f}MiB neg={neg:6.1f}ns cnt={cnt:6.1f}ns")

print("\nCHR19 10-locus sums:")
for arm in ["clmt_packed","clmt_decoded","content_decoded","regular_packed","move_rlzsa","move_move","pf2_dense","pf2_sbv4"]:
    bk = {"clmt_packed":"clmt","clmt_decoded":"clmt","content_decoded":"cdc","regular_packed":"reg20","move_rlzsa":"move_rlzsa","move_move":"move_move","pf2_dense":"pf2_dense","pf2_sbv4":"pf2_sbv4"}[arm]
    disk = sum(l["suite1"]["summary"][arm]["deployed_bytes"] for l in j3["chr19"])
    load = sum(l["suite1"]["summary"][arm]["median_load_ms"] for l in j3["chr19"])
    q = sum(l["suite1"]["summary"][arm]["median_query_s"] for l in j3["chr19"])
    w = sum(l["suite1"]["summary"][arm]["median_wall_s"] for l in j3["chr19"])
    rss = max(l["suite1"]["summary"][arm]["median_rss_kib"] for l in j3["chr19"])
    bs = sum(l["builds"][bk].get("build_s", l["builds"][bk].get("sparsify_s", 0) + l["builds"]["pf2_dense"]["build_s"]) for l in j3["chr19"])
    br = max(l["builds"][bk].get("build_rss_kib", max(l["builds"][bk].get("sparsify_rss_kib", 0), l["builds"]["pf2_dense"]["build_rss_kib"])) for l in j3["chr19"])
    print(f"CHR19 {arm:16s}: build={bs:5.2f}s/{br/1024:5.1f}MiB disk={disk/1048576:6.2f}MiB load={load:6.2f}ms q={q:.3f}s wall={w:.3f}s max_rss={rss/1024:5.1f}MiB")

print("\nMHC SCALING N=10..460:")
for e in j2["series"]:
    N = e["N"]
    bc, bd, bm, br, bp = e["builds"]["clmt"], e["builds"]["cdc"], e["builds"]["move_move"], e["builds"]["move_rlzsa"], e["builds"]["pf2_dense"]
    sc = e["suite1"]["clmt_decoded"]
    sp = e["suite1"]["pf2_dense"]
    sm = e["suite1"]["move_move"]
    sr = e["suite1"]["move_rlzsa"]
    s2 = e["suite2"]["step1"]["summary"]
    s2m = e["suite2"]["minw4"]["summary"]
    print(f"N={N:3d} ({e['total_bp']/1e6:6.1f}Mbp): CLMT={sc['deployed_bytes']/1048576:6.2f}MiB({bc['tiles']:,}t,{bc['origins']/N:,.0f}o/h,{bc['build_s']:.1f}s,{bc['build_rss_kib']/1024:.0f}MiB,S1={sc['median_wall_s']:.2f}s/{sc['median_rss_kib']/1024:.0f}MiB) | "
          f"PF2={sp['deployed_bytes']/1048576:7.2f}MiB(ct={bp['ctable_bytes']/1048576:.1f},{bp['occs_per_hap']:,.0f}o/h,{bp['build_s']:.1f}s,{bp['build_rss_kib']/1024:.0f}MiB,S1={sp['median_wall_s']:.2f}s/{sp['median_rss_kib']/1024:.0f}MiB) | "
          f"Mv={sm['deployed_bytes']/1048576:5.2f}MiB(S1={sm['median_wall_s']:.2f}s) Rlz={sr['deployed_bytes']/1048576:6.2f}MiB(S1={sr['median_wall_s']:.2f}s) | "
          f"S2_s1: CLMT={s2['CLMT_tile_chain']['median_s']:.2f}s({s2['CLMT_tile_chain']['weighted_proj_ratio']:.2f}x) vs PF2={s2['PF2_unitig_chain']['median_s']:.2f}s({s2['PF2_unitig_chain']['weighted_proj_ratio']:.2f}x) | "
          f"S2_m4: CLMT={s2m['CLMT_tile_chain']['median_s']:.2f}s vs PF2={s2m['PF2_unitig_chain']['median_s']:.2f}s")

print("\nMHC N=460 FULL SUITE 1:")
m460 = j2["series"][-1]
for arm, s in m460["suite1"].items():
    bk = {"clmt_packed":"clmt","clmt_decoded":"clmt","cdc_packed":"cdc","cdc_decoded":"cdc","move_rlzsa":"move_rlzsa","move_move":"move_move","pf2_dense":"pf2_dense"}[arm]
    b = m460["builds"][bk]
    print(f"MHC460 {arm:16s}: build={b['build_s']:7.2f}s/{b['build_rss_kib']/1024:7.1f}MiB disk={s['deployed_bytes']/1048576:7.2f}MiB load={s['median_load_ms']:7.2f}ms q={s['median_query_s']:.3f}s wall={s['median_wall_s']:.3f}s rss={s['median_rss_kib']/1024:6.1f}MiB")

print("\n=== TABLE 3: SUITE 2 BEST-OF-RADIX-OR-HASH ===")
for wk, d in j3b["part_a_agg_fairness"]["hla"].items():
    for arm in ["CLMT_tile_chain","CDC_tile_chain","REG47_tile_chain","PF2_unitig_chain"]:
        sr, sh = d["radix"]["summary"][arm], d["hash"]["summary"][arm]
        print(f"{wk:14s} {arm:17s}: rad={sr['median_s']:6.3f}s(l={sr['median_lookup_chain_s']:.3f},p={sr['median_project_s']:.3f},a={sr['median_agg_s']:.3f}) hsh={sh['median_s']:6.3f}s(a={sh['median_agg_s']:.3f}) def={sr['deferred_proj']:,} rho={sr['rho']:.2f}x")

print("\nMHC N=50 RADIX vs HASH:")
for wk, d in j3b["part_a_agg_fairness"]["mhc_n50"].items():
    for arm in ["CLMT_tile_chain","CDC_tile_chain","PF2_unitig_chain"]:
        sr, sh = d["radix"][arm], d["hash"][arm]
        print(f"{wk:14s} {arm:17s}: rad={sr['median_s']:6.3f}s(l={sr['median_lookup_chain_s']:.3f},p={sr['median_project_s']:.3f},a={sr['median_agg_s']:.3f}) hsh={sh['median_s']:6.3f}s(a={sh['median_agg_s']:.3f}) def={sr['deferred_proj']:,} rho={sr['rho']:.2f}x")

print("\nCHR19 10-LOCUS RADIX vs HASH (step=1):")
for arm in ["CLMT_tile_chain","CDC_tile_chain","REG47_tile_chain","PF2_unitig_chain"]:
    tr = sum(x["radix"][arm]["median_s"] for x in j3b["part_a_agg_fairness"]["chr19_step1"])
    th = sum(x["hash"][arm]["median_s"] for x in j3b["part_a_agg_fairness"]["chr19_step1"])
    tl = sum(x["radix"][arm]["median_lookup_chain_s"] for x in j3b["part_a_agg_fairness"]["chr19_step1"])
    tp = sum(x["radix"][arm]["median_project_s"] for x in j3b["part_a_agg_fairness"]["chr19_step1"])
    ta_r = sum(x["radix"][arm]["median_agg_s"] for x in j3b["part_a_agg_fairness"]["chr19_step1"])
    ta_h = sum(x["hash"][arm]["median_agg_s"] for x in j3b["part_a_agg_fairness"]["chr19_step1"])
    dp = sum(x["radix"][arm]["direct_proj"] for x in j3b["part_a_agg_fairness"]["chr19_step1"])
    fp = sum(x["radix"][arm]["deferred_proj"] for x in j3b["part_a_agg_fairness"]["chr19_step1"])
    print(f"chr19_s1 {arm:17s}: rad={tr:.3f}s(l={tl:.3f},p={tp:.3f},a={ta_r:.3f}) hsh={th:.3f}s(a={ta_h:.3f}) def={fp:,} rho={dp/fp:.2f}x")
