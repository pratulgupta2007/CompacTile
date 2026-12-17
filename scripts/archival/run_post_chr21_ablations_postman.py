#!/usr/bin/env python3
"""
Stage 3 — Complete Post-chr21 Ablations, Multi-Chromosome Test & Unified w=13/inline-flanks Suite
(Strictly Sequential on Postman, pinned CPU 0 except explicit Block 2 multi-core test):
  - Recompiles bench_v2, bench_clade, ablate_cdbg_claderuns, bench_multicore_clade fresh
    (both CLMT_clade and CLMT_flat share identical inline_flanks_w4 Layer 2!).
  Block 1: 2x2 Factorial Ablation {cDBG, CLMT} x {Flat, CladeRuns} (HLA k=15/31, MHC N=100 k=31, MHC N=460 k=15)
           including full PF2_dict+L3 and piscem_sshash_dict+L3 accounting.
  Block 2: Multi-Core 1/4/8-Thread Shared-Index Scaling on MHC N=460 k=15 (CLMT_clade vs CLMT_flat vs PF2_dense).
  Block 3: Unified k=31, w=13 (m=19 matching piscem) sweep across MHC N=10..460, HLA 3.66,
           chr17q21 & chr8p23 (CLMT_clade vs CDC_clade native & majority-oriented), and 10 shuffled chr19.
  Block 4: Multi-Chromosome 4-Chromosome Composite Index (chr21 + MHC + chr8p23 + chr17q21 x 100 haps = 400 records)
           verifying unsupervised n_clusters discovery, <2% cross-chromosome overhead, and LOCATE_VERIFY=PASS.
  Block 5: Layer-3 Internal Ablation on MHC N=460 k=15:
           W_anchor in {1024, 2048, 4096, 8192, 16384} + LD clade ordering (ld=1) vs Input order (ld=0).
  Block 6: Clean single-binary k=15 (inline_flanks_w4 on BOTH CLMT_clade & CLMT_flat) Locate/Count/Absent
           + ALL 4 voting regimes (uncapped & capped step1/minw4) on MHC N=460 & HLA 3.66.
"""
from pathlib import Path
import json, os, random, re, subprocess, sys, time

HOME = Path.home()
V2 = HOME / "tesslocate_v2"
BUILD = V2 / "build"
SRC = V2 / "src"
WORK = V2 / "work_v2" / "post_ablations"
WORK.mkdir(parents=True, exist_ok=True)
OUT_JSON = V2 / "results" / "post_chr21_ablations.json"
OUT_JSON.parent.mkdir(parents=True, exist_ok=True)

PF2_LIB = BUILD / "libpufferfish_fair.a"
MEASURE = BUILD / "measure"
RSS_TMP = WORK / ".rss"
BENCH_CLADE = BUILD / "bench_clade"
BENCH_V2 = BUILD / "bench_v2"
ABLATE_BIN = BUILD / "ablate_cdbg_claderuns"
MC_BIN = BUILD / "bench_multicore_clade"

def sh(cmd, check=True):
    print(f"+ {cmd}", flush=True)
    p = subprocess.run(cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if p.stdout: print(p.stdout.rstrip(), flush=True)
    if p.stderr: print(p.stderr.rstrip(), file=sys.stderr, flush=True)
    if check and p.returncode != 0:
        raise RuntimeError(f"Failed ({p.returncode}): {cmd}")
    return p

def parse_kv(line):
    d = {}
    for tok in line.split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            try: d[k] = int(v)
            except ValueError:
                try: d[k] = float(v)
                except ValueError: d[k] = v
    return d

def parse_locate(out):
    d = {"verify": None, "tasks": {}}
    for ln in out.splitlines():
        if ln.startswith("LOCATE_VERIFY="): d["verify"] = parse_kv(ln)
        elif ln.startswith("LOCATE_SUMMARY "):
            kv = parse_kv(ln[len("LOCATE_SUMMARY "):])
            d["tasks"].setdefault(kv.pop("task"), {})[kv.pop("arm")] = kv
    return d

def parse_voting(out):
    d = {"verify": None, "cap_stats": None, "arms": {}, "best": {}}
    for ln in out.splitlines():
        if ln.startswith("SEED_CAP_STATS "): d["cap_stats"] = parse_kv(ln[len("SEED_CAP_STATS "):])
        elif ln.startswith("ELEMENTWISE_VERIFY="): d["verify"] = parse_kv(ln)
        elif ln.startswith("VOTE_SUMMARY "):
            kv = parse_kv(ln[len("VOTE_SUMMARY "):])
            agg = kv.pop("agg"); arm = kv.pop("arm")
            d["arms"].setdefault(arm, {})[agg] = kv
    for arm, aggs in d["arms"].items():
        ba, br = min(aggs.items(), key=lambda x: x[1]["median_s"])
        d["best"][arm] = {"best_agg": ba, "median_s": br["median_s"],
                          "lookup_s": br["lookup_s"], "project_s": br["project_s"], "agg_s": br["agg_s"],
                          "direct": br["direct"], "deferred": br["deferred"], "rho": br["rho"], "digest": br["digest"]}
    return d

def build_clade(mode, out_p, ref_p, k, w, param, W_anc=4096, ld=1):
    p = sh(f"taskset -c 0 {MEASURE} {RSS_TMP} {BENCH_CLADE} build {mode} {out_p} {ref_p} {k} {w} {param} {W_anc} {ld}")
    kv = {}
    for ln in p.stdout.splitlines():
        if ln.startswith("CLADE_BUILD "): kv = parse_kv(ln[len("CLADE_BUILD "):])
    kv["disk_bytes"] = out_p.stat().st_size
    kv["disk_mib"] = round(kv["disk_bytes"] / 1048576.0, 4)
    kv["build_peak_rss_mib"] = round(int(RSS_TMP.read_text().strip().split()[-1]) / 1024.0, 3) if RSS_TMP.exists() else None
    return kv

def measure_rss(arm, path, k, q_p, packed=False):
    fl = " --packed" if packed else ""
    p = sh(f"taskset -c 0 {MEASURE} {RSS_TMP} {BENCH_CLADE} rss {arm} {path} {k} {q_p}{fl}")
    kv = {}
    for ln in p.stdout.splitlines():
        if ln.startswith("RSS_RUN "): kv = parse_kv(ln[len("RSS_RUN "):])
    kv["peak_rss_mib"] = round(int(RSS_TMP.read_text().strip().split()[-1]) / 1024.0, 3) if RSS_TMP.exists() else None
    return kv

def main():
    t0 = time.monotonic()
    print("=== Compiling fresh bench_v2, bench_clade, ablate_cdbg_claderuns, bench_multicore_clade ===", flush=True)
    sh(f"g++ -O3 -march=native -std=c++20 -I{SRC} {SRC}/bench_v2.cpp {PF2_LIB} -lpthread -ldl -lm -o {BENCH_V2}")
    sh(f"g++ -O3 -march=native -std=c++20 -I{SRC} {SRC}/bench_clade.cpp {PF2_LIB} -lpthread -ldl -lm -o {BENCH_CLADE}")
    sh(f"g++ -O3 -march=native -std=c++20 -I{SRC} {SRC}/ablate_cdbg_claderuns.cpp {PF2_LIB} -lpthread -ldl -lm -o {ABLATE_BIN}")
    sh(f"g++ -O3 -march=native -std=c++20 -I{SRC} {SRC}/bench_multicore_clade.cpp {PF2_LIB} -lpthread -ldl -lm -o {MC_BIN}")

    # Load piscem SSHash dict sizes from u2_v2_k31.json if available for exact 2x2 totals
    piscem_dict_mib = {}
    u2_json = V2 / "results" / "u2_v2_k31.json"
    if u2_json.exists():
        u2d = json.loads(u2_json.read_text())
        for lab, rec in u2d.get("piscem_sshash", {}).items():
            if "files" in rec:
                dict_b = sum(v for fn, v in rec["files"].items() if not fn.endswith(".ctab") and not fn.endswith(".ectab"))
                piscem_dict_mib[lab] = round(dict_b / 1048576.0, 4)

    res = json.loads(OUT_JSON.read_text()) if OUT_JSON.exists() else {
        "meta": {"host": os.uname().nodename, "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())},
        "cdbg_claderuns_ablation": {},
        "multicore_mhc_N460_k15": {},
        "unified_k31_w13": {},
        "multi_chromosome_4chr": {},
        "layer3_internal_ablation": {},
        "unified_k15_inline_flanks": {},
    }

    hla_ref = HOME / "postman_unified_20261213" / "HLA_inputs" / "ref.fa"
    hla_fq = V2 / "data" / "hla_balanced" / "balanced_2000.fq"
    mhc_fq = V2 / "work_mhc" / "mhc_holdout_2k.fq"
    mhc_q15 = V2 / "work_mhc" / "mhc_holdout_50k.queries"
    abs_15 = V2 / "work_v2" / "u1_k15" / "absent_1m_k15.q"
    abs_31 = V2 / "work_v2" / "u2_k31" / "absent_1m_k31.q"

    # =====================================================================
    # BLOCK 1: 2x2 Factorial Ablation {cDBG, CLMT} x {Flat, CladeRuns}
    # =====================================================================
    print("\n================ BLOCK 1: 2x2 cDBG + CladeRuns ABLATION ================", flush=True)
    for label, pf2_dir, ref_fa, k in [
        ("HLA_k15", V2 / "cache_hla" / "pf2_dense", hla_ref, 15),
        ("HLA_k31", V2 / "work_v2" / "u2_k31" / "HLA" / "pf2_dense_k31", hla_ref, 31),
        ("MHC_N100_k31", V2 / "work_v2" / "u2_k31" / "MHC_N100" / "pf2_dense_k31", V2 / "work_mhc" / "N100" / "ref.fa", 31),
        ("MHC_N460_k15", V2 / "work_mhc" / "N460" / "pf2_dense", V2 / "work_mhc" / "N460" / "ref.fa", 15),
    ]:
        if label in res["cdbg_claderuns_ablation"] and "l3_total_mib" in res["cdbg_claderuns_ablation"][label]:
            print(f"  Skipping already-completed {label}", flush=True)
            continue
        if not (pf2_dir / "ctable.bin").exists():
            res["cdbg_claderuns_ablation"][label] = {"skipped": f"missing {pf2_dir}"}
            continue
        p = sh(f"taskset -c 0 {MEASURE} {RSS_TMP} {ABLATE_BIN} {pf2_dir} {ref_fa} {k} 4096")
        kv = {}
        for ln in p.stdout.splitlines():
            if ln.startswith("CDBG_CLADERUNS_VERIFY="): kv = parse_kv(ln)
        kv["peak_rss_mib"] = round(int(RSS_TMP.read_text().strip().split()[-1]) / 1024.0, 3) if RSS_TMP.exists() else None
        if label in piscem_dict_mib:
            kv["piscem_sshash_dict_mib"] = piscem_dict_mib[label]
            kv["piscem_dict_plus_l3_mib"] = round(piscem_dict_mib[label] + kv.get("l3_total_mib", 0.0), 4)
        res["cdbg_claderuns_ablation"][label] = kv
        OUT_JSON.write_text(json.dumps(res, indent=2))

    # =====================================================================
    # BLOCK 2: Multi-Core 1/4/8-Thread Scaling on MHC N=460 k=15
    # =====================================================================
    print("\n================ BLOCK 2: MULTI-CORE 1/4/8-THREAD MHC N=460 k=15 ================", flush=True)
    cl460_15 = V2 / "work_v2" / "clade_prod" / "MHC_N460_clmt_k15.tlv4"
    fl460_15 = V2 / "work_v2" / "u1_k15" / "MHC_N460_clmt_v2.idx"
    pf460_15 = V2 / "work_mhc" / "N460" / "pf2_dense"
    p = sh(f"{MC_BIN} {cl460_15} {fl460_15} {pf460_15} 15 {mhc_q15} {abs_15} 3")
    for ln in p.stdout.splitlines():
        if ln.startswith("MC_SUMMARY "):
            kv = parse_kv(ln[len("MC_SUMMARY "):])
            t = kv.pop("task"); nt = str(kv.pop("threads")); arm = kv.pop("arm")
            res["multicore_mhc_N460_k15"].setdefault(t, {}).setdefault(nt, {})[arm] = kv
    OUT_JSON.write_text(json.dumps(res, indent=2))

    # =====================================================================
    # BLOCK 3: Unified k=31, w=13 (m=19 matching piscem!) Sweep
    # =====================================================================
    print("\n================ BLOCK 3: UNIFIED k=31, w=13 (m=19) SWEEP ================", flush=True)
    u31 = {"mhc_scaling": {}, "hla": {}, "real_inversions": {}, "chr19": {}}
    # 3A: MHC N=10..460 at k=31, w=13
    for N in [10, 25, 50, 100, 200, 460]:
        ref = V2 / "work_mhc" / f"N{N}" / "ref.fa"
        out_f = WORK / f"MHC_N{N}_k31_w13.tlv4"
        b = build_clade("clmt", out_f, ref, 31, 13, 23, 4096, 1)
        b["kib_per_hap"] = round(b["disk_bytes"] / 1024.0 / N, 3)
        rec = {"build": b}
        if N in (100, 460):
            q31 = V2 / "work_v2" / "u2_k31" / f"MHC_N{N}" / "donor_50k_k31.q"
            rec["rss_decoded"] = measure_rss("clade", out_f, 31, q31, False)
            rec["rss_packed"] = measure_rss("clade", out_f, 31, q31, True)
            fl_w13 = WORK / f"MHC_N{N}_flat_k31_w13.idx"
            sh(f"taskset -c 0 {BENCH_V2} build clmt {fl_w13} {ref} 31 13 23")
            pf_p = str(V2 / "work_v2" / "u2_k31" / "MHC_N100" / "pf2_dense_k31") if N == 100 else "none"
            p_loc = sh(f"taskset -c 0 {BENCH_CLADE} locate {out_f} {fl_w13} {pf_p} 31 3 {q31} {abs_31}")
            rec["locate"] = parse_locate(p_loc.stdout)
            rec["voting"] = {}
            for vlab, step, cap in [("step1_none", 1, 0), ("step1_2xN", 1, 2*N), ("minw4_none", -4, 0), ("minw4_2xN", -4, 2*N)]:
                cf = f" --seed-cap {cap}" if cap > 0 else ""
                p_v = sh(f"taskset -c 0 {BENCH_CLADE} voting {out_f} {fl_w13} {pf_p} 31 {step} 2000 3 {mhc_fq}{cf}")
                rec["voting"][vlab] = parse_voting(p_v.stdout)
            fl_w13.unlink(missing_ok=True)
        if N != 100:
            out_f.unlink(missing_ok=True) # Keep N=100 tlv4 size for Block 4 comparison
        u31["mhc_scaling"][f"N{N}"] = rec
        res["unified_k31_w13"] = u31
        OUT_JSON.write_text(json.dumps(res, indent=2))

    # 3B: HLA 3.66 at k=31, w=13
    hla_w13 = WORK / "HLA_k31_w13.tlv4"
    hla_fl_w13 = WORK / "HLA_flat_k31_w13.idx"
    hla_q31 = V2 / "work_v2" / "u2_k31" / "HLA" / "donor_50k_k31.q"
    hla_pf31 = V2 / "work_v2" / "u2_k31" / "HLA" / "pf2_dense_k31"
    b_h = build_clade("clmt", hla_w13, hla_ref, 31, 13, 23, 4096, 1)
    sh(f"taskset -c 0 {BENCH_V2} build clmt {hla_fl_w13} {hla_ref} 31 13 23")
    u31["hla"] = {
        "build": b_h,
        "rss_decoded": measure_rss("clade", hla_w13, 31, hla_q31, False),
        "rss_packed": measure_rss("clade", hla_w13, 31, hla_q31, True),
        "locate": parse_locate(sh(f"taskset -c 0 {BENCH_CLADE} locate {hla_w13} {hla_fl_w13} {hla_pf31} 31 3 {hla_q31} {abs_31}").stdout),
        "voting": {
            vlab: parse_voting(sh(f"taskset -c 0 {BENCH_CLADE} voting {hla_w13} {hla_fl_w13} {hla_pf31} 31 {step} 2000 3 {hla_fq}" + (f" --seed-cap {cap}" if cap else "")).stdout)
            for vlab, step, cap in [("step1_none", 1, 0), ("step1_abs5000", 1, 5000), ("minw4_none", -4, 0), ("minw4_abs5000", -4, 5000)]
        },
    }
    hla_w13.unlink(missing_ok=True); hla_fl_w13.unlink(missing_ok=True)
    res["unified_k31_w13"] = u31
    OUT_JSON.write_text(json.dumps(res, indent=2))

    # 3C: Real inversions chr17q21 & chr8p23 at BOTH k=15 w=4 AND k=31 w=13 (with dual-strand anchor lookup!)
    rc_tbl = str.maketrans("ACGTacgt", "TGCAtgca")
    for locus in ["chr17q21_MAPT", "chr8p23_inv"]:
        ref = V2 / "work_u3_inv" / locus / "native.fa"
        maj = WORK / f"{locus}_maj.fa"
        with open(ref) as fin, open(maj, "w") as fout:
            hdr, chs = None, []
            def fl():
                if hdr is None: return
                s = "".join(chs)
                mp = re.search(r"p=(\d+)\s+m=(\d+)", hdr)
                if mp and int(mp.group(2)) > int(mp.group(1)): s = s.translate(rc_tbl)[::-1]
                fout.write(hdr + "\n" + s + "\n")
            for ln in fin:
                if ln.startswith(">"): fl(); hdr = ln.strip(); chs = []
                else: chs.append(ln.strip())
            fl()
        u31["real_inversions"][locus] = {}
        for kk, ww in [(15, 4), (31, 13)]:
            cl_f = WORK / f"{locus}_clmt_k{kk}_w{ww}.tlv4"
            cn_f = WORK / f"{locus}_cdc_nat_k{kk}_w{ww}.tlv4"
            cm_f = WORK / f"{locus}_cdc_maj_k{kk}_w{ww}.tlv4"
            u31["real_inversions"][locus][f"k{kk}_w{ww}"] = {
                "clmt_clade": build_clade("clmt", cl_f, ref, kk, ww, 23, 4096, 1),
                "cdc_clade_native": build_clade("cdc", cn_f, ref, kk, ww, 32, 4096, 1),
                "cdc_clade_majority_orient": build_clade("cdc", cm_f, maj, kk, ww, 32, 4096, 1),
            }
            for fp in (cl_f, cn_f, cm_f): fp.unlink(missing_ok=True)
        maj.unlink(missing_ok=True)
    res["unified_k31_w13"] = u31
    OUT_JSON.write_text(json.dumps(res, indent=2))

    # 3D: 10 shuffled chr19 loci: CLMT_clade at k=15 w=4 AND k=31 w=13
    c19_root = V2 / "data" / "chr19_shuffled"
    loci_dirs = sorted([d for d in c19_root.iterdir() if d.is_dir() and (d / "ref.fa").exists()])
    for k, w in [(15, 4), (31, 13)]:
        tot_b = 0; tot_s = 0.0; per_l = {}
        for ld in loci_dirs:
            cf = WORK / f"{ld.name}_k{k}_w{w}.tlv4"
            b = build_clade("clmt", cf, ld / "ref.fa", k, w, 23, 4096, 1)
            tot_b += b["disk_bytes"]; tot_s += b["total_build_s"]
            per_l[ld.name] = {"bytes": b["disk_bytes"], "M_anc": b["M_anc"], "build_s": b["total_build_s"]}
            cf.unlink(missing_ok=True)
        u31["chr19"][f"k{k}_w{w}"] = {"n_loci": len(loci_dirs), "pooled_clade_mib": round(tot_b / 1048576.0, 4),
                                      "pooled_build_s": round(tot_s, 4), "loci": per_l}
    res["unified_k31_w13"] = u31
    OUT_JSON.write_text(json.dumps(res, indent=2))

    # =====================================================================
    # BLOCK 4: Multi-Chromosome 4-Chromosome Composite Index Test!
    #   Concatenates 4 distinct human chromosomes (chr21 + MHC + chr8p23 + chr17q21 x 100 haps = 400 records)
    #   into ONE FASTA, builds ONE k=31 w=13 TLV4 index, checks unsupervised n_clusters & <2% overhead!
    # =====================================================================
    print("\n================ BLOCK 4: 4-CHROMOSOME COMPOSITE MULTI-LOCUS INDEX (k=31, w=13) ================", flush=True)
    comp_fa = WORK / "multi_4chr_N100.fa"
    comp_q = WORK / "multi_4chr_q20k_k31.q"
    sources = [
        ("chr21", V2 / "work_v2" / "chr21_full" / "chr21_N100.fa", 100),
        ("MHC_chr6", V2 / "work_mhc" / "N100" / "ref.fa", 100),
        ("chr8p23", V2 / "work_u3_inv" / "chr8p23_inv" / "native.fa", 100),
        ("chr17q21", V2 / "work_u3_inv" / "chr17q21_MAPT" / "native.fa", 100),
    ]
    indiv_sum_bytes = 0
    indiv_sizes = {}
    sample_seqs = []
    tot_bp_comp = 0
    with comp_fa.open("w") as fout:
        for tag, spath, lim in sources:
            sub_fa = WORK / f"sub_{tag}_N100.fa"
            cnt = 0; cur_h = None; cur_s = []
            with spath.open() as fin, sub_fa.open("w") as sfu:
                def flush_rec():
                    nonlocal cnt, tot_bp_comp
                    if cur_h is None or cnt >= lim: return
                    s = "".join(cur_s)
                    fout.write(f">{tag}_{cnt}\n{s}\n")
                    sfu.write(f">{tag}_{cnt}\n{s}\n")
                    if cnt == 0: sample_seqs.append(s)
                    tot_bp_comp += len(s); cnt += 1
                for ln in fin:
                    if ln.startswith(">"):
                        flush_rec()
                        if cnt >= lim: break
                        cur_h = ln.strip(); cur_s = []
                    else:
                        cur_s.append(ln.strip())
                flush_rec()
            # Build individual TLV4 for exact sum-of-parts comparison
            ind_f = WORK / f"ind_{tag}_k31_w13.tlv4"
            bi = build_clade("clmt", ind_f, sub_fa, 31, 13, 23, 4096, 1)
            indiv_sizes[tag] = {"disk_bytes": bi["disk_bytes"], "disk_mib": bi["disk_mib"], "M_anc": bi["M_anc"]}
            indiv_sum_bytes += bi["disk_bytes"]
            ind_f.unlink(missing_ok=True); sub_fa.unlink(missing_ok=True)

    # Sample 20,000 mixed-chromosome 31-mers (5,000 per chromosome)
    rng = random.Random(20261215)
    qs_comp = []
    for s in sample_seqs:
        for _ in range(5000):
            pos = rng.randrange(0, len(s) - 31)
            qs_comp.append(s[pos : pos + 31])
    comp_q.write_text("\n".join(qs_comp) + "\n")

    comp_tlv4 = WORK / "multi_4chr_k31_w13.tlv4"
    comp_flat = WORK / "multi_4chr_flat_k31_w13.idx"
    bc_comp = build_clade("clmt", comp_tlv4, comp_fa, 31, 13, 23, 4096, 1)
    sh(f"taskset -c 0 {BENCH_V2} build clmt {comp_flat} {comp_fa} 31 13 23")
    loc_comp = parse_locate(sh(f"taskset -c 0 {BENCH_CLADE} locate {comp_tlv4} {comp_flat} none 31 2 {comp_q} none").stdout)
    res["multi_chromosome_4chr"] = {
        "n_true_chromosomes": 4,
        "n_records": 400,
        "total_bp": tot_bp_comp,
        "composite_build": bc_comp,
        "composite_flat_mib": round(comp_flat.stat().st_size / 1048576.0, 4),
        "sum_of_individual_mib": round(indiv_sum_bytes / 1048576.0, 4),
        "overhead_vs_sum_pct": round(100.0 * (bc_comp["disk_bytes"] / indiv_sum_bytes - 1.0), 3),
        "individual_loci": indiv_sizes,
        "locate": loc_comp,
    }
    for fp in (comp_fa, comp_q, comp_tlv4, comp_flat, WORK / "MHC_N100_k31_w13.tlv4"):
        fp.unlink(missing_ok=True)
    OUT_JSON.write_text(json.dumps(res, indent=2))

    # =====================================================================
    # BLOCK 5: Layer-3 Internal Ablations on MHC N=460 k=15
    #   (a) W_anchor sweep {1024, 2048, 4096, 8192, 16384}
    #   (b) LD clade ordering (ld=1) vs Input haplotype order (ld=0)
    # =====================================================================
    print("\n================ BLOCK 5: LAYER-3 INTERNAL ABLATIONS (W_anchor & LD-order) ================", flush=True)
    mhc460_ref = V2 / "work_mhc" / "N460" / "ref.fa"
    l3_ab = {"W_anchor_sweep": {}, "ld_vs_input": {}}
    for W_a in [1024, 2048, 4096, 8192, 16384]:
        tf = WORK / f"mhc460_W{W_a}.tlv4"
        b = build_clade("clmt", tf, mhc460_ref, 15, 4, 23, W_a, 1)
        loc = parse_locate(sh(f"taskset -c 0 {BENCH_CLADE} locate {tf} {fl460_15} none 15 2 {mhc_q15} none").stdout)
        l3_ab["W_anchor_sweep"][str(W_a)] = {"build": b, "locate_tasks": loc["tasks"]}
        tf.unlink(missing_ok=True)
    tf_nold = WORK / "mhc460_W4096_nold.tlv4"
    b_nold = build_clade("clmt", tf_nold, mhc460_ref, 15, 4, 23, 4096, 0)
    loc_nold = parse_locate(sh(f"taskset -c 0 {BENCH_CLADE} locate {tf_nold} {fl460_15} none 15 2 {mhc_q15} none").stdout)
    l3_ab["ld_vs_input"]["ld_1"] = l3_ab["W_anchor_sweep"]["4096"]
    l3_ab["ld_vs_input"]["ld_0_input_order"] = {"build": b_nold, "locate_tasks": loc_nold["tasks"]}
    tf_nold.unlink(missing_ok=True)
    res["layer3_internal_ablation"] = l3_ab
    OUT_JSON.write_text(json.dumps(res, indent=2))

    # =====================================================================
    # BLOCK 6: Clean Single-Binary k=15 (inline_flanks_w4 on BOTH CLMT_clade & CLMT_flat)
    #   Locate/Count/Absent + ALL 4 voting regimes (uncapped & capped) on MHC N=460 & HLA 3.66
    # =====================================================================
    print("\n================ BLOCK 6: UNIFIED SINGLE-BINARY k=15 (inline_flanks_w4) ================", flush=True)
    for label, cl_i, fl_i, pf_i, q_i, fq_i, cap_val in [
        ("MHC_N460_k15", cl460_15, fl460_15, pf460_15, mhc_q15, mhc_fq, 920),
        ("HLA_k15",
         V2 / "work_v2" / "clade_prod" / "HLA_clmt_k15.tlv4",
         V2 / "work_v2" / "u1_k15" / "HLA_clmt_v2.idx",
         V2 / "cache_hla" / "pf2_dense",
         V2 / "work_v2" / "u1_k15" / "hla_50k_k15.q", hla_fq, 5000),
    ]:
        loc_d = parse_locate(sh(f"taskset -c 0 {BENCH_CLADE} locate {cl_i} {fl_i} {pf_i} 15 3 {q_i} {abs_15}").stdout)
        vot_d = {}
        for vlab, step, cap in [("step1_none", 1, 0), ("step1_capped", 1, cap_val), ("minw4_none", -4, 0), ("minw4_capped", -4, cap_val)]:
            cf = f" --seed-cap {cap}" if cap > 0 else ""
            vot_d[vlab] = parse_voting(sh(f"taskset -c 0 {BENCH_CLADE} voting {cl_i} {fl_i} {pf_i} 15 {step} 2000 3 {fq_i}{cf}").stdout)
        res["unified_k15_inline_flanks"][label] = {"locate": loc_d, "voting": vot_d}
        OUT_JSON.write_text(json.dumps(res, indent=2))

    res["meta"]["total_wall_s"] = round(time.monotonic() - t0, 2)
    OUT_JSON.write_text(json.dumps(res, indent=2))
    print(f"\n=== ALL STAGE 3 POST-CHR21 ABLATIONS COMPLETE in {res['meta']['total_wall_s']}s ===", flush=True)

if __name__ == "__main__":
    main()
