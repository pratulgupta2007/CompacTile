#!/usr/bin/env python3
"""
Production bare-metal Postman suite for CladeIndexV2 (TLV4) — Move 1.
Runs strictly sequentially pinned to CPU 0 (taskset -c 0), measuring:
  - True serialized TLV4 disk bytes (os.path.getsize)
  - Build wall time & build peak RSS (/usr/bin/time -v)
  - Standalone serving peak RSS (decoded & --packed)
  - Co-rotated Locate (sorted & unsorted), Count, and 1M Verified-Absent
  - Co-rotated Exact Deferred Diagonal Voting (step=1 & min_w4, uncapped & capped,
    radix / hash / stream, 100% elementwise verified)
Across:
  Block A: MHC N=10, 25, 50, 100, 200, 460 (k=15, w=4, r=23) + N=460 Locate/Voting vs CLMT_flat & PF2_dense
  Block B: MHC N=100 & N=460 (k=31, w=8, r=23) + Locate/Voting (N=100 vs CLMT_flat & PF2_dense; N=460 vs CLMT_flat)
  Block C: HLA 3.66 (k=15 & k=31) + Locate/Voting vs CLMT_flat & PF2_dense
  Block D: Real HPRC v2.1 native inversion loci chr17q21.31 MAPT & chr8p23.1 (k=15 & k=31)
           + Move-r locate-move on chr8p23.1
"""
import json, os, re, subprocess, sys, time
from pathlib import Path

HOME = Path.home()
V2 = HOME / "tesslocate_v2"
BUILD = V2 / "build"
WORK = V2 / "work_v2" / "clade_prod"
WORK.mkdir(parents=True, exist_ok=True)
OUT_JSON = V2 / "results" / "clade_production_postman.json"
OUT_JSON.parent.mkdir(parents=True, exist_ok=True)

BENCH_CLADE = BUILD / "bench_clade"
SERVE_PACKED = BUILD / "serve_packed"
MEASURE = BUILD / "measure"
PF2_LIB = BUILD / "libpufferfish_fair.a"
SRC_DIR = V2 / "src"
RSS_TMP = WORK / ".rss"

def sh(cmd, check=True):
    print(f"+ {cmd}", flush=True)
    p = subprocess.run(cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if p.stdout:
        print(p.stdout.rstrip(), flush=True)
    if p.stderr:
        print(p.stderr.rstrip(), file=sys.stderr, flush=True)
    if check and p.returncode != 0:
        raise RuntimeError(f"Command failed ({p.returncode}): {cmd}")
    return p

def run_timed(cmd):
    """Run pinned to core 0 with ~/tesslocate_v2/build/measure to capture exact peak RSS (KiB)."""
    t0 = time.monotonic()
    p = sh(f"taskset -c 0 {MEASURE} {RSS_TMP} {cmd}")
    wall = time.monotonic() - t0
    rss_kb = int(RSS_TMP.read_text().strip().split()[-1]) if RSS_TMP.exists() else None
    return p.stdout, p.stderr, wall, rss_kb

def parse_kv(line):
    d = {}
    for tok in line.split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            try:
                d[k] = int(v)
            except ValueError:
                try:
                    d[k] = float(v)
                except ValueError:
                    d[k] = v
    return d

def parse_build_out(out, path, rss_kb, wall):
    rec = {}
    for line in out.splitlines():
        if line.startswith("CLADE_BUILD "):
            rec = parse_kv(line[len("CLADE_BUILD "):])
    rec["disk_bytes"] = os.path.getsize(path)
    rec["disk_mib"] = round(rec["disk_bytes"] / 1048576.0, 4)
    rec["build_peak_rss_mib"] = round(rss_kb / 1024.0, 3) if rss_kb is not None else None
    rec["wall_s"] = round(wall, 4)
    return rec

def parse_rss_out(out, rss_kb):
    rec = {}
    for line in out.splitlines():
        if line.startswith("RSS_RUN "):
            rec = parse_kv(line[len("RSS_RUN "):])
    rec["peak_rss_mib"] = round(rss_kb / 1024.0, 3) if rss_kb is not None else None
    return rec

def parse_locate_out(out):
    res = {"verify": None, "tasks": {}}
    for line in out.splitlines():
        if line.startswith("LOCATE_VERIFY="):
            res["verify"] = parse_kv(line)
        elif line.startswith("LOCATE_SUMMARY "):
            kv = parse_kv(line[len("LOCATE_SUMMARY "):])
            t = kv.pop("task")
            a = kv.pop("arm")
            res["tasks"].setdefault(t, {})[a] = kv
    return res

def parse_voting_out(out):
    res = {"verify": None, "cap_stats": None, "arms": {}}
    for line in out.splitlines():
        if line.startswith("SEED_CAP_STATS "):
            res["cap_stats"] = parse_kv(line[len("SEED_CAP_STATS "):])
        elif line.startswith("ELEMENTWISE_VERIFY="):
            res["verify"] = parse_kv(line)
        elif line.startswith("VOTE_SUMMARY "):
            kv = parse_kv(line[len("VOTE_SUMMARY "):])
            agg = kv.pop("agg")
            arm = kv.pop("arm")
            res["arms"].setdefault(arm, {})[agg] = kv
    # Also compute best_agg per arm
    best = {}
    for arm, aggs in res["arms"].items():
        b_agg, b_rec = min(aggs.items(), key=lambda x: x[1]["median_s"])
        best[arm] = {"best_agg": b_agg, "median_s": b_rec["median_s"],
                     "lookup_s": b_rec["lookup_s"], "project_s": b_rec["project_s"], "agg_s": b_rec["agg_s"],
                     "direct": b_rec["direct"], "deferred": b_rec["deferred"], "rho": b_rec["rho"],
                     "digest": b_rec["digest"]}
    res["best"] = best
    return res

def compile_bench():
    print("=== Compiling bench_clade with libpufferfish_fair.a ===", flush=True)
    sh(f"g++ -O3 -march=native -std=c++20 -I{SRC_DIR} {SRC_DIR}/bench_clade.cpp {PF2_LIB} -lpthread -ldl -lm -o {BENCH_CLADE}")

def measure_rss(arm, path, k, q_path, packed=False):
    flag = " --packed" if packed else ""
    out, _, _, rss_kb = run_timed(f"{BENCH_CLADE} rss {arm} {path} {k} {q_path}{flag}")
    return parse_rss_out(out, rss_kb)

def main():
    t_start = time.monotonic()
    compile_bench()

    results = {
        "meta": {
            "host": os.uname().nodename,
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "W_anchor": 4096,
            "clmt_r": 23,
        },
        "mhc_k15_scaling": {},
        "mhc_k15_N460": {},
        "mhc_k31": {},
        "hla": {},
        "real_inversions": {},
    }

    mhc_q15 = V2 / "work_mhc" / "mhc_holdout_50k.queries"
    mhc_fq = V2 / "work_mhc" / "mhc_holdout_2k.fq"
    abs_15 = V2 / "work_v2" / "u1_k15" / "absent_1m_k15.q"
    abs_31 = V2 / "work_v2" / "u2_k31" / "absent_1m_k31.q"

    # =====================================================================
    # BLOCK A: MHC N=10..460 at k=15, w=4, r=23
    # =====================================================================
    print("\n================ BLOCK A: MHC k=15 SCALING (N=10..460) ================", flush=True)
    for N in [10, 25, 50, 100, 200, 460]:
        ref = V2 / "work_mhc" / f"N{N}" / "ref.fa"
        tlv4 = WORK / f"MHC_N{N}_clmt_k15.tlv4"
        out, _, wall, rss_kb = run_timed(f"{BENCH_CLADE} build clmt {tlv4} {ref} 15 4 23 4096")
        b = parse_build_out(out, tlv4, rss_kb, wall)
        b["kib_per_hap"] = round(b["disk_bytes"] / 1024.0 / N, 3)
        rss_dec = measure_rss("clade", tlv4, 15, mhc_q15, packed=False)
        rss_pk = measure_rss("clade", tlv4, 15, mhc_q15, packed=True)
        results["mhc_k15_scaling"][f"N{N}"] = {
            "build": b,
            "rss_decoded": rss_dec,
            "rss_packed": rss_pk,
        }
        # Save checkpoint after each N
        OUT_JSON.write_text(json.dumps(results, indent=2))

    # MHC N=460 k=15 full Locate + Voting vs CLMT_flat & PF2_dense
    print("\n================ BLOCK A2: MHC N=460 k=15 LOCATE + VOTING ================", flush=True)
    mhc460_clade15 = WORK / "MHC_N460_clmt_k15.tlv4"
    mhc460_flat15 = V2 / "work_v2" / "u1_k15" / "MHC_N460_clmt_v2.idx"
    mhc460_pf2_15 = V2 / "work_mhc" / "N460" / "pf2_dense"

    out, _, _, _ = run_timed(f"{BENCH_CLADE} locate {mhc460_clade15} {mhc460_flat15} {mhc460_pf2_15} 15 3 {mhc_q15} {abs_15}")
    results["mhc_k15_N460"]["locate"] = parse_locate_out(out)

    results["mhc_k15_N460"]["voting"] = {}
    for label, step, cap in [
        ("step1_none", 1, 0),
        ("step1_2xN", 1, 920),
        ("minw4_none", -4, 0),
        ("minw4_2xN", -4, 920),
    ]:
        cap_flag = f" --seed-cap {cap}" if cap > 0 else ""
        out, _, _, _ = run_timed(f"{BENCH_CLADE} voting {mhc460_clade15} {mhc460_flat15} {mhc460_pf2_15} 15 {step} 2000 3 {mhc_fq}{cap_flag}")
        results["mhc_k15_N460"]["voting"][label] = parse_voting_out(out)
        OUT_JSON.write_text(json.dumps(results, indent=2))

    # =====================================================================
    # BLOCK B: MHC N=100 & N=460 at k=31, w=8, r=23
    # =====================================================================
    print("\n================ BLOCK B: MHC k=31 (N=100 & N=460) ================", flush=True)
    for N, have_pf2 in [(100, True), (460, False)]:
        ref = V2 / "work_mhc" / f"N{N}" / "ref.fa"
        tlv4 = WORK / f"MHC_N{N}_clmt_k31.tlv4"
        flat31 = V2 / "work_v2" / "u2_k31" / f"MHC_N{N}" / "clmt_k31.idx"
        q31 = V2 / "work_v2" / "u2_k31" / f"MHC_N{N}" / "donor_50k_k31.q"
        pf2_31 = str(V2 / "work_v2" / "u2_k31" / f"MHC_N{N}" / "pf2_dense_k31") if have_pf2 else "none"

        out, _, wall, rss_kb = run_timed(f"{BENCH_CLADE} build clmt {tlv4} {ref} 31 8 23 4096")
        b = parse_build_out(out, tlv4, rss_kb, wall)
        b["kib_per_hap"] = round(b["disk_bytes"] / 1024.0 / N, 3)
        rss_dec = measure_rss("clade", tlv4, 31, q31, packed=False)
        rss_pk = measure_rss("clade", tlv4, 31, q31, packed=True)

        out_loc, _, _, _ = run_timed(f"{BENCH_CLADE} locate {tlv4} {flat31} {pf2_31} 31 3 {q31} {abs_31}")
        loc = parse_locate_out(out_loc)

        voting = {}
        for label, step, cap in [
            ("step1_none", 1, 0),
            ("step1_2xN", 1, 2 * N),
            ("minw4_none", -4, 0),
            ("minw4_2xN", -4, 2 * N),
        ]:
            cap_flag = f" --seed-cap {cap}" if cap > 0 else ""
            out_v, _, _, _ = run_timed(f"{BENCH_CLADE} voting {tlv4} {flat31} {pf2_31} 31 {step} 2000 3 {mhc_fq}{cap_flag}")
            voting[label] = parse_voting_out(out_v)

        results["mhc_k31"][f"N{N}"] = {
            "build": b,
            "rss_decoded": rss_dec,
            "rss_packed": rss_pk,
            "locate": loc,
            "voting": voting,
        }
        OUT_JSON.write_text(json.dumps(results, indent=2))

    # =====================================================================
    # BLOCK C: HLA 3.66 at k=15 and k=31 vs CLMT_flat & PF2_dense
    # =====================================================================
    print("\n================ BLOCK C: HLA 3.66 (k=15 & k=31) ================", flush=True)
    hla_ref = HOME / "postman_unified_20261213" / "HLA_inputs" / "ref.fa"
    hla_fq = V2 / "data" / "hla_balanced" / "balanced_2000.fq"
    for k, w, flat_p, pf2_p, q_p, abs_p in [
        (15, 4,
         V2 / "work_v2" / "u1_k15" / "HLA_clmt_v2.idx",
         V2 / "cache_hla" / "pf2_dense",
         V2 / "work_v2" / "u1_k15" / "hla_50k_k15.q",
         abs_15),
        (31, 8,
         V2 / "work_v2" / "u2_k31" / "HLA" / "clmt_k31.idx",
         V2 / "work_v2" / "u2_k31" / "HLA" / "pf2_dense_k31",
         V2 / "work_v2" / "u2_k31" / "HLA" / "donor_50k_k31.q",
         abs_31),
    ]:
        tlv4 = WORK / f"HLA_clmt_k{k}.tlv4"
        out, _, wall, rss_kb = run_timed(f"{BENCH_CLADE} build clmt {tlv4} {hla_ref} {k} {w} 23 4096")
        b = parse_build_out(out, tlv4, rss_kb, wall)
        rss_dec = measure_rss("clade", tlv4, k, q_p, packed=False)
        rss_pk = measure_rss("clade", tlv4, k, q_p, packed=True)
        out_loc, _, _, _ = run_timed(f"{BENCH_CLADE} locate {tlv4} {flat_p} {pf2_p} {k} 3 {q_p} {abs_p}")
        loc = parse_locate_out(out_loc)
        voting = {}
        for label, step, cap in [
            ("step1_none", 1, 0),
            ("step1_abs5000", 1, 5000),
            ("minw4_none", -4, 0),
            ("minw4_abs5000", -4, 5000),
        ]:
            cap_flag = f" --seed-cap {cap}" if cap > 0 else ""
            out_v, _, _, _ = run_timed(f"{BENCH_CLADE} voting {tlv4} {flat_p} {pf2_p} {k} {step} 2000 3 {hla_fq}{cap_flag}")
            voting[label] = parse_voting_out(out_v)
        results["hla"][f"k{k}"] = {
            "build": b,
            "rss_decoded": rss_dec,
            "rss_packed": rss_pk,
            "locate": loc,
            "voting": voting,
        }
        OUT_JSON.write_text(json.dumps(results, indent=2))

    # =====================================================================
    # BLOCK D: Real Inversion Loci (chr17q21.31 MAPT & chr8p23.1)
    #   Includes CLMT_clade vs CDC_clade (native & oracle majority-oriented!) + Move-r
    #   to prove CLMT + CladeIndexV2 synergy once origins are compressed!
    # =====================================================================
    print("\n================ BLOCK D: REAL INVERSION LOCI (17q21 & 8p23) + CLMT/CDC CLADE SYNERGY ================", flush=True)
    rc_tbl = str.maketrans("ACGTacgt", "TGCAtgca")
    def build_majority_fa(src_fa: Path, dst_fa: Path):
        with open(src_fa) as fin, open(dst_fa, "w") as fout:
            hdr, chunks = None, []
            def flush():
                if hdr is None: return
                seq = "".join(chunks)
                mp = re.search(r"p=(\d+)\s+m=(\d+)", hdr)
                if mp and int(mp.group(2)) > int(mp.group(1)):
                    seq = seq.translate(rc_tbl)[::-1]
                fout.write(hdr + "\n" + seq + "\n")
            for ln in fin:
                if ln.startswith(">"):
                    flush(); hdr = ln.strip(); chunks = []
                else:
                    chunks.append(ln.strip())
            flush()

    for locus in ["chr17q21_MAPT", "chr8p23_inv"]:
        ref = V2 / "work_u3_inv" / locus / "native.fa"
        if not ref.exists():
            gz = V2 / "work_u3_inv" / locus / "native.fa.gz"
            sh(f"gzip -dc {gz} > {ref}")
        maj_ref = WORK / f"{locus}_majority_orient.fa"
        build_majority_fa(ref, maj_ref)
        loc_rec = {}
        for k, w in [(15, 4), (31, 8)]:
            q_p = WORK / f"{locus}_q20k_k{k}.q"
            if not q_p.exists():
                import random
                rng = random.Random(42 + k)
                seq = []
                with open(ref) as f:
                    for line in f:
                        if line.startswith(">"):
                            if seq: break
                        else:
                            seq.append(line.strip().upper())
                s = "".join(seq)
                qs = []
                tries = 0
                while len(qs) < 20000 and tries < 200000:
                    tries += 1
                    p = rng.randrange(0, len(s) - k)
                    sub = s[p:p+k]
                    if all(c in "ACGT" for c in sub):
                        qs.append(sub)
                q_p.write_text("\n".join(qs) + "\n")

            tlv4 = WORK / f"{locus}_clmt_k{k}.tlv4"
            cdc_nat_tlv4 = WORK / f"{locus}_cdc_nat_k{k}.tlv4"
            cdc_maj_tlv4 = WORK / f"{locus}_cdc_maj_k{k}.tlv4"
            flat_p = WORK / f"{locus}_flat_k{k}.idx"

            out_fl, _, wall_fl, rss_fl = run_timed(f"{BUILD}/bench_v2 build clmt {flat_p} {ref} {k} {w} 23")
            out_cl, _, wall_cl, rss_cl = run_timed(f"{BENCH_CLADE} build clmt {tlv4} {ref} {k} {w} 23 4096")
            b = parse_build_out(out_cl, tlv4, rss_cl, wall_cl)
            b["flat_disk_mib"] = round(os.path.getsize(flat_p) / 1048576.0, 4)

            # Direct CLMT_clade vs CDC_clade (native & oracle majority-oriented) synergy comparison!
            out_cn, _, wall_cn, rss_cn = run_timed(f"{BENCH_CLADE} build cdc {cdc_nat_tlv4} {ref} {k} {w} 32 4096")
            b_cn = parse_build_out(out_cn, cdc_nat_tlv4, rss_cn, wall_cn)
            out_cm, _, wall_cm, rss_cm = run_timed(f"{BENCH_CLADE} build cdc {cdc_maj_tlv4} {maj_ref} {k} {w} 32 4096")
            b_cm = parse_build_out(out_cm, cdc_maj_tlv4, rss_cm, wall_cm)

            rss_dec = measure_rss("clade", tlv4, k, q_p, packed=False)
            rss_pk = measure_rss("clade", tlv4, k, q_p, packed=True)
            out_loc, _, _, _ = run_timed(f"{BENCH_CLADE} locate {tlv4} {flat_p} none {k} 3 {q_p} none")
            loc_rec[f"k{k}"] = {
                "clmt_clade": b,
                "cdc_clade_native": b_cn,
                "cdc_clade_majority_orient": b_cm,
                "rss_decoded": rss_dec,
                "rss_packed": rss_pk,
                "locate": parse_locate_out(out_loc),
            }
            for tmp_f in (flat_p, cdc_nat_tlv4, cdc_maj_tlv4):
                tmp_f.unlink(missing_ok=True)
            OUT_JSON.write_text(json.dumps(results, indent=2))
        maj_ref.unlink(missing_ok=True)

        if locus == "chr8p23_inv":
            # Build Move-r locate-move on chr8p23_inv native.fa for direct disk comparison!
            mr_out = WORK / "chr8p23_move_r.idx"
            out_mr, _, wall_mr, rss_mr = run_timed(f"{SERVE_PACKED} build move_move {mr_out} - {ref}")
            mr_bounds = Path(str(mr_out) + ".bounds")
            mr_bytes = os.path.getsize(mr_out) + (os.path.getsize(mr_bounds) if mr_bounds.exists() else 0)
            loc_rec["move_r"] = {
                "disk_bytes": mr_bytes,
                "disk_mib": round(mr_bytes / 1048576.0, 4),
                "build_wall_s": round(wall_mr, 4),
                "build_peak_rss_mib": round(rss_mr / 1024.0, 3) if rss_mr is not None else None,
            }
            mr_out.unlink(missing_ok=True)
            mr_bounds.unlink(missing_ok=True)

        results["real_inversions"][locus] = loc_rec
        OUT_JSON.write_text(json.dumps(results, indent=2))

    results["meta"]["total_wall_s"] = round(time.monotonic() - t_start, 2)
    OUT_JSON.write_text(json.dumps(results, indent=2))
    print(f"\n=== ALL CLADE PRODUCTION BENCHMARKS COMPLETE in {results['meta']['total_wall_s']}s ===", flush=True)
    print(f"Saved: {OUT_JSON}", flush=True)

if __name__ == "__main__":
    main()
