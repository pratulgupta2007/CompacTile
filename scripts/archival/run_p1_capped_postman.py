#!/usr/bin/env python3
"""P1 (Bare-Metal Postman, pinned single-core, sequential):
Pre-committed frequency-capped exact diagonal voting experiment:
  - Engines: CLMT r=23, Forward CDC min 32, Pufferfish2 (--core-only --no-reg47 --all-agg)
  - Datasets: MHC N=50, MHC N=460, HLA balanced 2k, 10 shuffled chr19 loci
  - Schedules: step=1 and min_w4 (-4), n=3 rotated replications
  - Pre-committed caps (total hits across both strands, shared precomputed mask):
      none (0), 10*N, 5*N, 2*N (plus 5000 and 1000 on HLA where max hits <= N)
  - Also records timed Corollary 1 exact pigeonhole pruning (--pigeonhole 21, 28) on HLA & MHC N=50.
"""
from pathlib import Path
import json, os, re, statistics as st, subprocess as sp, time

os.sched_setaffinity(0, {0})
ENV = dict(os.environ, LC_ALL="C", OMP_NUM_THREADS="1", RAYON_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")

V2 = Path.home() / "tesslocate_v2"
BUILD = V2 / "build"
RES = V2 / "results"
UNIFIED = Path.home() / "postman_unified_20261213"
WORK_MHC = V2 / "work_mhc"
C19_SHUF = V2 / "data/chr19_shuffled"
HLA_BAL = V2 / "data/hla_balanced"
CACHE_HLA = V2 / "cache_hla"
CHAIN_DEC = BUILD / "exp3_chaining_decoded"


def cpu_freq_khz():
    p = Path("/sys/devices/system/cpu/cpu0/cpufreq/scaling_cur_freq")
    return int(p.read_text().strip()) if p.exists() else -1


def governor():
    p = Path("/sys/devices/system/cpu/cpu0/cpufreq/scaling_governor")
    return p.read_text().strip() if p.exists() else "unknown"


def count_fa_records(p: Path) -> int:
    n = 0
    with p.open() as f:
        for ln in f:
            if ln.startswith(">"):
                n += 1
    return n


def run_cmd(cmd, timeout=3600):
    r = sp.run(["taskset", "-c", "0", *map(str, cmd)], env=ENV, capture_output=True, text=True, timeout=timeout)
    if r.returncode != 0:
        raise RuntimeError((list(map(str, cmd)), r.returncode, r.stdout[-1500:], r.stderr[-3000:]))
    return r.stdout + "\n" + r.stderr


def parse_chain_out(out: str):
    ver = {}
    cap_stats = {}
    rows = []
    for ln in out.splitlines():
        if ln.startswith("ELEMENTWISE_VERIFIED"):
            for kv in ln.split()[1:]:
                k, v = kv.split("=")
                ver[k] = v
        elif ln.startswith("SEED_CAP_STATS"):
            for kv in ln.split()[1:]:
                k, v = kv.split("=")
                cap_stats[k] = float(v) if "." in v else int(v)
        elif ln.startswith("ROW "):
            d = {}
            for kv in ln.split()[1:]:
                k, v = kv.split("=")
                if k in ("agg", "arm"):
                    d[k] = v
                elif k in ("rep", "slot", "seeds", "tile_hits", "unique_chains", "direct_proj", "deferred_proj", "digest"):
                    d[k] = int(v)
                else:
                    d[k] = float(v)
            rows.append(d)
    by_agg_arm = {}
    for r in rows:
        by_agg_arm.setdefault(r["agg"], {}).setdefault(r["arm"], []).append(r)
    summary = {}
    for agg, arms in by_agg_arm.items():
        summary[agg] = {}
        for arm, rs in arms.items():
            summary[agg][arm] = {
                "median_s": st.median(x["time"] for x in rs),
                "min_s": min(x["time"] for x in rs),
                "max_s": max(x["time"] for x in rs),
                "median_lookup_chain_s": st.median(x["lookup_chain_s"] for x in rs),
                "median_project_s": st.median(x["project_s"] for x in rs),
                "median_agg_s": st.median(x["agg_s"] for x in rs),
                "seeds": rs[0]["seeds"],
                "direct_proj": rs[0]["direct_proj"],
                "deferred_proj": rs[0]["deferred_proj"],
                "rho": (rs[0]["direct_proj"] / rs[0]["deferred_proj"]) if rs[0]["deferred_proj"] else 1.0,
                "digest": rs[0]["digest"],
            }
    best = {}
    for arm in next(iter(summary.values())).keys():
        best[arm] = min((summary[agg][arm]["median_s"], agg) for agg in summary)
    return {
        "verified": ver,
        "cap_stats": cap_stats,
        "summary": summary,
        "best": {k: {"median_s": v[0], "agg": v[1]} for k, v in best.items()},
        "speedup_pf2_over_clmt": best["PF2_unitig_chain"][0] / best["CLMT_tile_chain"][0],
        "work_ratio_pf2_over_clmt": (
            summary["radix"]["PF2_unitig_chain"]["deferred_proj"] / summary["radix"]["CLMT_tile_chain"]["deferred_proj"]
            if summary["radix"]["CLMT_tile_chain"]["deferred_proj"] else 1.0
        ),
    }


def run_one(clmt_idx: Path, cdc_idx: Path, pf2_dir: Path, fq: Path, step: int, cap: int, n_reps: int = 3, max_reads: int = 2000, pigeonhole: int = 0):
    cmd = [
        CHAIN_DEC, cdc_idx, cdc_idx, cdc_idx, cdc_idx, pf2_dir,
        str(step), str(max_reads), str(n_reps),
        "--clmt", clmt_idx, "--core-only", "--no-reg47", "--all-agg",
    ]
    if cap > 0:
        cmd += ["--seed-cap", str(cap)]
    if pigeonhole > 0:
        cmd += ["--pigeonhole", str(pigeonhole)]
    cmd.append(fq)
    return parse_chain_out(run_cmd(cmd))


def main():
    t0 = time.time()
    out = {
        "governor": governor(),
        "freq_start_khz": cpu_freq_khz(),
        "datasets": {},
        "pigeonhole_timed": {},
    }

    # 1. MHC N=50 and N=460
    mhc_fq = WORK_MHC / "mhc_holdout_2k.fq"
    for N in (50, 460):
        d = WORK_MHC / f"N{N}"
        out["datasets"][f"MHC_N{N}"] = {"N_records": N, "schedules": {}}
        for sched_name, step in (("step1", 1), ("minw4", -4)):
            out["datasets"][f"MHC_N{N}"]["schedules"][sched_name] = {}
            for cap_lbl, cap_val in (("none", 0), ("10x", 10 * N), ("5x", 5 * N), ("2x", 2 * N)):
                print(f"[P1] MHC_N{N} {sched_name} cap={cap_lbl} ({cap_val})...", flush=True)
                res = run_one(d / "clmt.idx", d / "cdc.idx", d / "pf2_dense", mhc_fq, step, cap_val, n_reps=3, max_reads=2000)
                out["datasets"][f"MHC_N{N}"]["schedules"][sched_name][cap_lbl] = res
                print(f"     -> speedup={res['speedup_pf2_over_clmt']:.2f}x work={res['work_ratio_pf2_over_clmt']:.2f}x CLMT={res['best']['CLMT_tile_chain']} PF2={res['best']['PF2_unitig_chain']} cap_stats={res['cap_stats']}", flush=True)

    # 2. HLA balanced 2k
    hla_clmt = CACHE_HLA / "clmt.idx"
    hla_cdc = CACHE_HLA / "cdc.idx"
    hla_pf2 = CACHE_HLA / "pf2_dense"
    hla_fq = HLA_BAL / "balanced_2000.fq"
    hla_N = 28533
    out["datasets"]["HLA_bal2k"] = {"N_records": hla_N, "schedules": {}}
    for sched_name, step in (("step1", 1), ("minw4", -4)):
        out["datasets"]["HLA_bal2k"]["schedules"][sched_name] = {}
        # Pre-committed 10x/5x/2x (all > max_hits on HLA) PLUS absolute caps 5000 & 1000 that actually drop frequent alleles
        for cap_lbl, cap_val in (("none", 0), ("10x", 10 * hla_N), ("5x", 5 * hla_N), ("2x", 2 * hla_N), ("abs5000", 5000), ("abs1000", 1000)):
            print(f"[P1] HLA_bal2k {sched_name} cap={cap_lbl} ({cap_val})...", flush=True)
            res = run_one(hla_clmt, hla_cdc, hla_pf2, hla_fq, step, cap_val, n_reps=3, max_reads=2000)
            out["datasets"]["HLA_bal2k"]["schedules"][sched_name][cap_lbl] = res
            print(f"     -> speedup={res['speedup_pf2_over_clmt']:.2f}x work={res['work_ratio_pf2_over_clmt']:.2f}x CLMT={res['best']['CLMT_tile_chain']} PF2={res['best']['PF2_unitig_chain']} cap_stats={res['cap_stats']}", flush=True)

    # 3. 10 shuffled chr19 loci (build/cache lightweight indexes in ~11s if absent)
    loci = sorted(p.name for p in C19_SHUF.iterdir() if p.is_dir() and p.name.startswith("chr19_"))
    CACHE_C19 = V2 / "cache_chr19"
    BUILD_PANEL = BUILD / "build_panel"
    PF_BIN = UNIFIED / "bin/pufferfish"
    for loc in loci:
        cd = CACHE_C19 / loc
        cd.mkdir(parents=True, exist_ok=True)
        ref_fa = C19_SHUF / loc / "ref.fa"
        if not (cd / "clmt.idx").exists():
            run_cmd([BUILD_PANEL, ref_fa, "-23", "-23", cd / "clmt.idx", "clmt"])
        if not (cd / "cdc.idx").exists():
            run_cmd([BUILD_PANEL, ref_fa, "0", "0", cd / "cdc.idx", "cdc"])
        if not (cd / "pf2_dense" / "ctable.bin").exists():
            pf_d = cd / "pf2_dense"
            pf_d.mkdir(parents=True, exist_ok=True)
            run_cmd([PF_BIN, "index", "-r", ref_fa, "-o", pf_d, "-k", "15", "-p", "1", "--noClip", "--keepDuplicates", "--keepFixedFasta"])

    out["datasets"]["chr19_shuffled"] = {"loci_count": len(loci), "schedules": {}}
    for sched_name, step in (("step1", 1), ("minw4", -4)):
        out["datasets"]["chr19_shuffled"]["schedules"][sched_name] = {}
        for cap_lbl, mult in (("none", 0), ("10x", 10), ("5x", 5), ("2x", 2)):
            per_loc = []
            sum_by_agg = {agg: {arm: 0.0 for arm in ("CLMT_tile_chain", "CDC_tile_chain", "PF2_unitig_chain")} for agg in ("radix", "hash", "stream")}
            tot_c_def = 0
            tot_p_def = 0
            tot_seeds_all = 0
            tot_seeds_kept = 0
            tot_hits_all = 0
            tot_hits_kept = 0
            for loc in loci:
                cd = CACHE_C19 / loc
                ref_fa = C19_SHUF / loc / "ref.fa"
                n_rec = count_fa_records(ref_fa)
                fq_p = C19_SHUF / loc / "voting_2000.fq"
                res = run_one(cd / "clmt.idx", cd / "cdc.idx", cd / "pf2_dense", fq_p, step, mult * n_rec, n_reps=3, max_reads=2000)
                per_loc.append({"locus": loc, "N_records": n_rec, "res": res})
                for agg in ("radix", "hash", "stream"):
                    for arm in ("CLMT_tile_chain", "CDC_tile_chain", "PF2_unitig_chain"):
                        sum_by_agg[agg][arm] += res["summary"][agg][arm]["median_s"]
                tot_c_def += res["summary"]["radix"]["CLMT_tile_chain"]["deferred_proj"]
                tot_p_def += res["summary"]["radix"]["PF2_unitig_chain"]["deferred_proj"]
                if res["cap_stats"]:
                    tot_seeds_all += res["cap_stats"]["total_seeds"]
                    tot_seeds_kept += res["cap_stats"]["kept_seeds"]
                    tot_hits_all += res["cap_stats"]["total_hits"]
                    tot_hits_kept += res["cap_stats"]["kept_hits"]
            best_pooled = {arm: min((sum_by_agg[agg][arm], agg) for agg in ("radix", "hash", "stream")) for arm in ("CLMT_tile_chain", "CDC_tile_chain", "PF2_unitig_chain")}
            pooled = {
                "sum_by_agg": sum_by_agg,
                "best": {k: {"sum_s": v[0], "agg": v[1]} for k, v in best_pooled.items()},
                "speedup_pf2_over_clmt": best_pooled["PF2_unitig_chain"][0] / best_pooled["CLMT_tile_chain"][0],
                "work_ratio_pf2_over_clmt": tot_p_def / tot_c_def if tot_c_def else 1.0,
                "clmt_deferred_proj": tot_c_def,
                "pf2_deferred_proj": tot_p_def,
                "kept_seed_pct": (100.0 * tot_seeds_kept / tot_seeds_all) if tot_seeds_all else 100.0,
                "kept_hit_pct": (100.0 * tot_hits_kept / tot_hits_all) if tot_hits_all else 100.0,
                "per_locus": per_loc,
            }
            out["datasets"]["chr19_shuffled"]["schedules"][sched_name][cap_lbl] = pooled
            print(f"[P1] chr19_shuffled {sched_name} cap={cap_lbl}: speedup={pooled['speedup_pf2_over_clmt']:.2f}x work={pooled['work_ratio_pf2_over_clmt']:.2f}x seeds_kept={pooled['kept_seed_pct']:.2f}% hits_kept={pooled['kept_hit_pct']:.2f}%", flush=True)

    # 4. Timed Corollary 1 exact pigeonhole pruning (U4 quick timing hook, step=1, theta in {21, 28})
    for name, clmt_p, cdc_p, pf2_p, fq_p in (
        ("HLA_bal2k", hla_clmt, hla_cdc, hla_pf2, hla_fq),
        ("MHC_N50", WORK_MHC / "N50/clmt.idx", WORK_MHC / "N50/cdc.idx", WORK_MHC / "N50/pf2_dense", mhc_fq),
    ):
        out["pigeonhole_timed"][name] = {}
        for theta in (21, 28):
            print(f"[U4] Timed pigeonhole {name} theta={theta}...", flush=True)
            res = run_one(clmt_p, cdc_p, pf2_p, fq_p, 1, 0, n_reps=3, max_reads=2000, pigeonhole=theta)
            out["pigeonhole_timed"][name][f"theta_{theta}"] = res
            print(f"     -> CLMT={res['best']['CLMT_tile_chain']} CDC={res['best']['CDC_tile_chain']} PF2={res['best']['PF2_unitig_chain']} speedup={res['speedup_pf2_over_clmt']:.2f}x", flush=True)

    out["freq_end_khz"] = cpu_freq_khz()
    out["elapsed_s"] = time.time() - t0
    RES.mkdir(parents=True, exist_ok=True)
    out_p = RES / "p1_capped_voting.json"
    out_p.write_text(json.dumps(out, indent=2))
    print(f"DONE P1 in {out['elapsed_s']:.1f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
