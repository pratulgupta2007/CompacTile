#!/usr/bin/env python3
"""Block 3E & 3F (Bare-Metal Postman, sequential):
  3E: Exact Pigeonhole Candidate Filter Audit (Symmetric Fairness Check 2)
      Evaluates theta in {14, 21, 28} across CLMT (v_min=24), Forward CDC (v_min=32),
      REG47 (v_min=47), Closed Syncmers (v_min=1), and PF2 unitigs (v_min=1 + empirical m_g)
      on HLA 3.66 and MHC N=50 (and N=460 if cached).
  3F: Multi-Core Shared-Index L3-Cache Contention Test (Symmetric Fairness Check 3)
      Times read-only shared-index HLA unsorted Locate across 1, 2, 4, and 8 threads for
      ALL comparators identically: clmt_packed, clmt_decoded, cdc_decoded, pf2_dense,
      move_rlzsa, move_move (3 rotations, verified identical digests).
"""
from pathlib import Path
import json, os, re, statistics as st, subprocess as sp, time

ENV = dict(os.environ, LC_ALL="C")
V2 = Path.home() / "tesslocate_v2"
BUILD = V2 / "build"
RES = V2 / "results"
UNIFIED = Path.home() / "postman_unified_20261213"
CACHE_HLA = V2 / "cache_hla"
HLA_BAL = V2 / "data/hla_balanced"
WORK_MHC = V2 / "work_mhc"
DATA_MHC = V2 / "data/mhc"

BUILD_PANEL = BUILD / "build_panel"
PIG_BIN = BUILD / "pigeonhole_audit"
MT_DEC = BUILD / "bench_multicore_decoded"
MT_PACK = BUILD / "bench_multicore_packed"


def cpu_freq_khz():
    p = Path("/sys/devices/system/cpu/cpu0/cpufreq/scaling_cur_freq")
    return int(p.read_text().strip()) if p.exists() else -1


def governor():
    p = Path("/sys/devices/system/cpu/cpu0/cpufreq/scaling_governor")
    return p.read_text().strip() if p.exists() else "unknown"


def run_cmd(cmd, pin=False, timeout=1800):
    full = (["taskset", "-c", "0"] if pin else []) + list(map(str, cmd))
    r = sp.run(full, env=ENV, capture_output=True, text=True, timeout=timeout)
    if r.returncode != 0:
        raise RuntimeError((full, r.returncode, r.stdout[-1500:], r.stderr[-3000:]))
    return r.stdout + "\n" + r.stderr


def parse_kv_line(txt: str, prefix: str):
    ln = [l for l in txt.splitlines() if l.startswith(prefix)][-1]
    out = {}
    for k, v in re.findall(r"(\w+)=([^\s]+)", ln):
        if re.fullmatch(r"-?\d+", v):
            out[k] = int(v)
        else:
            try:
                out[k] = float(v)
            except ValueError:
                out[k] = v
    return out


def run_block_3e():
    print("\n=== BLOCK 3E: EXACT PIGEONHOLE CANDIDATE FILTER (SYMMETRIC FAIRNESS CHECK 2) ===", flush=True)
    f_start = cpu_freq_khz()
    hla_fa = UNIFIED / "HLA_inputs/ref.fa"
    if not (CACHE_HLA / "csync94.idx").exists():
        run_cmd([BUILD_PANEL, hla_fa, "-1094", "-1094", CACHE_HLA / "csync94.idx", "csync94"], pin=True)

    panels = [
        ("HLA_3.66", HLA_BAL / "balanced_2000.fq", "1000", [
            ("CLMT_r23", 24, CACHE_HLA / "clmt.idx"),
            ("CDC_m32", 32, CACHE_HLA / "cdc.idx"),
            ("REG47", 47, CACHE_HLA / "reg47.idx"),
            ("CSYNC94", 1, CACHE_HLA / "csync94.idx"),
            ("PF2_unitig", 1, CACHE_HLA / "pf2_dense"),
        ]),
    ]
    if (WORK_MHC / "N50/pf2_dense/ctable.bin").exists():
        if not (WORK_MHC / "N50/csync94.idx").exists():
            run_cmd([BUILD_PANEL, WORK_MHC / "N50/ref.fa", "-1094", "-1094", WORK_MHC / "N50/csync94.idx", "csync94"], pin=True)
        panels.append(("MHC_N50", DATA_MHC / "holdout_2000.fq", "500", [
            ("CLMT_r23", 24, WORK_MHC / "N50/clmt.idx"),
            ("CDC_m32", 32, WORK_MHC / "N50/cdc.idx"),
            ("REG47", 47, WORK_MHC / "N50/reg47.idx"),
            ("CSYNC94", 1, WORK_MHC / "N50/csync94.idx"),
            ("PF2_unitig", 1, WORK_MHC / "N50/pf2_dense"),
        ]))

    out = {"governor": governor(), "freq_start_khz": f_start, "panels": {}}
    for pname, fq, nr, arms in panels:
        out["panels"][pname] = {}
        for aname, vmin, idx_p in arms:
            txt = run_cmd([PIG_BIN, aname, str(vmin), idx_p, nr, fq], pin=True, timeout=1800)
            d = parse_kv_line(txt, "PIGEONHOLE ")
            # Assert exact bound has ZERO false negatives!
            for th in (14, 21, 28):
                assert d[f"t{th}_fn"] == 0, f"Pigeonhole exact FN > 0 on {pname} {aname} theta={th}: {d}"
            out["panels"][pname][aname] = d
            print(f"  [{pname} {aname} vmin={vmin}] def={d['total_def']:,} | "
                  f"t14_drop={100*d['t14_drop']:.1f}% t21_drop={100*d['t21_drop']:.1f}% t28_drop={100*d['t28_drop']:.1f}% "
                  f"(h7_t21_fn={d['t21_h7_fn']})", flush=True)

    out["freq_end_khz"] = cpu_freq_khz()
    (RES / "pigeonhole_filter.json").write_text(json.dumps(out, indent=2) + "\n")
    print("Saved results/pigeonhole_filter.json", flush=True)


def run_block_3f():
    print("\n=== BLOCK 3F: MULTI-CORE SHARED-INDEX L3 CONTENTION (SYMMETRIC FAIRNESS CHECK 3) ===", flush=True)
    f_start = cpu_freq_khz()
    hla_q = UNIFIED / "HLA_inputs/NA11995.queries"
    arms = [
        ("clmt_packed", MT_PACK, CACHE_HLA / "clmt.idx"),
        ("clmt_decoded", MT_DEC, CACHE_HLA / "clmt.idx"),
        ("cdc_decoded", MT_DEC, CACHE_HLA / "cdc.idx"),
        ("pf2_dense", MT_DEC, CACHE_HLA / "pf2_dense"),
        ("move_rlzsa", MT_DEC, CACHE_HLA / "move_rlzsa.idx"),
        ("move_move", MT_DEC, CACHE_HLA / "move_move.idx"),
    ]
    threads_list = [1, 2, 4, 8]
    rows = []
    ref_digest = None
    for nt in threads_list:
        for name, binp, idx_p in arms:
            txt = run_cmd([binp, name, idx_p, hla_q, str(nt), "3"], pin=False, timeout=600)
            for ln in txt.splitlines():
                if ln.startswith("MT "):
                    d = parse_kv_line(ln, "MT ")
                    if ref_digest is None:
                        ref_digest = d["digest"]
                    else:
                        assert d["digest"] == ref_digest, f"MT digest mismatch on {name} t={nt}"
                    rows.append(d)
    summary = {}
    for name, _, _ in arms:
        summary[name] = {}
        t1 = None
        for nt in threads_list:
            rs = [r["query_s"] for r in rows if r["arm"] == name and r["threads"] == nt]
            med = st.median(rs)
            if nt == 1:
                t1 = med
            summary[name][str(nt)] = {
                "median_s": med, "min_s": min(rs), "max_s": max(rs),
                "scaling_vs_1t": t1 / med,
            }
        print(f"  [MT {name:12s}] " + " | ".join(
            f"{nt}T={summary[name][str(nt)]['median_s']:.4f}s({summary[name][str(nt)]['scaling_vs_1t']:.2f}x)"
            for nt in threads_list), flush=True)

    out = {
        "governor": governor(), "freq_start_khz": f_start, "freq_end_khz": cpu_freq_khz(),
        "digest": ref_digest, "summary": summary, "rows": rows,
    }
    (RES / "multicore_l3.json").write_text(json.dumps(out, indent=2) + "\n")
    print("Saved results/multicore_l3.json", flush=True)


if __name__ == "__main__":
    t0 = time.perf_counter()
    run_block_3e()
    run_block_3f()
    print(f"\nBLOCK 3E+3F COMPLETE in {(time.perf_counter()-t0)/60:.1f} min.", flush=True)
