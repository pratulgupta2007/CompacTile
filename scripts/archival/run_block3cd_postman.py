#!/usr/bin/env python3
"""Block 3C & 3D (Bare-Metal Postman, pinned single-core, sequential):
  3C: Live O(1) PF2 1M positive Count on HLA (co-rotated with CLMT/CDC/REG20/Move-r),
      consistent-donor HLA voting refresh (balanced 2k + full 15.1k across step=1, min_w4, step=5, --all-agg),
      and small HLA crossover panels N in {250, 1000, 4000} with CLMT, CDC, PF2 (--all-agg) + Move-r disk.
  3D: Locked 5 Mbp MHC scaling (N in {10, 25, 50, 100, 200, 460}):
      Reuses/caches work_mhc/N*/pf2_dense (never deletes 57.5 min of builds!), runs --all-agg voting
      (radix + buffered hash + streaming hash) for step=1 & min_w4 across ALL N=10..460 (true REG47 at N<=50,
      --no-reg47 at N>=100), plus unsorted & sorted Locate with full spreads at N=460 and untruncated REG48 overflow log.
"""
from pathlib import Path
import json, os, random, re, shutil, statistics as st, subprocess as sp, time

os.sched_setaffinity(0, {0})
ENV = dict(os.environ, LC_ALL="C", OMP_NUM_THREADS="1", RAYON_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")

V2 = Path.home() / "tesslocate_v2"
BUILD = V2 / "build"
RES = V2 / "results"
UNIFIED = Path.home() / "postman_unified_20261213"
HLA_BAL = V2 / "data/hla_balanced"
CACHE_HLA = V2 / "cache_hla"
DATA_MHC = V2 / "data/mhc"
WORK_MHC = V2 / "work_mhc"

PF_BIN = UNIFIED / "bin/pufferfish"
BUILD_PANEL = BUILD / "build_panel"
SERVE_DEC = BUILD / "serve_decoded"
SERVE_PACK = BUILD / "serve_packed"
CHAIN_DEC = BUILD / "exp3_chaining_decoded"
MEASURE = BUILD / "measure"


def cpu_freq_khz():
    p = Path("/sys/devices/system/cpu/cpu0/cpufreq/scaling_cur_freq")
    return int(p.read_text().strip()) if p.exists() else -1


def governor():
    p = Path("/sys/devices/system/cpu/cpu0/cpufreq/scaling_governor")
    return p.read_text().strip() if p.exists() else "unknown"


def run_cmd(cmd, cwd=None, timeout=3600):
    r = sp.run(["taskset", "-c", "0", *map(str, cmd)], cwd=cwd, env=ENV, capture_output=True, text=True, timeout=timeout)
    if r.returncode != 0:
        raise RuntimeError((list(map(str, cmd)), r.returncode, r.stdout[-1500:], r.stderr[-3000:]))
    return r.stdout + "\n" + r.stderr


def read_fa(p: Path):
    recs, name, seq = [], None, []
    for ln in p.read_text().splitlines():
        if ln.startswith(">"):
            if name is not None:
                recs.append((name, "".join(seq)))
            name, seq = ln[1:].strip().split()[0], []
        else:
            seq.append(ln.strip().upper())
    if name is not None:
        recs.append((name, "".join(seq)))
    return recs


def write_fa(recs, p: Path):
    with p.open("w") as f:
        for nm, sq in recs:
            f.write(f">{nm}\n{sq}\n")


def dir_bytes(p: Path):
    return sum(f.stat().st_size for f in p.rglob("*") if f.is_file())


def parse_chain_all_agg(txt: str):
    ver = None
    rows = []
    for ln in txt.splitlines():
        if ln.startswith("ELEMENTWISE_VERIFIED "):
            ver = dict(re.findall(r"(\w+)=([^\s]+)", ln))
        elif ln.startswith("ROW "):
            kv = dict(re.findall(r"(\w+)=([^\s]+)", ln))
            dp, fp = int(kv["direct_proj"]), int(kv["deferred_proj"])
            rows.append({
                "agg": kv.get("agg", "radix"), "arm": kv["arm"],
                "rep": int(kv["rep"]), "slot": int(kv["slot"]),
                "total_s": float(kv["time"]), "lookup_chain_s": float(kv["lookup_chain_s"]),
                "project_s": float(kv["project_s"]), "agg_s": float(kv["agg_s"]),
                "direct_proj": dp, "deferred_proj": fp,
                "rho": (dp / fp) if fp > 0 else 1.0, "digest": kv["digest"],
            })
    assert ver is not None and rows, txt[-1500:]
    by_agg_arm = {}
    for r in rows:
        by_agg_arm.setdefault(r["agg"], {}).setdefault(r["arm"], []).append(r)
    summ = {}
    for agg, arm_map in sorted(by_agg_arm.items()):
        summ[agg] = {}
        for arm, rs in sorted(arm_map.items()):
            summ[agg][arm] = {
                "median_s": st.median(x["total_s"] for x in rs),
                "min_s": min(x["total_s"] for x in rs), "max_s": max(x["total_s"] for x in rs),
                "median_lookup_chain_s": st.median(x["lookup_chain_s"] for x in rs),
                "median_project_s": st.median(x["project_s"] for x in rs),
                "median_agg_s": st.median(x["agg_s"] for x in rs),
                "direct_proj": rs[0]["direct_proj"], "deferred_proj": rs[0]["deferred_proj"],
                "rho": rs[0]["rho"], "digest": rs[0]["digest"],
            }
    return {"verified": ver, "summary": summ, "rows": rows}


def corotated_op(arms_spec, qfile: Path, ref_fa: Path, work_dir: Path, reps: int, op: str):
    rss_tmp = work_dir / ".rss"
    for _, b, sa, ip in arms_spec:
        run_cmd([b, op, sa, ip, qfile, ref_fa], cwd=work_dir)
    rows = []
    na = len(arms_spec)
    for rep in range(reps):
        order = [arms_spec[(rep + i) % na] for i in range(na)]
        if rep % 2 == 1:
            order.reverse()
        for slot, (name, b, sa, ip) in enumerate(order):
            out = run_cmd([MEASURE, rss_tmp, b, op, sa, ip, qfile, ref_fa], cwd=work_dir)
            toks = out.strip().splitlines()[-1].split()
            rss_kib = int(rss_tmp.read_text().strip().split()[-1])
            load_s, q_s, hits, dig = float(toks[0]), float(toks[1]), int(toks[2]), toks[3]
            rows.append({
                "arm": name, "rep": rep, "slot": slot,
                "load_ms": load_s * 1000.0, "query_s": q_s, "wall_s": load_s + q_s,
                "rss_kib": rss_kib, "hits": hits, "digest": dig,
            })
    digs = {r["digest"] for r in rows}
    assert len(digs) == 1, f"{op} digest mismatch: {digs}"
    by_arm = {}
    for r in rows:
        by_arm.setdefault(r["arm"], []).append(r)
    summ = {}
    for name, rs in sorted(by_arm.items()):
        summ[name] = {
            "median_load_ms": st.median(x["load_ms"] for x in rs),
            "median_query_s": st.median(x["query_s"] for x in rs),
            "min_query_s": min(x["query_s"] for x in rs), "max_query_s": max(x["query_s"] for x in rs),
            "median_wall_s": st.median(x["wall_s"] for x in rs),
            "min_wall_s": min(x["wall_s"] for x in rs), "max_wall_s": max(x["wall_s"] for x in rs),
            "median_rss_kib": int(st.median(x["rss_kib"] for x in rs)),
            "hits": rs[0]["hits"], "digest": rs[0]["digest"],
        }
    return {"summary": summ, "rows": rows}


def run_block_3c():
    print("\n=== BLOCK 3C: HLA LIVE PF2 1M COUNT + CONSISTENT-DONOR VOTING + SMALL HLA CROSSOVER ===", flush=True)
    f_start = cpu_freq_khz()
    hla_fa = UNIFIED / "HLA_inputs/ref.fa"
    hla_q = UNIFIED / "HLA_inputs/NA11995.queries"
    bal_fq = HLA_BAL / "balanced_2000.fq"
    all_fq = HLA_BAL / "all_15108.fq"

    # Ensure extra cached HLA indexes exist for 1M positive Count
    if not (CACHE_HLA / "reg20.idx").exists():
        run_cmd([BUILD_PANEL, hla_fa, "20", "20", CACHE_HLA / "reg20.idx", "reg20"])
    if not (CACHE_HLA / "move_rlzsa.idx").exists():
        run_cmd([SERVE_DEC, "build", "move_rlzsa", CACHE_HLA / "move_rlzsa.idx", hla_q, hla_fa], cwd=CACHE_HLA)
    if not (CACHE_HLA / "move_move.idx").exists():
        run_cmd([SERVE_DEC, "build", "move_move", CACHE_HLA / "move_move.idx", hla_q, hla_fa], cwd=CACHE_HLA)

    # Build 1M resampled positive Count queries (same 1M size as Table S4, seed 20261214)
    pos_1m = CACHE_HLA / "pos_1M.queries"
    if not pos_1m.exists():
        qs = [ln.strip() for ln in hla_q.read_text().splitlines() if ln.strip()]
        rng = random.Random(20261214)
        pos_1m.write_text("\n".join(rng.choice(qs) for _ in range(1_000_000)) + "\n")

    count_arms = [
        ("clmt_packed", SERVE_PACK, "clmt_packed", CACHE_HLA / "clmt.idx"),
        ("clmt_decoded", SERVE_DEC, "clmt_decoded", CACHE_HLA / "clmt.idx"),
        ("cdc_decoded", SERVE_DEC, "content_decoded", CACHE_HLA / "cdc.idx"),
        ("reg20_packed", SERVE_PACK, "regular_packed", CACHE_HLA / "reg20.idx"),
        ("move_rlzsa", SERVE_DEC, "move_rlzsa", CACHE_HLA / "move_rlzsa.idx"),
        ("move_move", SERVE_DEC, "move_move", CACHE_HLA / "move_move.idx"),
        ("pf2_dense", SERVE_DEC, "pf2_dense", CACHE_HLA / "pf2_dense"),
    ]
    pos_count = corotated_op(count_arms, pos_1m, hla_fa, CACHE_HLA, reps=3, op="time_count")
    for k, v in pos_count["summary"].items():
        print(f"  [HLA 1M Count {k}] {v['median_query_s']*1e3:.1f} ns/q (wall={v['median_wall_s']:.3f}s)", flush=True)

    # Consistent-donor HLA voting refresh (--all-agg, 3 reps)
    hla_voting = {}
    for wname, sarg, maxr, fq in [
        ("HLA_step1_bal2k", "1", "2000", bal_fq),
        ("HLA_minw4_bal2k", "-4", "2000", bal_fq),
        ("HLA_step5_bal2k", "5", "2000", bal_fq),
        ("HLA_minw4_all15k", "-4", "0", all_fq),
        ("HLA_step5_all15k", "5", "0", all_fq),
    ]:
        res_v = parse_chain_all_agg(run_cmd([
            CHAIN_DEC, CACHE_HLA / "cdc.idx", CACHE_HLA / "reg47.idx", CACHE_HLA / "reg47.idx", CACHE_HLA / "reg47.idx",
            CACHE_HLA / "pf2_dense", sarg, maxr, "3", "--clmt", CACHE_HLA / "clmt.idx", "--core-only", "--all-agg", fq
        ]))
        hla_voting[wname] = res_v
        bc = min(res_v["summary"][a]["CLMT_tile_chain"]["median_s"] for a in ("radix", "hash", "stream"))
        bp = min(res_v["summary"][a]["PF2_unitig_chain"]["median_s"] for a in ("radix", "hash", "stream"))
        print(f"  [{wname}] best CLMT={bc:.3f}s vs PF2={bp:.3f}s ({bp/bc:.2f}x)", flush=True)

    # Small HLA panels N in {250, 1000, 4000} (disk crossover + CLMT/CDC/PF2 voting)
    hla_recs = read_fa(hla_fa)
    w_sm = V2 / "work_hla_small"
    shutil.rmtree(w_sm, ignore_errors=True)
    w_sm.mkdir(parents=True)
    small_panels = {}
    for N in (250, 1000, 4000):
        sn = w_sm / f"N{N}"
        sn.mkdir(parents=True)
        sub_recs = hla_recs[:N]
        sub_fa = sn / "ref.fa"
        write_fa(sub_recs, sub_fa)
        (sn / "ids").write_text("\n".join(nm for nm, _ in sub_recs) + "\n")
        run_cmd([BUILD_PANEL, sub_fa, "-23", "-23", sn / "clmt.idx", "clmt"])
        run_cmd([BUILD_PANEL, sub_fa, "0", "0", sn / "cdc.idx", "cdc"])
        run_cmd([SERVE_DEC, "build", "move_rlzsa", sn / "move_rlzsa.idx", hla_q, sub_fa], cwd=sn)
        run_cmd([SERVE_DEC, "build", "move_move", sn / "move_move.idx", hla_q, sub_fa], cwd=sn)
        pf_d = sn / "pf2_dense"
        pf_d.mkdir()
        run_cmd([PF_BIN, "index", "-r", sub_fa, "-o", pf_d, "-k", "15", "-p", "4",
                 "--noClip", "--keepDuplicates", "--keepFixedFasta"])
        v_s1 = parse_chain_all_agg(run_cmd([
            CHAIN_DEC, sn / "cdc.idx", "/nonexistent", "/nonexistent", "/nonexistent",
            pf_d, "1", "2000", "3", "--clmt", sn / "clmt.idx", "--core-only", "--no-reg47", "--all-agg", bal_fq
        ]))
        v_mw = parse_chain_all_agg(run_cmd([
            CHAIN_DEC, sn / "cdc.idx", "/nonexistent", "/nonexistent", "/nonexistent",
            pf_d, "-4", "2000", "3", "--clmt", sn / "clmt.idx", "--core-only", "--no-reg47", "--all-agg", bal_fq
        ]))
        sizes = {
            "clmt_bytes": (sn / "clmt.idx").stat().st_size,
            "cdc_bytes": (sn / "cdc.idx").stat().st_size,
            "move_move_bytes": (sn / "move_move.idx").stat().st_size,
            "move_rlzsa_bytes": (sn / "move_rlzsa.idx").stat().st_size,
            "pf2_dense_bytes": dir_bytes(pf_d),
        }
        small_panels[str(N)] = {"sizes": sizes, "step1": v_s1, "minw4": v_mw}
        bc1 = min(v_s1["summary"][a]["CLMT_tile_chain"]["median_s"] for a in ("radix", "hash", "stream"))
        bp1 = min(v_s1["summary"][a]["PF2_unitig_chain"]["median_s"] for a in ("radix", "hash", "stream"))
        print(f"  [HLA N={N}] CLMT={sizes['clmt_bytes']/1048576:.2f}MiB mv={sizes['move_move_bytes']/1048576:.2f}MiB "
              f"pf2={sizes['pf2_dense_bytes']/1048576:.2f}MiB | s1 CLMT={bc1:.3f}s PF2={bp1:.3f}s ({bp1/bc1:.2f}x)", flush=True)
        shutil.rmtree(sn, ignore_errors=True)
    shutil.rmtree(w_sm, ignore_errors=True)

    res = {
        "governor": governor(), "freq_start_khz": f_start, "freq_end_khz": cpu_freq_khz(),
        "hla_1m_positive_count": pos_count,
        "hla_voting": hla_voting,
        "small_hla_panels": small_panels,
    }
    (RES / "hla_refresh_and_small.json").write_text(json.dumps(res, indent=2) + "\n")
    print("Saved results/hla_refresh_and_small.json", flush=True)


def run_block_3d():
    print("\n=== BLOCK 3D: MHC SCALING N=10..460 (--all-agg VOTING + N=460 UNSORTED/SORTED LOCATE) ===", flush=True)
    f_start = cpu_freq_khz()
    mhc_recs = read_fa(DATA_MHC / "mhc_panel.fa")
    mhc_fq = DATA_MHC / "holdout_2000.fq"

    # Build/reuse 50k holdout 15-mers from mhc_holdout.fa (seed 20261214)
    mhc_q = DATA_MHC / "holdout_50k.queries"
    if not mhc_q.exists():
        h_recs = read_fa(DATA_MHC / "mhc_holdout.fa")
        rng = random.Random(20261214)
        qs = []
        while len(qs) < 50000:
            _, sq = h_recs[len(qs) % len(h_recs)]
            off = rng.randint(0, len(sq) - 15)
            km = sq[off:off + 15]
            if set(km) <= {"A", "C", "G", "T"}:
                qs.append(km)
        mhc_q.write_text("\n".join(qs) + "\n")

    WORK_MHC.mkdir(parents=True, exist_ok=True)
    series = {}
    reg48_overflow_log = None

    for N in (10, 25, 50, 100, 200, 460):
        wn = WORK_MHC / f"N{N}"
        wn.mkdir(parents=True, exist_ok=True)
        ref_fa = wn / "ref.fa"
        if not ref_fa.exists():
            write_fa(mhc_recs[:N], ref_fa)
        if not (wn / "ids").exists():
            (wn / "ids").write_text("\n".join(nm for nm, _ in mhc_recs[:N]) + "\n")
        if not (wn / "clmt.idx").exists():
            run_cmd([BUILD_PANEL, ref_fa, "-23", "-23", wn / "clmt.idx", "clmt"])
        if not (wn / "cdc.idx").exists():
            run_cmd([BUILD_PANEL, ref_fa, "0", "0", wn / "cdc.idx", "cdc"])
        if N <= 50 and not (wn / "reg47.idx").exists():
            run_cmd([BUILD_PANEL, ref_fa, "47", "47", wn / "reg47.idx", "reg47"])
        if N == 100 and reg48_overflow_log is None:
            r_ovf = sp.run(["taskset", "-c", "0", str(BUILD_PANEL), str(ref_fa), "48", "48", str(wn / "reg48.idx"), "reg48"],
                           env=ENV, capture_output=True, text=True)
            reg48_overflow_log = {"returncode": r_ovf.returncode, "stdout": r_ovf.stdout, "stderr": r_ovf.stderr}
            (wn / "reg48.idx").unlink(missing_ok=True)
            print(f"  [MHC N=100 REG48 overflow] rc={r_ovf.returncode} msg={r_ovf.stderr.strip()[:160]}", flush=True)

        pf_d = wn / "pf2_dense"
        if not (pf_d / "ctable.bin").exists():
            shutil.rmtree(pf_d, ignore_errors=True)
            pf_d.mkdir(parents=True)
            run_cmd([PF_BIN, "index", "-r", ref_fa, "-o", pf_d, "-k", "15", "-p", "4",
                     "--noClip", "--keepDuplicates", "--keepFixedFasta"], timeout=3600)

        extra_flags = ["--core-only", "--all-agg"]
        r47_arg = wn / "reg47.idx"
        if N > 50:
            extra_flags.append("--no-reg47")
            r47_arg = Path("/nonexistent")

        v_s1 = parse_chain_all_agg(run_cmd([
            CHAIN_DEC, wn / "cdc.idx", r47_arg, r47_arg, r47_arg,
            pf_d, "1", "2000", "3", "--clmt", wn / "clmt.idx", *extra_flags, mhc_fq
        ], timeout=3600))
        v_mw = parse_chain_all_agg(run_cmd([
            CHAIN_DEC, wn / "cdc.idx", r47_arg, r47_arg, r47_arg,
            pf_d, "-4", "2000", "3", "--clmt", wn / "clmt.idx", *extra_flags, mhc_fq
        ], timeout=3600))

        entry = {"N": N, "voting_step1": v_s1, "voting_minw4": v_mw}
        bc1 = min(v_s1["summary"][a]["CLMT_tile_chain"]["median_s"] for a in ("radix", "hash", "stream"))
        bp1 = min(v_s1["summary"][a]["PF2_unitig_chain"]["median_s"] for a in ("radix", "hash", "stream"))
        bcm = min(v_mw["summary"][a]["CLMT_tile_chain"]["median_s"] for a in ("radix", "hash", "stream"))
        bpm = min(v_mw["summary"][a]["PF2_unitig_chain"]["median_s"] for a in ("radix", "hash", "stream"))
        print(f"  [MHC N={N}] step1 best: CLMT={bc1:.2f}s PF2={bp1:.2f}s ({bp1/bc1:.2f}x) | "
              f"minw4 best: CLMT={bcm:.2f}s PF2={bpm:.2f}s ({bpm/bcm:.2f}x)", flush=True)

        if N == 460:
            if not (wn / "move_rlzsa.idx").exists():
                run_cmd([SERVE_DEC, "build", "move_rlzsa", wn / "move_rlzsa.idx", mhc_q, ref_fa], cwd=wn, timeout=1800)
            if not (wn / "move_move.idx").exists():
                run_cmd([SERVE_DEC, "build", "move_move", wn / "move_move.idx", mhc_q, ref_fa], cwd=wn, timeout=1800)
            loc_arms = [
                ("clmt_decoded", SERVE_DEC, "clmt_decoded", wn / "clmt.idx"),
                ("cdc_decoded", SERVE_DEC, "content_decoded", wn / "cdc.idx"),
                ("pf2_dense", SERVE_DEC, "pf2_dense", pf_d),
                ("move_rlzsa", SERVE_DEC, "move_rlzsa", wn / "move_rlzsa.idx"),
                ("move_move", SERVE_DEC, "move_move", wn / "move_move.idx"),
            ]
            entry["locate_nosort_n3"] = corotated_op(loc_arms, mhc_q, ref_fa, wn, reps=3, op="time_nosort")
            entry["locate_sorted_n3"] = corotated_op(loc_arms, mhc_q, ref_fa, wn, reps=3, op="time")
            print("  [MHC N=460 nosort] " + " | ".join(
                f"{k}={v['median_query_s']:.3f}s" for k, v in entry["locate_nosort_n3"]["summary"].items()), flush=True)
            print("  [MHC N=460 sorted] " + " | ".join(
                f"{k}={v['median_wall_s']:.3f}s[{v['min_wall_s']:.3f}-{v['max_wall_s']:.3f}]"
                for k, v in entry["locate_sorted_n3"]["summary"].items()), flush=True)

        series[str(N)] = entry
        # Save incrementally after every N so nothing is ever lost!
        partial = {
            "governor": governor(), "freq_start_khz": f_start, "freq_end_khz": cpu_freq_khz(),
            "reg48_overflow_log": reg48_overflow_log, "series": series,
        }
        (RES / "mhc_scaling_v2.json").write_text(json.dumps(partial, indent=2) + "\n")

    print("Saved results/mhc_scaling_v2.json", flush=True)


if __name__ == "__main__":
    t0 = time.perf_counter()
    run_block_3c()
    run_block_3d()
    print(f"\nBLOCK 3C+3D COMPLETE in {(time.perf_counter()-t0)/60:.1f} min.", flush=True)
