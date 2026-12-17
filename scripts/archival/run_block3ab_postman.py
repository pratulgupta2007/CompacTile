#!/usr/bin/env python3
"""Block 3A & 3B (Bare-Metal Postman, pinned single-core, sequential):
  3A: Matched-length orientation & internal-inversion benchmark on real 10 chr19 loci + HLA 3.66.
      Pairs: CLMT r in {15, 23, 31} (~31, 47, 63 bp) vs Forward CDC min in {16, 32, 48}, mod=16 (~32, 48, 64 bp).
      Treatments: orig (0%), flip5 (5% whole records RC), flip50 (50% whole records RC),
                  inv30_half (30% internal inversion in 50% of records, preserving flanks).
      Measures disk, distinct tiles, heavy anchors for all 6 configs x 4 treatments, PLUS
      co-rotated Locate (n=6 on primary r=23 vs min=32 and r=31 vs min=48; n=3 on r=15 vs min=16)
      and voting (--all-agg) on orig & flip50 for primary pairs.
  3B: Shuffled chr19 complete refresh (uniform full-locus 50,838 Locate queries & 2,000 voting reads):
      Co-rotated Locate (n=6, all 8 arms) + all 3 voting schedules (step=1, min_w4, step=5) with --all-agg (n=3).
"""
from pathlib import Path
import json, os, re, shutil, statistics as st, subprocess as sp, time

os.sched_setaffinity(0, {0})
ENV = dict(os.environ, LC_ALL="C", OMP_NUM_THREADS="1", RAYON_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")

V2 = Path.home() / "tesslocate_v2"
BUILD = V2 / "build"
RES = V2 / "results"
UNIFIED = Path.home() / "postman_unified_20261213"
TABLE6 = Path.home() / "table6_clean_mFB45YsV/table6"
C19_SHUF = V2 / "data/chr19_shuffled"
HLA_BAL = V2 / "data/hla_balanced"

PF_BIN = UNIFIED / "bin/pufferfish"
SPARSIFY_BIN = UNIFIED / "bin/sparsify_ctg_table"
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


def run_cmd(cmd, cwd=None, timeout=1800):
    r = sp.run(["taskset", "-c", "0", *map(str, cmd)], cwd=cwd, env=ENV, capture_output=True, text=True, timeout=timeout)
    if r.returncode != 0:
        raise RuntimeError((list(map(str, cmd)), r.returncode, r.stdout[-1500:], r.stderr[-3000:]))
    return r.stdout + "\n" + r.stderr


def rc_dna(s: str) -> str:
    return s.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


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


def apply_treatment(recs, treat: str):
    out = []
    for i, (nm, sq) in enumerate(recs):
        if treat == "orig":
            out.append((nm, sq))
        elif treat == "flip5":
            out.append((nm, rc_dna(sq) if (i % 20 == 1) else sq))
        elif treat == "flip50":
            out.append((nm, rc_dna(sq) if (i % 2 == 1) else sq))
        elif treat == "inv30_half":
            if i % 2 == 1 and len(sq) >= 200:
                a = int(0.35 * len(sq))
                b = int(0.65 * len(sq))
                out.append((nm, sq[:a] + rc_dna(sq[a:b]) + sq[b:]))
            else:
                out.append((nm, sq))
        else:
            raise ValueError(treat)
    return out


def build_tess(fa: Path, idx_path: Path, cfg_name: str):
    # cfg_name: clmt_r15, clmt_r23, clmt_r31, cdc_m16, cdc_m32, cdc_m48, reg20, reg47
    if cfg_name.startswith("clmt_r"):
        r = int(cfg_name.split("r")[1])
        out = run_cmd([BUILD_PANEL, fa, str(-r), str(-r), idx_path, cfg_name])
    elif cfg_name.startswith("cdc_m"):
        m = int(cfg_name.split("m")[1])
        out = run_cmd([BUILD_PANEL, fa, "0", "0", idx_path, cfg_name, str(m), "16"])
    elif cfg_name.startswith("reg"):
        w = int(cfg_name[3:])
        out = run_cmd([BUILD_PANEL, fa, str(w), str(w), idx_path, cfg_name])
    else:
        raise ValueError(cfg_name)
    ln = [l for l in out.splitlines() if l.startswith(cfg_name + ",")][-1]
    parts = ln.split(",")
    return {
        "tiles": int(parts[2]), "heavy": int(parts[3]),
        "heavy_bytes": int(parts[4]), "light_bytes": int(parts[5]),
        "other_bytes": int(parts[6]), "index_bytes": int(parts[7]),
    }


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


def corotated_locate(arms_spec, qfile: Path, ref_fa: Path, work_dir: Path, reps: int = 6, op: str = "time"):
    """arms_spec: list of (name, bin_path, serve_arm, idx_path)"""
    rss_tmp = work_dir / ".rss"
    # Warm page cache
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
    # Verify digest equality across all arms
    digs = {r["digest"] for r in rows}
    assert len(digs) == 1, f"Locate digest mismatch: {digs}"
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


def run_block_3a():
    print("\n=== BLOCK 3A: MATCHED-LENGTH ORIENTATION & INTERNAL-INVERSION BENCHMARK ===", flush=True)
    f_start = cpu_freq_khz()
    w = V2 / "work_3a"
    shutil.rmtree(w, ignore_errors=True)
    w.mkdir(parents=True)

    configs = ["clmt_r15", "cdc_m16", "clmt_r23", "cdc_m32", "clmt_r31", "cdc_m48"]
    treatments = ["orig", "flip5", "flip50", "inv30_half"]

    # 1. HLA 3.66
    hla_recs = read_fa(UNIFIED / "HLA_inputs/ref.fa")
    hla_q = UNIFIED / "HLA_inputs/NA11995.queries"
    hla_fq = HLA_BAL / "balanced_2000.fq"
    hla_out = {"builds": {}, "locate": {}, "voting": {}}

    for treat in treatments:
        tw = w / f"hla_{treat}"
        tw.mkdir(parents=True)
        t_recs = apply_treatment(hla_recs, treat)
        t_fa = tw / "ref.fa"
        write_fa(t_recs, t_fa)
        (tw / "ids").write_text("\n".join(nm for nm, _ in t_recs) + "\n")
        hla_out["builds"][treat] = {}
        for cfg in configs:
            hla_out["builds"][treat][cfg] = build_tess(t_fa, tw / f"{cfg}.idx", cfg)
        print(f"  [HLA {treat}] " + " | ".join(
            f"{c}={hla_out['builds'][treat][c]['index_bytes']/1048576:.2f}MiB({hla_out['builds'][treat][c]['tiles']}t)"
            for c in configs), flush=True)

        # Co-rotated Locate: n=6 on primary pairs (r23 vs m32, r31 vs m48), n=3 on (r15 vs m16)
        if treat in ("orig", "flip50", "inv30_half"):
            arms_6 = [
                ("clmt_r23", SERVE_DEC, "clmt_decoded", tw / "clmt_r23.idx"),
                ("cdc_m32", SERVE_DEC, "content_decoded", tw / "cdc_m32.idx"),
                ("clmt_r31", SERVE_DEC, "clmt_decoded", tw / "clmt_r31.idx"),
                ("cdc_m48", SERVE_DEC, "content_decoded", tw / "cdc_m48.idx"),
            ]
            hla_out["locate"][treat] = corotated_locate(arms_6, hla_q, t_fa, tw, reps=6)
            arms_3 = [
                ("clmt_r15", SERVE_DEC, "clmt_decoded", tw / "clmt_r15.idx"),
                ("cdc_m16", SERVE_DEC, "content_decoded", tw / "cdc_m16.idx"),
            ]
            r3 = corotated_locate(arms_3, hla_q, t_fa, tw, reps=3)
            hla_out["locate"][treat]["summary"].update(r3["summary"])
            hla_out["locate"][treat]["rows"].extend(r3["rows"])

        # Voting (--all-agg, --core-only --no-reg47) on orig & flip50 for primary pairs (r23 vs m32, r31 vs m48)
        if treat in ("orig", "flip50"):
            pf_dir = V2 / "cache_hla/pf2_dense" if treat == "orig" else (tw / "pf2_dense")
            if treat != "orig":
                pf_dir.mkdir(parents=True)
                run_cmd([PF_BIN, "index", "-r", t_fa, "-o", pf_dir, "-k", "15", "-p", "4",
                         "--noClip", "--keepDuplicates", "--keepFixedFasta"])
            v23 = parse_chain_all_agg(run_cmd([
                CHAIN_DEC, tw / "cdc_m32.idx", "/nonexistent", "/nonexistent", "/nonexistent",
                pf_dir, "1", "2000", "3", "--clmt", tw / "clmt_r23.idx", "--core-only", "--no-reg47", "--all-agg", hla_fq
            ]))
            v31 = parse_chain_all_agg(run_cmd([
                CHAIN_DEC, tw / "cdc_m48.idx", "/nonexistent", "/nonexistent", "/nonexistent",
                pf_dir, "1", "2000", "3", "--clmt", tw / "clmt_r31.idx", "--core-only", "--no-reg47", "--all-agg", hla_fq
            ]))
            hla_out["voting"][treat] = {"r23_vs_m32": v23, "r31_vs_m48": v31}
        shutil.rmtree(tw, ignore_errors=True)

    # 2. All 10 HPRC chr19 loci (using shuffled reads/queries from Block 2)
    freeze = json.loads((TABLE6 / "frozen.json").read_text())
    c19_out = {"pooled_builds": {}, "per_locus_builds": {}, "pooled_locate": {}}
    for treat in treatments:
        c19_out["pooled_builds"][treat] = {c: {"tiles": 0, "heavy": 0, "index_bytes": 0} for c in configs}
        c19_out["per_locus_builds"][treat] = {}
        if treat in ("orig", "flip50", "inv30_half"):
            c19_out["pooled_locate"][treat] = {c: {"wall_s": 0.0, "query_s": 0.0} for c in configs}
        for row in freeze["rows"]:
            locus = row["locus"]
            src_dir = C19_SHUF / locus
            recs = read_fa(src_dir / "ref.fa")
            t_recs = apply_treatment(recs, treat)
            lw = w / f"c19_{treat}_{locus}"
            lw.mkdir(parents=True)
            t_fa = lw / "ref.fa"
            write_fa(t_recs, t_fa)
            (lw / "ids").write_text("\n".join(nm for nm, _ in t_recs) + "\n")
            c19_out["per_locus_builds"][treat][locus] = {}
            for cfg in configs:
                b = build_tess(t_fa, lw / f"{cfg}.idx", cfg)
                c19_out["per_locus_builds"][treat][locus][cfg] = b
                pb = c19_out["pooled_builds"][treat][cfg]
                pb["tiles"] += b["tiles"]; pb["heavy"] += b["heavy"]; pb["index_bytes"] += b["index_bytes"]
            if treat in ("orig", "flip50", "inv30_half"):
                qf = src_dir / "locate_50838.queries"
                arms_6 = [
                    ("clmt_r23", SERVE_DEC, "clmt_decoded", lw / "clmt_r23.idx"),
                    ("cdc_m32", SERVE_DEC, "content_decoded", lw / "cdc_m32.idx"),
                    ("clmt_r31", SERVE_DEC, "clmt_decoded", lw / "clmt_r31.idx"),
                    ("cdc_m48", SERVE_DEC, "content_decoded", lw / "cdc_m48.idx"),
                ]
                loc6 = corotated_locate(arms_6, qf, t_fa, lw, reps=6)
                arms_3 = [
                    ("clmt_r15", SERVE_DEC, "clmt_decoded", lw / "clmt_r15.idx"),
                    ("cdc_m16", SERVE_DEC, "content_decoded", lw / "cdc_m16.idx"),
                ]
                loc3 = corotated_locate(arms_3, qf, t_fa, lw, reps=3)
                for c in ("clmt_r23", "cdc_m32", "clmt_r31", "cdc_m48"):
                    c19_out["pooled_locate"][treat][c]["wall_s"] += loc6["summary"][c]["median_wall_s"]
                    c19_out["pooled_locate"][treat][c]["query_s"] += loc6["summary"][c]["median_query_s"]
                for c in ("clmt_r15", "cdc_m16"):
                    c19_out["pooled_locate"][treat][c]["wall_s"] += loc3["summary"][c]["median_wall_s"]
                    c19_out["pooled_locate"][treat][c]["query_s"] += loc3["summary"][c]["median_query_s"]
            shutil.rmtree(lw, ignore_errors=True)
        print(f"  [chr19 {treat}] " + " | ".join(
            f"{c}={c19_out['pooled_builds'][treat][c]['index_bytes']/1048576:.2f}MiB({c19_out['pooled_builds'][treat][c]['tiles']}t)"
            for c in configs), flush=True)

    res = {
        "governor": governor(), "freq_start_khz": f_start, "freq_end_khz": cpu_freq_khz(),
        "hla": hla_out, "chr19": c19_out,
    }
    (RES / "orientation_matched.json").write_text(json.dumps(res, indent=2) + "\n")
    shutil.rmtree(w, ignore_errors=True)
    print("Saved results/orientation_matched.json", flush=True)


def run_block_3b():
    print("\n=== BLOCK 3B: SHUFFLED CHR19 COMPLETE REFRESH (LOCATE n=6 + ALL 3 VOTING SCHEDULES) ===", flush=True)
    f_start = cpu_freq_khz()
    w = V2 / "work_3b"
    shutil.rmtree(w, ignore_errors=True)
    w.mkdir(parents=True)
    freeze = json.loads((TABLE6 / "frozen.json").read_text())
    per_locus = []

    for row in freeze["rows"]:
        locus = row["locus"]
        src_dir = C19_SHUF / locus
        lw = w / locus
        lw.mkdir(parents=True)
        ref_fa = src_dir / "ref.fa"
        qfile = src_dir / "locate_50838.queries"
        vfq = src_dir / "voting_2000.fq"
        shutil.copy(src_dir / "ids", lw / "ids")

        b_clmt = build_tess(ref_fa, lw / "clmt.idx", "clmt_r23")
        b_cdc = build_tess(ref_fa, lw / "cdc.idx", "cdc_m32")
        b_r20 = build_tess(ref_fa, lw / "reg20.idx", "reg20")
        b_r47 = build_tess(ref_fa, lw / "reg47.idx", "reg47")

        # Move-r builds
        run_cmd([SERVE_DEC, "build", "move_rlzsa", lw / "move_rlzsa.idx", qfile, ref_fa], cwd=lw)
        run_cmd([SERVE_DEC, "build", "move_move", lw / "move_move.idx", qfile, ref_fa], cwd=lw)

        # PF2 dense + sbv4 builds
        pf_d = lw / "pf2_dense"
        pf_d.mkdir()
        run_cmd([PF_BIN, "index", "-r", ref_fa, "-o", pf_d, "-k", "15", "-p", "1",
                 "--noClip", "--keepDuplicates", "--keepFixedFasta"])
        pf_s = lw / "pf2_sbv4"
        shutil.rmtree(pf_s, ignore_errors=True)
        run_cmd([SPARSIFY_BIN, "-i", pf_d, "-o", pf_s, "strided-bv", "--stride", "4"])
        for f in pf_s.glob("*/*"):
            if f.is_file() and not (pf_s / f.name).exists():
                (pf_s / f.name).symlink_to(f.relative_to(pf_s))

        arms = [
            ("clmt_packed", SERVE_PACK, "clmt_packed", lw / "clmt.idx"),
            ("clmt_decoded", SERVE_DEC, "clmt_decoded", lw / "clmt.idx"),
            ("cdc_decoded", SERVE_DEC, "content_decoded", lw / "cdc.idx"),
            ("reg20_packed", SERVE_PACK, "regular_packed", lw / "reg20.idx"),
            ("move_rlzsa", SERVE_DEC, "move_rlzsa", lw / "move_rlzsa.idx"),
            ("move_move", SERVE_DEC, "move_move", lw / "move_move.idx"),
            ("pf2_dense", SERVE_DEC, "pf2_dense", pf_d),
            ("pf2_sbv4", SERVE_DEC, "pf2_sbv4", pf_s),
        ]
        loc = corotated_locate(arms, qfile, ref_fa, lw, reps=6)

        voting = {}
        for sname, sarg in [("step1", "1"), ("minw4", "-4"), ("step5", "5")]:
            voting[sname] = parse_chain_all_agg(run_cmd([
                CHAIN_DEC, lw / "cdc.idx", lw / "reg47.idx", lw / "reg47.idx", lw / "reg47.idx",
                pf_d, sarg, "2000", "3", "--clmt", lw / "clmt.idx", "--core-only", "--all-agg", vfq
            ]))
        per_locus.append({
            "locus": locus, "donor": row["donor"],
            "builds": {"clmt": b_clmt, "cdc": b_cdc, "reg20": b_r20, "reg47": b_r47},
            "locate": loc, "voting": voting,
        })
        c_s1 = min(voting["step1"]["summary"][a]["CLMT_tile_chain"]["median_s"] for a in ("radix", "hash", "stream"))
        p_s1 = min(voting["step1"]["summary"][a]["PF2_unitig_chain"]["median_s"] for a in ("radix", "hash", "stream"))
        print(f"  [chr19 {locus}] loc_clmt={loc['summary']['clmt_decoded']['median_wall_s']:.3f}s "
              f"loc_pf2={loc['summary']['pf2_dense']['median_wall_s']:.3f}s | "
              f"vote_s1 best: CLMT={c_s1:.3f}s PF2={p_s1:.3f}s ({p_s1/c_s1:.2f}x)", flush=True)
        shutil.rmtree(lw, ignore_errors=True)

    # Pooled voting summary across all 10 loci
    pooled_voting = {}
    for sname in ("step1", "minw4", "step5"):
        pooled_voting[sname] = {}
        for agg in ("radix", "hash", "stream"):
            pooled_voting[sname][agg] = {}
            for arm in ("CLMT_tile_chain", "CDC_tile_chain", "REG47_tile_chain", "PF2_unitig_chain"):
                s_tot = sum(x["voting"][sname]["summary"][agg][arm]["median_s"] for x in per_locus)
                s_lkp = sum(x["voting"][sname]["summary"][agg][arm]["median_lookup_chain_s"] for x in per_locus)
                s_prj = sum(x["voting"][sname]["summary"][agg][arm]["median_project_s"] for x in per_locus)
                s_agg = sum(x["voting"][sname]["summary"][agg][arm]["median_agg_s"] for x in per_locus)
                s_dir = sum(x["voting"][sname]["summary"][agg][arm]["direct_proj"] for x in per_locus)
                s_def = sum(x["voting"][sname]["summary"][agg][arm]["deferred_proj"] for x in per_locus)
                pooled_voting[sname][agg][arm] = {
                    "sum_median_s": s_tot, "sum_lookup_s": s_lkp, "sum_project_s": s_prj, "sum_agg_s": s_agg,
                    "direct_proj": s_dir, "deferred_proj": s_def, "rho": s_dir / s_def,
                }

    pooled_locate = {}
    for arm in ("clmt_packed", "clmt_decoded", "cdc_decoded", "reg20_packed", "move_rlzsa", "move_move", "pf2_dense", "pf2_sbv4"):
        pooled_locate[arm] = {
            "sum_wall_s": sum(x["locate"]["summary"][arm]["median_wall_s"] for x in per_locus),
            "sum_query_s": sum(x["locate"]["summary"][arm]["median_query_s"] for x in per_locus),
            "sum_load_ms": sum(x["locate"]["summary"][arm]["median_load_ms"] for x in per_locus),
            "max_rss_kib": max(x["locate"]["summary"][arm]["median_rss_kib"] for x in per_locus),
        }

    res = {
        "governor": governor(), "freq_start_khz": f_start, "freq_end_khz": cpu_freq_khz(),
        "pooled_locate": pooled_locate, "pooled_voting": pooled_voting, "per_locus": per_locus,
    }
    (RES / "chr19_shuffled_suite.json").write_text(json.dumps(res, indent=2) + "\n")
    shutil.rmtree(w, ignore_errors=True)
    print("Saved results/chr19_shuffled_suite.json", flush=True)


if __name__ == "__main__":
    import sys
    t0 = time.perf_counter()
    if "--3b-only" not in sys.argv:
        run_block_3a()
    run_block_3b()
    print(f"\nBLOCK 3A+3B COMPLETE in {(time.perf_counter()-t0)/60:.1f} min.", flush=True)
