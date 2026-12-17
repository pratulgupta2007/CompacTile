#!/usr/bin/env python3
"""U1 + U2 (Bare-Metal Postman, pinned single-core, sequential):
  U1 (k=15, w=4): Single-Lookup Canonical Layer 2 + Branchless Split-Origin CLMT & CDC (`IndexV2`):
      - Builds CLMT_v2 (r=23) and CDC_v2 (min=32) on HLA 3.66, MHC N=50 & N=460, 10 shuffled chr19 loci
      - Co-rotated Locate (sorted/unsorted), Count, and 1M Absent vs. Pufferfish2 dense
      - Co-rotated Exact Deferred Voting (step=1 & min_w4; caps none, 10x, 5x, 2x; radix/hash/stream)
        with 100% per-read elementwise verification
      - Saves results/u1_v2_k15.json

  U2 (k=31, w=8): Live 64-bit IndexV2 vs. native Pufferfish2 -k 31 & piscem 0.25.0 --dict sshash:
      - Panels: HLA 3.66 (28,533 alleles, 139.2 Mbp), MHC N=100 (477 Mbp), MHC N=460 (2.20 Gbp)
      - Builds CLMT_v2 (k=31, w=8, r=23), CDC_v2 (k=31, w=8, min=32), Pufferfish2 dense (-k 31),
        and piscem --dict sshash (-k 31 & -k 15) with build time, peak RSS, and disk bytes
      - Co-rotated live k=31 Locate (50k donor + 1M absent) + Exact Deferred Voting (step=1 & min_w4,
        caps none & 2x, radix/hash/stream) with 100% elementwise verification!
      - Saves results/u2_v2_k31.json
"""
from pathlib import Path
import json, os, random, re, resource, shutil, statistics as st, subprocess as sp, sys, time

os.sched_setaffinity(0, {0})
try:
    soft, hard = resource.getrlimit(resource.RLIMIT_NOFILE)
    resource.setrlimit(resource.RLIMIT_NOFILE, (min(max(soft, 4096), hard), hard))
except Exception:
    pass

ENV = dict(os.environ, LC_ALL="C", OMP_NUM_THREADS="1", RAYON_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
V2 = Path.home() / "tesslocate_v2"
BUILD = V2 / "build"
RES = V2 / "results"
UNIFIED = Path.home() / "postman_unified_20261213"
WORK_MHC = V2 / "work_mhc"
C19_SHUF = V2 / "data/chr19_shuffled"
HLA_BAL = V2 / "data/hla_balanced"
CACHE_HLA = V2 / "cache_hla"
WORK_V2 = V2 / "work_v2"
BENCH_V2 = BUILD / "bench_v2"
PF_BIN = UNIFIED / "bin/pufferfish"
PISCEM = BUILD / "piscem"
MEASURE = BUILD / "measure"

PF2_DENSE_NEEDED = (
    "info.json mphf.bin seq.bin refseq.bin reflengths.bin refAccumLengths.bin "
    "complete_ref_lens.bin rank.bin pos.bin ctable.bin ctg_offsets.bin"
).split()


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


def run_measured(cmd, rss_tmp: Path, timeout=7200):
    t0 = time.monotonic_ns()
    r = sp.run(["taskset", "-c", "0", str(MEASURE), str(rss_tmp), *map(str, cmd)],
               env=ENV, capture_output=True, text=True, timeout=timeout)
    dt = (time.monotonic_ns() - t0) / 1e9
    if r.returncode != 0:
        raise RuntimeError((list(map(str, cmd)), r.returncode, r.stdout[-1500:], r.stderr[-3000:]))
    rss_kib = int(rss_tmp.read_text().strip().split()[-1])
    return dt, rss_kib, r.stdout + "\n" + r.stderr


def run_cmd(cmd, timeout=3600):
    r = sp.run(["taskset", "-c", "0", *map(str, cmd)], env=ENV, capture_output=True, text=True, timeout=timeout)
    if r.returncode != 0:
        raise RuntimeError((list(map(str, cmd)), r.returncode, r.stdout[-1500:], r.stderr[-3000:]))
    return r.stdout + "\n" + r.stderr


def parse_kv_line(ln: str):
    d = {}
    for tok in ln.split()[1:]:
        if "=" not in tok:
            continue
        k, v = tok.split("=", 1)
        if k in ("mode", "task", "arm", "agg", "digest"):
            d[k] = v
        else:
            try:
                d[k] = float(v) if "." in v else int(v)
            except ValueError:
                d[k] = v
    return d


def build_v2(mode: str, out_idx: Path, ref_fa: Path, k: int, w: int, param: int, rss_tmp: Path):
    dt, rss_kib, out = run_measured([BENCH_V2, "build", mode, out_idx, ref_fa, str(k), str(w), str(param)], rss_tmp)
    rec = {}
    for ln in out.splitlines():
        if ln.startswith("BUILD "):
            rec = parse_kv_line(ln)
    rec["wall_s"] = dt
    rec["rss_kib"] = rss_kib
    return rec


def run_locate_v2(clmt_idx: Path, cdc_idx: Path, pf2_dir, k: int, reps: int, q_file: Path, abs_file="none", packed=False):
    cmd = [BENCH_V2, "locate", clmt_idx, cdc_idx, str(pf2_dir), str(k), str(reps), q_file, str(abs_file)]
    if packed:
        cmd.append("--packed")
    out = run_cmd(cmd)
    res = {"tasks": {}}
    for ln in out.splitlines():
        if ln.startswith("LOCATE_VERIFY="):
            res["verify"] = ln.strip()
            for tok in ln.split()[1:]:
                kk, vv = tok.split("=")
                res[kk] = float(vv) if "." in vv else int(vv)
        elif ln.startswith("LOCATE_SUMMARY "):
            d = parse_kv_line(ln)
            res["tasks"].setdefault(d["task"], {})[d["arm"]] = {
                "median_s": d["median_s"], "ns_per_q": d["ns_per_q"],
            }
    return res


def run_voting_v2(clmt_idx: Path, cdc_idx: Path, pf2_dir, k: int, step: int, fq: Path, cap: int = 0, reps: int = 3, max_reads: int = 2000):
    cmd = [BENCH_V2, "voting", clmt_idx, cdc_idx, str(pf2_dir), str(k), str(step), str(max_reads), str(reps), fq, "--all-agg"]
    if cap > 0:
        cmd += ["--seed-cap", str(cap)]
    out = run_cmd(cmd)
    cap_stats = {}
    summary = {}
    verify = ""
    for ln in out.splitlines():
        if ln.startswith("ELEMENTWISE_VERIFY="):
            verify = ln.strip()
        elif ln.startswith("SEED_CAP_STATS "):
            cap_stats = parse_kv_line(ln)
        elif ln.startswith("VOTE_SUMMARY "):
            d = parse_kv_line(ln)
            summary.setdefault(d["agg"], {})[d["arm"]] = d
    best = {}
    for arm in next(iter(summary.values())).keys():
        best_s, best_agg = min((summary[agg][arm]["median_s"], agg) for agg in summary)
        best[arm] = {"median_s": best_s, "agg": best_agg}
    res = {
        "verify": verify,
        "cap_stats": cap_stats,
        "summary": summary,
        "best": best,
    }
    if "PF2_unitig_chain" in best and "CLMT_v2" in best:
        res["speedup_pf2_over_clmt"] = best["PF2_unitig_chain"]["median_s"] / best["CLMT_v2"]["median_s"]
        d_clmt = summary["radix"]["CLMT_v2"]["deferred"]
        d_pf2 = summary["radix"]["PF2_unitig_chain"]["deferred"]
        res["work_ratio_pf2_over_clmt"] = (d_pf2 / d_clmt) if d_clmt else 1.0
    if "CDC_v2" in best and "CLMT_v2" in best:
        res["ratio_cdc_over_clmt"] = best["CDC_v2"]["median_s"] / best["CLMT_v2"]["median_s"]
    return res


def gen_kmers_from_fq(fq: Path, k: int, n_queries: int, out_p: Path, seed: int = 20261215):
    if out_p.exists() and sum(1 for _ in out_p.open()) == n_queries:
        return
    rng = random.Random(seed)
    cands = []
    with fq.open() as f:
        while True:
            l1 = f.readline()
            if not l1: break
            seq = f.readline().strip().upper()
            f.readline(); f.readline()
            if len(seq) < k: continue
            for pos in range(0, len(seq) - k + 1, 3):
                sub = seq[pos:pos + k]
                if set(sub) <= {"A", "C", "G", "T"}:
                    cands.append(sub)
    rng.shuffle(cands)
    chosen = cands[:n_queries]
    while len(chosen) < n_queries:
        chosen.append(rng.choice(cands))
    out_p.write_text("\n".join(chosen) + "\n")


def gen_absent_kmers(k: int, n_queries: int, out_p: Path, seed: int = 99991):
    if out_p.exists() and sum(1 for _ in out_p.open()) == n_queries:
        return
    rng = random.Random(seed)
    alphabet = "ACGT"
    with out_p.open("w") as f:
        for _ in range(n_queries):
            f.write("".join(rng.choice(alphabet) for _ in range(k)) + "\n")


def measure_serve_rss(arm: str, path: Path, k: int, q_file: Path, rss_tmp: Path, packed: bool = False):
    cmd = [BENCH_V2, "rss", arm, path, str(k), q_file]
    if packed:
        cmd.append("--packed")
    dt, rss_kib, out = run_measured(cmd, rss_tmp)
    rec = {}
    for ln in out.splitlines():
        if ln.startswith("RSS_RUN "):
            rec = parse_kv_line(ln)
    rec["wall_s"] = dt
    rec["rss_kib"] = rss_kib
    rec["rss_mib"] = round(rss_kib / 1024.0, 2)
    return rec


def run_u1():
    print("\n================ U1: CANONICAL 1-LOOKUP + BRANCHLESS SPLIT-ORIGIN (k=15, w=4) ================", flush=True)
    w = WORK_V2 / "u1_k15"
    w.mkdir(parents=True, exist_ok=True)
    rss_tmp = w / ".rss"
    out_json = RES / "u1_v2_k15.json"

    res = {
        "host": {"governor": governor(), "freq_start_khz": cpu_freq_khz()},
        "builds": {},
        "locate": {},
        "voting": {},
    }

    hla_fa = UNIFIED / "HLA_inputs/ref.fa"
    hla_pf2 = CACHE_HLA / "pf2_dense"
    hla_fq = HLA_BAL / "balanced_2000.fq"
    hla_q15 = UNIFIED / "HLA_inputs/queries"
    if not hla_q15.exists():
        hla_q15 = w / "hla_50k_k15.q"
        gen_kmers_from_fq(hla_fq, 15, 50000, hla_q15)
    abs_1m_k15 = w / "absent_1m_k15.q"
    gen_absent_kmers(15, 1_000_000, abs_1m_k15)

    mhc_fq = WORK_MHC / "mhc_holdout_2k.fq"
    mhc_q15 = WORK_MHC / "mhc_holdout_50k.queries"
    if not mhc_q15.exists():
        mhc_q15 = w / "mhc_50k_k15.q"
        gen_kmers_from_fq(mhc_fq, 15, 50000, mhc_q15)

    # 1. Build CLMT_v2 & CDC_v2 on HLA, MHC N=50, MHC N=460
    panels = [
        ("HLA", hla_fa, hla_pf2, hla_fq, hla_q15, count_fa_records(hla_fa)),
        ("MHC_N50", WORK_MHC / "N50/ref.fa", WORK_MHC / "N50/pf2_dense", mhc_fq, mhc_q15, 50),
        ("MHC_N460", WORK_MHC / "N460/ref.fa", WORK_MHC / "N460/pf2_dense", mhc_fq, mhc_q15, 460),
    ]
    idx_map = {}
    for name, ref_fa, pf2_dir, fq, q_file, N_rec in panels:
        c_idx = w / f"{name}_clmt_v2.idx"
        d_idx = w / f"{name}_cdc_v2.idx"
        print(f"[U1 build] {name}...", flush=True)
        bc = build_v2("clmt", c_idx, ref_fa, 15, 4, 23, rss_tmp)
        bd = build_v2("cdc", d_idx, ref_fa, 15, 4, 32, rss_tmp)
        res["builds"][name] = {"CLMT_v2": bc, "CDC_v2": bd}
        idx_map[name] = (c_idx, d_idx, pf2_dir, fq, q_file, N_rec)
        print(f"   CLMT_v2={bc['bytes']/1048576:.2f}MiB ({bc['build_s']:.2f}s) | CDC_v2={bd['bytes']/1048576:.2f}MiB ({bd['build_s']:.2f}s)", flush=True)

    # 2. Co-rotated Locate / Count / Absent + single-process serving RSS on HLA & MHC_N460
    res["serve_rss"] = {}
    for name in ("HLA", "MHC_N460"):
        c_idx, d_idx, pf2_dir, fq, q_file, _ = idx_map[name]
        print(f"[U1 locate] {name} (decoded)...", flush=True)
        loc_dec = run_locate_v2(c_idx, d_idx, pf2_dir, 15, 3, q_file, abs_1m_k15, packed=False)
        res["locate"][name + "_decoded"] = loc_dec
        for tname, arms in loc_dec["tasks"].items():
            print(f"   {tname}: " + " | ".join(f"{a}={v['median_s']:.4f}s ({v['ns_per_q']:.1f}ns)" for a, v in arms.items()), flush=True)
        res["serve_rss"][name] = {
            "CLMT_v2_decoded": measure_serve_rss("clmt", c_idx, 15, q_file, rss_tmp, packed=False),
            "CLMT_v2_packed": measure_serve_rss("clmt", c_idx, 15, q_file, rss_tmp, packed=True),
            "CDC_v2_decoded": measure_serve_rss("cdc", d_idx, 15, q_file, rss_tmp, packed=False),
            "PF2_dense": measure_serve_rss("pf2", pf2_dir, 15, q_file, rss_tmp, packed=False),
        }
        sr = res["serve_rss"][name]
        print(f"   [RSS {name}] CLMT_dec={sr['CLMT_v2_decoded']['rss_mib']}MiB CLMT_pk={sr['CLMT_v2_packed']['rss_mib']}MiB "
              f"CDC_dec={sr['CDC_v2_decoded']['rss_mib']}MiB PF2={sr['PF2_dense']['rss_mib']}MiB", flush=True)

    # 3. Co-rotated Voting (uncapped + capped: none, 10x, 5x, 2x) on MHC_N50, MHC_N460, HLA
    for name in ("MHC_N50", "MHC_N460", "HLA"):
        c_idx, d_idx, pf2_dir, fq, _, N_rec = idx_map[name]
        res["voting"][name] = {}
        caps = [("none", 0), ("10x", 10 * N_rec), ("5x", 5 * N_rec), ("2x", 2 * N_rec)]
        if name == "HLA":
            caps = [("none", 0), ("abs5000", 5000), ("abs1000", 1000)]
        for sched_name, step in (("step1", 1), ("minw4", -4)):
            res["voting"][name][sched_name] = {}
            for cap_label, cap_val in caps:
                print(f"[U1 voting] {name} {sched_name} cap={cap_label} ({cap_val})...", flush=True)
                v = run_voting_v2(c_idx, d_idx, pf2_dir, 15, step, fq, cap=cap_val, reps=3, max_reads=2000)
                res["voting"][name][sched_name][cap_label] = v
                print(f"   -> PF2/CLMT_v2={v.get('speedup_pf2_over_clmt',0):.2f}x work={v.get('work_ratio_pf2_over_clmt',0):.2f}x "
                      f"CDC_v2/CLMT_v2={v.get('ratio_cdc_over_clmt',0):.2f}x "
                      f"CLMT_v2={v['best']['CLMT_v2']} CDC_v2={v['best']['CDC_v2']} PF2={v['best']['PF2_unitig_chain']}", flush=True)
        out_json.write_text(json.dumps(res, indent=2))

    # 4. 10 shuffled chr19 loci (build + voting uncapped & 10x/5x/2x + pooled summary)
    c19_cache = V2 / "cache_chr19"
    loci = sorted(p.name for p in C19_SHUF.iterdir() if p.is_dir() and p.name.startswith("chr19_"))
    res["voting"]["chr19"] = {}
    for loc in loci:
        ldir = C19_SHUF / loc
        ref_fa = ldir / "ref.fa"
        fq = ldir / "voting_2000.fq"
        pf2_dir = c19_cache / loc / "pf2_dense"
        N_rec = count_fa_records(ref_fa)
        c_idx = w / f"c19_{loc}_clmt_v2.idx"
        d_idx = w / f"c19_{loc}_cdc_v2.idx"
        bc = build_v2("clmt", c_idx, ref_fa, 15, 4, 23, rss_tmp)
        bd = build_v2("cdc", d_idx, ref_fa, 15, 4, 32, rss_tmp)
        res["builds"][f"chr19_{loc}"] = {"CLMT_v2": bc, "CDC_v2": bd}
        res["voting"]["chr19"][loc] = {"N": N_rec}
        for sched_name, step in (("step1", 1), ("minw4", -4)):
            res["voting"]["chr19"][loc][sched_name] = {}
            for cap_label, cap_val in (("none", 0), ("10x", 10 * N_rec), ("5x", 5 * N_rec), ("2x", 2 * N_rec)):
                v = run_voting_v2(c_idx, d_idx, pf2_dir, 15, step, fq, cap=cap_val, reps=3, max_reads=2000)
                res["voting"]["chr19"][loc][sched_name][cap_label] = v
        print(f"[U1 chr19] {loc} step1 none={res['voting']['chr19'][loc]['step1']['none']['speedup_pf2_over_clmt']:.2f}x "
              f"2x={res['voting']['chr19'][loc]['step1']['2x']['speedup_pf2_over_clmt']:.2f}x", flush=True)
    # Pooled chr19 summary
    res["voting"]["chr19_pooled"] = {}
    for sched_name in ("step1", "minw4"):
        res["voting"]["chr19_pooled"][sched_name] = {}
        for cap_label in ("none", "10x", "5x", "2x"):
            sum_by_agg = {agg: {arm: 0.0 for arm in ("CLMT_v2", "CDC_v2", "PF2_unitig_chain")} for agg in ("radix", "hash", "stream")}
            tot_c_def = tot_p_def = 0
            for loc in loci:
                v = res["voting"]["chr19"][loc][sched_name][cap_label]
                for agg in ("radix", "hash", "stream"):
                    for arm in ("CLMT_v2", "CDC_v2", "PF2_unitig_chain"):
                        sum_by_agg[agg][arm] += v["summary"][agg][arm]["median_s"]
                tot_c_def += v["summary"]["radix"]["CLMT_v2"]["deferred"]
                tot_p_def += v["summary"]["radix"]["PF2_unitig_chain"]["deferred"]
            best_p = {arm: min((sum_by_agg[agg][arm], agg) for agg in ("radix", "hash", "stream")) for arm in ("CLMT_v2", "CDC_v2", "PF2_unitig_chain")}
            res["voting"]["chr19_pooled"][sched_name][cap_label] = {
                "best": {k: {"sum_s": v[0], "agg": v[1]} for k, v in best_p.items()},
                "speedup_pf2_over_clmt": best_p["PF2_unitig_chain"][0] / best_p["CLMT_v2"][0],
                "work_ratio_pf2_over_clmt": tot_p_def / tot_c_def if tot_c_def else 1.0,
            }
            p_row = res["voting"]["chr19_pooled"][sched_name][cap_label]
            print(f"[U1 chr19 POOLED] {sched_name} cap={cap_label}: PF2/CLMT_v2={p_row['speedup_pf2_over_clmt']:.2f}x work={p_row['work_ratio_pf2_over_clmt']:.2f}x", flush=True)
    # 5. Clean Shuffled Small-HLA Crossover (N=250, 1000, 4000; seed=20261214; symmetric deployed bytes with ids & .bounds & PF2_DENSE_NEEDED)
    print("\n[U1 Small-HLA Clean Shuffled Crossover] N=250, 1000, 4000...", flush=True)
    hla_recs = []
    nm, buf = None, []
    with hla_fa.open() as f:
        for ln in f:
            ln = ln.strip()
            if not ln: continue
            if ln.startswith(">"):
                if nm is not None: hla_recs.append((nm, "".join(buf)))
                nm, buf = ln[1:].split()[0], []
            else:
                buf.append(ln.upper())
        if nm is not None: hla_recs.append((nm, "".join(buf)))
    rng_sh = random.Random(20261214)
    rng_sh.shuffle(hla_recs)
    serve_pk = BUILD / "serve_packed"
    res["small_hla_clean"] = {}
    for N_sub in (250, 1000, 4000):
        sd = w / f"small_hla_N{N_sub}"
        shutil.rmtree(sd, ignore_errors=True)
        sd.mkdir(parents=True)
        sub_fa = sd / "ref.fa"
        ids_p = sd / "ids"
        sub = hla_recs[:N_sub]
        sub_fa.write_text("".join(f">{n}\n{s}\n" for n, s in sub))
        ids_p.write_text("".join(f"{n}\n" for n, _ in sub))
        id_b = ids_p.stat().st_size
        tot_bp = sum(len(s) for _, s in sub)
        bc = build_v2("clmt", sd / "clmt_v2.idx", sub_fa, 15, 4, 23, rss_tmp)
        bd = build_v2("cdc", sd / "cdc_v2.idx", sub_fa, 15, 4, 32, rss_tmp)
        pf_d = sd / "pf2_dense"; pf_d.mkdir()
        run_cmd([PF_BIN, "index", "-r", sub_fa, "-o", pf_d, "-k", "15", "-p", "1", "--noClip", "--keepDuplicates", "--keepFixedFasta"])
        pf2_b = sum((pf_d / fn).stat().st_size for fn in PF2_DENSE_NEEDED if (pf_d / fn).exists()) + id_b
        mv_m = sd / "move_move.idx"
        run_cmd([serve_pk, "build", "move_move", mv_m, "-", sub_fa])
        mv_b = mv_m.stat().st_size + Path(str(mv_m) + ".bounds").stat().st_size + id_b
        v_s1 = run_voting_v2(sd / "clmt_v2.idx", sd / "cdc_v2.idx", pf_d, 15, 1, hla_fq, cap=0, reps=3, max_reads=2000)
        v_m4 = run_voting_v2(sd / "clmt_v2.idx", sd / "cdc_v2.idx", pf_d, 15, -4, hla_fq, cap=0, reps=3, max_reads=2000)
        res["small_hla_clean"][str(N_sub)] = {
            "N": N_sub, "total_bp": tot_bp, "ids_bytes": id_b,
            "clmt_v2_bytes": bc["bytes"] + id_b, "cdc_v2_bytes": bd["bytes"] + id_b,
            "pf2_dense_bytes": pf2_b, "move_move_bytes": mv_b,
            "voting_step1": v_s1, "voting_minw4": v_m4,
        }
        print(f"   N={N_sub} ({tot_bp/1e6:.2f}Mbp): CLMT={(bc['bytes']+id_b)/1048576:.2f}MiB | "
              f"PF2={pf2_b/1048576:.2f}MiB | Move-r={mv_b/1048576:.2f}MiB | "
              f"step1={v_s1['speedup_pf2_over_clmt']:.2f}x minw4={v_m4['speedup_pf2_over_clmt']:.2f}x", flush=True)
        shutil.rmtree(sd, ignore_errors=True)

    res["host"]["freq_end_khz"] = cpu_freq_khz()
    out_json.write_text(json.dumps(res, indent=2))
    print(f"SAVED {out_json}", flush=True)


def run_u2():
    print("\n================ U2: LIVE 64-BIT k=31 (w=8) + PISCEM --dict sshash ================", flush=True)
    w = WORK_V2 / "u2_k31"
    w.mkdir(parents=True, exist_ok=True)
    rss_tmp = w / ".rss"
    out_json = RES / "u2_v2_k31.json"

    res = {
        "host": {"governor": governor(), "freq_start_khz": cpu_freq_khz()},
        "piscem_sshash": {},
        "panels": {},
    }

    # Check piscem --dict sshash flag support
    piscem_help = sp.run([str(PISCEM), "build", "--help"], capture_output=True, text=True).stdout
    has_dict_flag = ("--dict" in piscem_help)
    res["piscem_has_dict_flag"] = has_dict_flag

    hla_fa = UNIFIED / "HLA_inputs/ref.fa"
    hla_fq = HLA_BAL / "balanced_2000.fq"
    mhc_fq = WORK_MHC / "mhc_holdout_2k.fq"
    abs_1m_k31 = w / "absent_1m_k31.q"
    gen_absent_kmers(31, 1_000_000, abs_1m_k31, seed=77731)

    # 1. Piscem --dict sshash builds (k=15 & k=31 on HLA, MHC_N100, MHC_N460)
    if has_dict_flag:
        piscem_jobs = [
            ("HLA_k15", hla_fa, 15, 11),
            ("HLA_k31", hla_fa, 31, 19),
            ("MHC_N100_k15", WORK_MHC / "N100/ref.fa", 15, 11),
            ("MHC_N100_k31", WORK_MHC / "N100/ref.fa", 31, 19),
            ("MHC_N460_k15", WORK_MHC / "N460/ref.fa", 15, 11),
            ("MHC_N460_k31", WORK_MHC / "N460/ref.fa", 31, 19),
        ]
        for label, fa, k, m in piscem_jobs:
            pdir = w / f"piscem_{label}"
            shutil.rmtree(pdir, ignore_errors=True)
            pdir.mkdir(parents=True)
            tdir = pdir / "tmp"; tdir.mkdir()
            cmd = [PISCEM, "build", "-s", fa, "-o", pdir / "idx", "-k", str(k), "-m", str(m),
                   "-t", "1", "--no-ec-table", "--dict", "sshash", "--work-dir", tdir]
            print(f"[U2 piscem --dict sshash] {label}...", flush=True)
            try:
                try:
                    dt, rss_kib, _ = run_measured(cmd, rss_tmp, timeout=3600)
                except RuntimeError as ex1:
                    if "work-dir" in str(ex1) or "unexpected argument" in str(ex1):
                        cmd = [PISCEM, "build", "-s", fa, "-o", pdir / "idx", "-k", str(k), "-m", str(m),
                               "-t", "1", "--no-ec-table", "--dict", "sshash", "--tmp-dir", tdir]
                        dt, rss_kib, _ = run_measured(cmd, rss_tmp, timeout=3600)
                    else:
                        raise
                files = {f.name: f.stat().st_size for f in pdir.iterdir() if f.is_file()}
                res["piscem_sshash"][label] = {
                    "build_s": dt, "rss_kib": rss_kib, "total_bytes": sum(files.values()), "files": files,
                }
                print(f"   -> {sum(files.values())/1048576:.2f}MiB ({dt:.2f}s, {rss_kib/1024:.0f}MiB RSS)", flush=True)
            except Exception as ex:
                res["piscem_sshash"][label] = {"error": str(ex)[:400]}
                print(f"   -> FAILED: {ex}", flush=True)
            shutil.rmtree(pdir, ignore_errors=True)
        out_json.write_text(json.dumps(res, indent=2))

    # 2. Live k=31, w=8 build + Locate + Exact Deferred Voting on HLA, MHC_N100, MHC_N460
    u2_panels = [
        ("HLA", hla_fa, hla_fq, count_fa_records(hla_fa)),
        ("MHC_N100", WORK_MHC / "N100/ref.fa", mhc_fq, 100),
        ("MHC_N460", WORK_MHC / "N460/ref.fa", mhc_fq, 460),
    ]
    for name, ref_fa, fq, N_rec in u2_panels:
        print(f"\n--- [U2 k=31] Panel: {name} (N={N_rec}) ---", flush=True)
        pdir = w / name
        pdir.mkdir(parents=True, exist_ok=True)
        q31 = pdir / "donor_50k_k31.q"
        gen_kmers_from_fq(fq, 31, 50000, q31)

        c_idx = pdir / "clmt_k31.idx"
        d_idx = pdir / "cdc_k31.idx"
        bc = build_v2("clmt", c_idx, ref_fa, 31, 8, 23, rss_tmp)
        bd = build_v2("cdc", d_idx, ref_fa, 31, 8, 32, rss_tmp)
        print(f"  [IndexV2 k=31] CLMT={bc['bytes']/1048576:.2f}MiB ({bc['tiles']:,}t, {bc['origins']:,}o, {bc['build_s']:.2f}s, {bc['rss_kib']/1024:.0f}MiB RSS) | "
              f"CDC={bd['bytes']/1048576:.2f}MiB ({bd['tiles']:,}t, {bd['origins']:,}o, {bd['build_s']:.2f}s)", flush=True)

        pf2_dir = pdir / "pf2_dense_k31"
        if not (pf2_dir / "ctable.bin").exists():
            shutil.rmtree(pf2_dir, ignore_errors=True)
            pf2_dir.mkdir(parents=True)
            pf_dt, pf_rss, pf_log = run_measured(
                [PF_BIN, "index", "-r", ref_fa, "-o", pf2_dir, "-k", "31", "-p", "1",
                 "--noClip", "--keepDuplicates", "--keepFixedFasta"], rss_tmp, timeout=7200)
            pf2_b = sum((pf2_dir / f).stat().st_size for f in PF2_DENSE_NEEDED if (pf2_dir / f).exists())
            ctable_b = (pf2_dir / "ctable.bin").stat().st_size if (pf2_dir / "ctable.bin").exists() else 0
            m_ctg = re.search(r"Total # of Contigs\s*:\s*(\d+)", pf_log)
            m_occ = re.search(r"Total # of contig vec entries:\s*(\d+)", pf_log)
            pf_build = {
                "build_s": pf_dt, "rss_kib": pf_rss, "bytes": pf2_b, "ctable_bytes": ctable_b,
                "unitigs": int(m_ctg.group(1)) if m_ctg else 0,
                "occs": int(m_occ.group(1)) if m_occ else 0,
            }
        else:
            pf2_b = sum((pf2_dir / f).stat().st_size for f in PF2_DENSE_NEEDED if (pf2_dir / f).exists())
            pf_build = {"bytes": pf2_b, "cached": True}
        print(f"  [PF2 dense k=31] {pf_build['bytes']/1048576:.2f}MiB (build={pf_build.get('build_s',0):.2f}s, "
              f"unitigs={pf_build.get('unitigs',0):,}, occs={pf_build.get('occs',0):,})", flush=True)

        loc = run_locate_v2(c_idx, d_idx, pf2_dir, 31, 3, q31, abs_1m_k31, packed=False)
        for tname, arms in loc["tasks"].items():
            print(f"  [Locate k=31 {tname}] " + " | ".join(f"{a}={v['median_s']:.4f}s ({v['ns_per_q']:.1f}ns)" for a, v in arms.items()), flush=True)
        sr = {
            "CLMT_v2_decoded": measure_serve_rss("clmt", c_idx, 31, q31, rss_tmp, packed=False),
            "CLMT_v2_packed": measure_serve_rss("clmt", c_idx, 31, q31, rss_tmp, packed=True),
            "CDC_v2_decoded": measure_serve_rss("cdc", d_idx, 31, q31, rss_tmp, packed=False),
            "PF2_dense": measure_serve_rss("pf2", pf2_dir, 31, q31, rss_tmp, packed=False),
        }
        print(f"  [RSS k=31 {name}] CLMT_dec={sr['CLMT_v2_decoded']['rss_mib']}MiB CLMT_pk={sr['CLMT_v2_packed']['rss_mib']}MiB "
              f"CDC_dec={sr['CDC_v2_decoded']['rss_mib']}MiB PF2={sr['PF2_dense']['rss_mib']}MiB", flush=True)

        voting = {}
        caps = [("none", 0), ("2x", 2 * N_rec)] if name != "HLA" else [("none", 0), ("abs5000", 5000)]
        for sched_name, step in (("step1", 1), ("minw4", -4)):
            voting[sched_name] = {}
            for cap_label, cap_val in caps:
                print(f"  [Voting k=31] {name} {sched_name} cap={cap_label}...", flush=True)
                v = run_voting_v2(c_idx, d_idx, pf2_dir, 31, step, fq, cap=cap_val, reps=3, max_reads=2000)
                voting[sched_name][cap_label] = v
                print(f"     -> PF2/CLMT_v2={v.get('speedup_pf2_over_clmt',0):.2f}x work={v.get('work_ratio_pf2_over_clmt',0):.2f}x "
                      f"CLMT_v2={v['best']['CLMT_v2']} PF2={v['best']['PF2_unitig_chain']}", flush=True)

        res["panels"][name] = {
            "N": N_rec,
            "builds": {"CLMT_v2": bc, "CDC_v2": bd, "PF2_dense": pf_build},
            "locate": loc,
            "serve_rss": sr,
            "voting": voting,
        }
        out_json.write_text(json.dumps(res, indent=2))
        # Clean bulky PF2 index dir after timing MHC_N460 to preserve disk space
        if name == "MHC_N460":
            shutil.rmtree(pf2_dir, ignore_errors=True)

    # 5. Clean Shuffled Small-HLA Crossover (N=250, 1000, 4000; seed=20261214; symmetric deployed bytes with ids & .bounds & PF2_DENSE_NEEDED)
    print("\n[U1 Small-HLA Clean Shuffled Crossover] N=250, 1000, 4000...", flush=True)
    hla_recs = []
    nm, buf = None, []
    with hla_fa.open() as f:
        for ln in f:
            ln = ln.strip()
            if not ln: continue
            if ln.startswith(">"):
                if nm is not None: hla_recs.append((nm, "".join(buf)))
                nm, buf = ln[1:].split()[0], []
            else:
                buf.append(ln.upper())
        if nm is not None: hla_recs.append((nm, "".join(buf)))
    rng_sh = random.Random(20261214)
    rng_sh.shuffle(hla_recs)
    serve_pk = BUILD / "serve_packed"
    res["small_hla_clean"] = {}
    for N_sub in (250, 1000, 4000):
        sd = w / f"small_hla_N{N_sub}"
        shutil.rmtree(sd, ignore_errors=True)
        sd.mkdir(parents=True)
        sub_fa = sd / "ref.fa"
        ids_p = sd / "ids"
        sub = hla_recs[:N_sub]
        sub_fa.write_text("".join(f">{n}\n{s}\n" for n, s in sub))
        ids_p.write_text("".join(f"{n}\n" for n, _ in sub))
        id_b = ids_p.stat().st_size
        tot_bp = sum(len(s) for _, s in sub)
        bc = build_v2("clmt", sd / "clmt_v2.idx", sub_fa, 15, 4, 23, rss_tmp)
        bd = build_v2("cdc", sd / "cdc_v2.idx", sub_fa, 15, 4, 32, rss_tmp)
        pf_d = sd / "pf2_dense"; pf_d.mkdir()
        run_cmd([PF_BIN, "index", "-r", sub_fa, "-o", pf_d, "-k", "15", "-p", "1", "--noClip", "--keepDuplicates", "--keepFixedFasta"])
        pf2_b = sum((pf_d / fn).stat().st_size for fn in PF2_DENSE_NEEDED if (pf_d / fn).exists()) + id_b
        mv_m = sd / "move_move.idx"
        run_cmd([serve_pk, "build", "move_move", mv_m, "-", sub_fa])
        mv_b = mv_m.stat().st_size + Path(str(mv_m) + ".bounds").stat().st_size + id_b
        v_s1 = run_voting_v2(sd / "clmt_v2.idx", sd / "cdc_v2.idx", pf_d, 15, 1, hla_fq, cap=0, reps=3, max_reads=2000)
        v_m4 = run_voting_v2(sd / "clmt_v2.idx", sd / "cdc_v2.idx", pf_d, 15, -4, hla_fq, cap=0, reps=3, max_reads=2000)
        res["small_hla_clean"][str(N_sub)] = {
            "N": N_sub, "total_bp": tot_bp, "ids_bytes": id_b,
            "clmt_v2_bytes": bc["bytes"] + id_b, "cdc_v2_bytes": bd["bytes"] + id_b,
            "pf2_dense_bytes": pf2_b, "move_move_bytes": mv_b,
            "voting_step1": v_s1, "voting_minw4": v_m4,
        }
        print(f"   N={N_sub} ({tot_bp/1e6:.2f}Mbp): CLMT={(bc['bytes']+id_b)/1048576:.2f}MiB | "
              f"PF2={pf2_b/1048576:.2f}MiB | Move-r={mv_b/1048576:.2f}MiB | "
              f"step1={v_s1['speedup_pf2_over_clmt']:.2f}x minw4={v_m4['speedup_pf2_over_clmt']:.2f}x", flush=True)
        shutil.rmtree(sd, ignore_errors=True)

    res["host"]["freq_end_khz"] = cpu_freq_khz()
    out_json.write_text(json.dumps(res, indent=2))
    print(f"SAVED {out_json}", flush=True)


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "both"
    if mode in ("u1", "both"):
        run_u1()
    if mode in ("u2", "both"):
        run_u2()


if __name__ == "__main__":
    main()
