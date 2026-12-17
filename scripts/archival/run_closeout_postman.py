#!/usr/bin/env python3
"""Job 3 (Bare-Metal Postman Closeout, pinned single-core, sequential, ~15 min):
Seals every HiTSeq baseline & benchmarking-methodology audit gap in one clean session:
  Part 1: Single-session co-rotated Suite 1 (HLA 3.66 + 10 HPRC chr19) across ALL 8 Table 2 arms
          with warm_files(), CPU freq logging, single-core build time/RSS, ctable.bin bytes, and full raw reps
  Part 2: Suite 1B on HLA 3.66 — 1M pure absent 15-mers (50% random + 50% 1-2bp mutated),
          1M positive expansion-free COUNT queries, and time_nosort commutative-hash ablation
  Part 3: Fast structural & ground-truth insurance checks:
          - Closed Syncmer (w=94, s=16) vs CLMT (centered open syncmer r=23) vs CDC ablation on HLA 3.66
          - Pufferfish2 k=31 structural check on HLA 3.66 and MHC N=100
          - Pufferfish2 strided-bv (s=4) on MHC N=50 + exhaustive FASTA audit (MHC N=10) + sample_audit (MHC N=100)
          - Full SHA-256 manifest + exact hardware/compiler metadata
"""
from pathlib import Path
import gzip, hashlib, json, os, platform, random, re, shutil, statistics as st, subprocess as sp, sys, time

os.sched_setaffinity(0, {0})
ENV = dict(os.environ, LC_ALL="C", OMP_NUM_THREADS="1", RAYON_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")

V2 = Path.home() / "tesslocate_v2"
BUILD = V2 / "build"
RES = V2 / "results"
DATA_MHC = V2 / "data/mhc"
WORK = V2 / "work_job3"
UNIFIED = Path.home() / "postman_unified_20261213"
TABLE6 = Path.home() / "table6_clean_mFB45YsV/table6"

PF_BIN = UNIFIED / "bin/pufferfish"
SP_BIN = UNIFIED / "bin/sparsify_ctg_table"
BUILD_PANEL = BUILD / "build_panel"
SERVE_PACKED = BUILD / "serve_packed"
SERVE_DECODED = BUILD / "serve_decoded"
MEASURE = BUILD / "measure"

PF2_DENSE_NEEDED = (
    "info.json mphf.bin seq.bin refseq.bin reflengths.bin refAccumLengths.bin "
    "complete_ref_lens.bin rank.bin pos.bin ctable.bin ctg_offsets.bin"
).split()

sys.path.insert(0, str(TABLE6 / "phase_all_chr19"))
from freeze import records as load_chr19_records


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        while True:
            b = f.read(1 << 20)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def warm_files(files):
    for f in files:
        if f.is_file():
            with f.open("rb") as h:
                while h.read(1 << 20):
                    pass


def cpu_freq_khz():
    p = Path("/sys/devices/system/cpu/cpu0/cpufreq/scaling_cur_freq")
    return int(p.read_text().strip()) if p.exists() else None


def host_meta():
    model = ""
    for ln in Path("/proc/cpuinfo").read_text(errors="replace").splitlines():
        if ln.startswith("model name"):
            model = ln.split(":", 1)[1].strip()
            break
    mem_kib = 0
    for ln in Path("/proc/meminfo").read_text(errors="replace").splitlines():
        if ln.startswith("MemTotal:"):
            mem_kib = int(ln.split()[1])
            break
    gov_p = Path("/sys/devices/system/cpu/cpu0/cpufreq/scaling_governor")
    gxx = sp.run(["g++", "--version"], capture_output=True, text=True).stdout.splitlines()[0]
    return {
        "platform": platform.platform(),
        "cpu_model": model,
        "mem_gib": round(mem_kib / 1048576.0, 2),
        "governor": gov_p.read_text().strip() if gov_p.exists() else "",
        "freq_khz_start": cpu_freq_khz(),
        "gxx": gxx,
    }


def run_cmd(cmd, cwd=None, timeout=1800):
    r = sp.run(list(map(str, cmd)), cwd=cwd, env=ENV, capture_output=True, text=True, timeout=timeout)
    if r.returncode != 0:
        raise RuntimeError((list(map(str, cmd)), r.returncode, r.stdout[-1500:], r.stderr[-3000:]))
    return r.stdout + "\n" + r.stderr


def measure_cmd(cmd, cwd=None, timeout=1800, combine_err=False):
    rss_f = WORK / ".rss_tmp"
    rss_f.parent.mkdir(parents=True, exist_ok=True)
    full = ["taskset", "-c", "0", str(MEASURE), str(rss_f), *map(str, cmd)]
    t0 = time.monotonic_ns()
    r = sp.run(full, cwd=cwd, env=ENV, capture_output=True, text=True, timeout=timeout)
    wall = (time.monotonic_ns() - t0) / 1e9
    if r.returncode != 0:
        raise RuntimeError((full, r.returncode, r.stdout[-1500:], r.stderr[-2500:]))
    rss = int(rss_f.read_text().strip())
    return (r.stdout + "\n" + r.stderr) if combine_err else r.stdout, wall, rss


def parse_serve(txt: str):
    toks = txt.strip().splitlines()[-1].split()
    load_s, query_s = float(toks[0]), float(toks[1])
    return {
        "load_ms": load_s * 1000.0, "query_s": query_s,
        "wall_s": load_s + query_s, "hits": int(toks[2]), "digest": toks[3],
    }


def build_tile(ref_fa: Path, width: int, out_idx: Path, tag: str, cwd: Path):
    out, w_s, rss = measure_cmd([BUILD_PANEL, ref_fa, str(width), str(width), out_idx, tag], cwd=cwd)
    parts = [l for l in out.splitlines() if l.startswith(tag + ",")][-1].split(",")
    st_toks = run_cmd([SERVE_PACKED, "stats", "content_packed", out_idx, "-", "-"], cwd=cwd).strip().split()
    return {
        "build_s": w_s, "build_rss_kib": rss, "index_bytes": out_idx.stat().st_size,
        "tiles": int(parts[2]), "origins": int(st_toks[1]), "heavy": int(parts[3]),
        "heavy_bytes": int(parts[4]), "light_bytes": int(parts[5]), "other_bytes": int(parts[6]),
    }


def build_pf2_single(ref_fa: Path, out_dir: Path, k: int, cwd: Path):
    shutil.rmtree(out_dir, ignore_errors=True)
    out_dir.mkdir(parents=True)
    log_txt, w_s, rss = measure_cmd(
        [PF_BIN, "index", "-r", ref_fa, "-o", out_dir, "-k", str(k), "-p", "1",
         "--noClip", "--keepDuplicates", "--keepFixedFasta"],
        cwd=cwd, combine_err=True,
    )
    info = json.loads((out_dir / "info.json").read_text())
    m_ctg = re.search(r"Total # of Contigs\s*:\s*(\d+)", log_txt)
    m_occ = re.search(r"Total # of contig vec entries:\s*(\d+)", log_txt)
    dense_b = sum((out_dir / f).stat().st_size for f in PF2_DENSE_NEEDED if (out_dir / f).exists())
    ctable_b = (out_dir / "ctable.bin").stat().st_size if (out_dir / "ctable.bin").exists() else 0
    return {
        "build_s": w_s, "build_rss_kib": rss, "dense_bytes": dense_b, "ctable_bytes": ctable_b,
        "num_contigs": int(m_ctg.group(1)) if m_ctg else int(info.get("num_contigs", 0)),
        "contig_vec_entries": int(m_occ.group(1)) if m_occ else 0,
    }


def build_pf2_sbv4(dense_dir: Path, sp_dir: Path, cwd: Path):
    shutil.rmtree(sp_dir, ignore_errors=True)
    _, w_s, rss = measure_cmd([SP_BIN, "-i", dense_dir, "-o", sp_dir, "strided-bv", "--stride", "4"], cwd=cwd)
    for f in sp_dir.glob("*/*"):
        if f.is_file() and not (sp_dir / f.name).exists():
            (sp_dir / f.name).symlink_to(f.relative_to(sp_dir))
    real_files = sorted(f for f in sp_dir.rglob("*") if f.is_file() and not f.is_symlink())
    return {
        "sparsify_s": w_s, "sparsify_rss_kib": rss,
        "engine_bytes": sum(f.stat().st_size for f in real_files),
        "files": real_files,
    }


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


def rc(s: str) -> str:
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def run_rotated_suite1(work: Path, arms, q_path: Path, ref_fa: Path, op: str, reps: int):
    # arms: list of (name, binp, arm_arg, idxp, dep_bytes, warm_list)
    rows = []
    ref_dig = None
    for rep in range(reps):
        ord_a = arms[rep % len(arms):] + arms[:rep % len(arms)]
        if rep % 2 == 1:
            ord_a = list(reversed(ord_a))
        for slot, (name, binp, arm_arg, idxp, dep_b, wfiles) in enumerate(ord_a):
            warm_files(wfiles + [q_path])
            out, _, rss = measure_cmd([binp, op, arm_arg, idxp, q_path, ref_fa], cwd=work)
            p = parse_serve(out)
            if ref_dig is None:
                ref_dig = p["digest"]
            elif op in ("time", "time_nosort"):
                assert p["digest"] == ref_dig, f"{op} digest mismatch on {name}: {p['digest']} != {ref_dig}"
            rows.append({"arm": name, "rep": rep, "slot": slot, "deployed_bytes": dep_b, "rss_kib": rss, **p})
    summary = {}
    for name, _, _, _, dep_b, _ in arms:
        rs = [x for x in rows if x["arm"] == name]
        summary[name] = {
            "deployed_bytes": dep_b,
            "median_load_ms": st.median(x["load_ms"] for x in rs),
            "median_query_s": st.median(x["query_s"] for x in rs),
            "min_query_s": min(x["query_s"] for x in rs),
            "max_query_s": max(x["query_s"] for x in rs),
            "median_wall_s": st.median(x["wall_s"] for x in rs),
            "min_wall_s": min(x["wall_s"] for x in rs),
            "max_wall_s": max(x["wall_s"] for x in rs),
            "median_rss_kib": st.median(x["rss_kib"] for x in rs),
            "max_rss_kib": max(x["rss_kib"] for x in rs),
            "hits": rs[0]["hits"],
            "digest": rs[0]["digest"],
        }
    return {"summary": summary, "rows": rows}


def run_part1_and_2_hla():
    print("\n================ PART 1 & 2: SINGLE-SESSION CO-ROTATED HLA + NEGATIVE/COUNT/NOSORT ================", flush=True)
    w = WORK / "HLA"
    shutil.rmtree(w, ignore_errors=True)
    w.mkdir(parents=True)
    hla_in = UNIFIED / "HLA_inputs"
    for fn in ("ref.fa", "ids", "NA11995.queries"):
        shutil.copyfile(hla_in / fn, w / fn)
    ref_fa, ids_p, q_path = w / "ref.fa", w / "ids", w / "NA11995.queries"
    id_b = ids_p.stat().st_size

    # Single-core builds for ALL 8 Table 2 arms + Closed Syncmer ablation!
    b_clmt = build_tile(ref_fa, -23, w / "clmt.idx", "clmt", w)
    b_cdc = build_tile(ref_fa, 0, w / "cdc.idx", "cdc", w)
    b_reg20 = build_tile(ref_fa, 20, w / "reg20.idx", "reg20", w)
    b_csync = build_tile(ref_fa, -1094, w / "csync94.idx", "csync94", w)
    _, bm_s, bm_rss = measure_cmd([SERVE_PACKED, "build", "move_move", w / "move_move.idx", "-", ref_fa], cwd=w)
    _, br_s, br_rss = measure_cmd([SERVE_PACKED, "build", "move_rlzsa", w / "move_rlzsa.idx", "-", ref_fa], cwd=w)
    mv_m_b = (w / "move_move.idx").stat().st_size + (w / "move_move.idx.bounds").stat().st_size + id_b
    mv_r_b = (w / "move_rlzsa.idx").stat().st_size + (w / "move_rlzsa.idx.bounds").stat().st_size + id_b
    pf_d = build_pf2_single(ref_fa, w / "pf2_dense", 15, w)
    pf_s4 = build_pf2_sbv4(w / "pf2_dense", w / "pf2_sbv4", w)

    # Audit Closed Syncmer exactness too!
    au_clmt = run_cmd([SERVE_PACKED, "audit", "clmt_packed", w / "clmt.idx", q_path, ref_fa], cwd=w).strip()
    au_csync = run_cmd([SERVE_PACKED, "audit", "clmt_packed", w / "csync94.idx", q_path, ref_fa], cwd=w).strip()
    assert au_clmt == au_csync, f"CSYNC audit mismatch: {au_clmt} vs {au_csync}"
    print(f"  [HLA Closed-Syncmer w=94 Audit PASS] CLMT={b_clmt['tiles']}t {b_clmt['origins']:,}o {b_clmt['heavy']}h {(b_clmt['index_bytes']+id_b)/1048576:.2f}MiB | "
          f"CSYNC94={b_csync['tiles']}t {b_csync['origins']:,}o {b_csync['heavy']}h {(b_csync['index_bytes']+id_b)/1048576:.2f}MiB | "
          f"CDC={b_cdc['tiles']}t {b_cdc['origins']:,}o {b_cdc['heavy']}h {(b_cdc['index_bytes']+id_b)/1048576:.2f}MiB", flush=True)

    pf_d_files = [w / "pf2_dense" / f for f in PF2_DENSE_NEEDED if (w / "pf2_dense" / f).exists()]
    s1_arms = [
        ("clmt_packed", SERVE_PACKED, "clmt_packed", w / "clmt.idx", b_clmt["index_bytes"] + id_b, [w / "clmt.idx", ids_p]),
        ("clmt_decoded", SERVE_DECODED, "clmt_decoded", w / "clmt.idx", b_clmt["index_bytes"] + id_b, [w / "clmt.idx", ids_p]),
        ("content_decoded", SERVE_DECODED, "content_decoded", w / "cdc.idx", b_cdc["index_bytes"] + id_b, [w / "cdc.idx", ids_p]),
        ("regular_packed", SERVE_PACKED, "regular_packed", w / "reg20.idx", b_reg20["index_bytes"] + id_b, [w / "reg20.idx", ids_p]),
        ("move_rlzsa", SERVE_PACKED, "move_rlzsa", w / "move_rlzsa.idx", mv_r_b, [w / "move_rlzsa.idx", w / "move_rlzsa.idx.bounds", ids_p]),
        ("move_move", SERVE_PACKED, "move_move", w / "move_move.idx", mv_m_b, [w / "move_move.idx", w / "move_move.idx.bounds", ids_p]),
        ("pf2_dense", SERVE_PACKED, "pf2_dense", w / "pf2_dense", pf_d["dense_bytes"] + id_b, pf_d_files + [ids_p]),
        ("pf2_sbv4", SERVE_PACKED, "pf2_sbv4", w / "pf2_sbv4", pf_s4["engine_bytes"] + id_b, pf_s4["files"] + [ids_p]),
    ]
    print("  Running 6 balanced rotations of ALL 8 Table 2 arms on HLA...", flush=True)
    hla_s1 = run_rotated_suite1(w, s1_arms, q_path, ref_fa, "time", 6)
    for name, s in hla_s1["summary"].items():
        print(f"    [HLA S1] {name:16s}: disk={s['deployed_bytes']/1048576:6.2f}MiB load={s['median_load_ms']:6.2f}ms "
              f"query={s['median_query_s']:.3f}s ({s['min_query_s']:.3f}-{s['max_query_s']:.3f}) wall={s['median_wall_s']:.3f}s rss={s['median_rss_kib']/1024:.1f}MiB", flush=True)

    # Commutative-hash no-sort check (3 reps on 5 arms)
    nosort_arms = [a for a in s1_arms if a[0] in ("clmt_decoded", "content_decoded", "move_rlzsa", "move_move", "pf2_dense")]
    hla_nosort = run_rotated_suite1(w, nosort_arms, q_path, ref_fa, "time_nosort", 3)
    print("  [HLA time_nosort commutative-hash check]:",
          " | ".join(f"{k}={v['median_query_s']:.3f}s" for k, v in hla_nosort["summary"].items()), flush=True)

    # Suite 1B: 1,000,000 pure absent 15-mers (50% random + 50% 1-2bp mutated ref 15-mers) + 1,000,000 positive COUNT queries
    print("  Building 1,000,000 pure absent 15-mers (50% random + 50% 1-2bp mutated) + 1M positive COUNT stream...", flush=True)
    recs = read_fa(ref_fa)
    present = set()
    ref_kmers = []
    for _, seq in recs:
        for i in range(0, len(seq) - 14):
            km = seq[i:i + 15]
            if km not in present:
                present.add(km)
                present.add(rc(km))
                ref_kmers.append(km)
    rng = random.Random(20261214)
    sub_map = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
    absent_1m = []
    while len(absent_1m) < 500000:
        km = "".join(rng.choices("ACGT", k=15))
        if km not in present:
            absent_1m.append(km)
    while len(absent_1m) < 1000000:
        base = list(ref_kmers[rng.randrange(len(ref_kmers))])
        nmut = 1 if (len(absent_1m) % 2 == 0) else 2
        for pos in rng.sample(range(15), nmut):
            base[pos] = sub_map[base[pos]][rng.randrange(3)]
        km = "".join(base)
        if km not in present:
            absent_1m.append(km)
    rng.shuffle(absent_1m)
    abs_q = w / "absent_1M.queries"
    abs_q.write_text("\n".join(absent_1m) + "\n")

    # Positive 1M stream sampled from NA11995 positive 15-mers
    na_qs = [q for q in q_path.read_text().splitlines() if q in present]
    pos_1m = [na_qs[rng.randrange(len(na_qs))] for _ in range(1000000)]
    pos_q = w / "pos_count_1M.queries"
    pos_q.write_text("\n".join(pos_1m) + "\n")

    hla_neg = run_rotated_suite1(w, s1_arms, abs_q, ref_fa, "time_nosort", 3)
    for name, s in hla_neg["summary"].items():
        assert s["hits"] == 0, f"Non-zero hits on absent 1M for {name}: {s['hits']}"
        print(f"    [HLA Neg 1M] {name:16s}: {s['median_query_s']*1e9/1e6:7.1f} ns/query ({s['median_query_s']:.3f}s)", flush=True)

    count_arms = [a for a in s1_arms if a[0] in ("clmt_packed", "clmt_decoded", "content_decoded", "regular_packed", "move_rlzsa", "move_move")]
    hla_cnt = run_rotated_suite1(w, count_arms, pos_q, ref_fa, "time_count", 3)
    ref_tot = hla_cnt["summary"]["clmt_packed"]["hits"]
    for name, s in hla_cnt["summary"].items():
        assert s["hits"] == ref_tot, f"COUNT total mismatch on {name}"
        print(f"    [HLA Pos COUNT 1M] {name:16s}: {s['median_query_s']*1e9/1e6:7.1f} ns/query ({s['median_query_s']:.3f}s, total_occs={s['hits']:,})", flush=True)

    # Pufferfish2 k=31 structural check on HLA 3.66
    pf_k31 = build_pf2_single(ref_fa, w / "pf2_k31", 31, w)
    print(f"  [HLA PF2 k=31] dense={pf_k31['dense_bytes']/1048576:.2f}MiB ctable={pf_k31['ctable_bytes']/1048576:.2f}MiB "
          f"unitigs={pf_k31['num_contigs']:,} occs={pf_k31['contig_vec_entries']:,}", flush=True)

    shutil.rmtree(w, ignore_errors=True)
    return {
        "builds": {
            "clmt": b_clmt, "cdc": b_cdc, "reg20": b_reg20, "csync94": b_csync,
            "move_move": {"build_s": bm_s, "build_rss_kib": bm_rss, "deployed_bytes": mv_m_b},
            "move_rlzsa": {"build_s": br_s, "build_rss_kib": br_rss, "deployed_bytes": mv_r_b},
            "pf2_dense": {**pf_d, "deployed_bytes": pf_d["dense_bytes"] + id_b},
            "pf2_sbv4": {"sparsify_s": pf_s4["sparsify_s"], "sparsify_rss_kib": pf_s4["sparsify_rss_kib"],
                         "deployed_bytes": pf_s4["engine_bytes"] + id_b},
            "pf2_k31": pf_k31,
        },
        "suite1_corotated": hla_s1,
        "suite1_nosort": hla_nosort,
        "negative_1M": hla_neg,
        "positive_count_1M": hla_cnt,
    }


def run_part1_chr19():
    print("\n================ PART 1B: SINGLE-SESSION CO-ROTATED 10 CHR19 LOCI (ALL 8 ARMS) ================", flush=True)
    freeze = json.loads((TABLE6 / "frozen.json").read_text())
    loci_out = []
    for item in freeze["rows"]:
        loc, donor = item["locus"], item["donor"]
        w = WORK / loc
        shutil.rmtree(w, ignore_errors=True)
        w.mkdir(parents=True)
        recs = load_chr19_records(loc, donor)
        ref_fa, ids_p, q_path = w / "ref.fa", w / "ids", w / "queries"
        ref_fa.write_text("".join(f">{n}\n{s}\n" for n, s in recs))
        ids_p.write_text("".join(f"{n}\n" for n, _ in recs))
        id_b = ids_p.stat().st_size

        reads_gz = TABLE6 / "fresh_represented_chr19" / donor / f"{loc}.fq.gz"
        qs = []
        with gzip.open(reads_gz, "rt") as g:
            while len(qs) < 50838 and g.readline():
                s = g.readline().strip()
                g.readline(); g.readline()
                qs.extend(s[i:i + 15] for i in range(len(s) - 14) if set(s[i:i + 15]) <= set("ACGT"))
        q_path.write_text("\n".join(qs[:50838]) + "\n")

        b_clmt = build_tile(ref_fa, -23, w / "clmt.idx", "clmt", w)
        b_cdc = build_tile(ref_fa, 0, w / "cdc.idx", "cdc", w)
        b_reg20 = build_tile(ref_fa, 20, w / "reg20.idx", "reg20", w)
        _, bm_s, bm_rss = measure_cmd([SERVE_PACKED, "build", "move_move", w / "move_move.idx", "-", ref_fa], cwd=w)
        _, br_s, br_rss = measure_cmd([SERVE_PACKED, "build", "move_rlzsa", w / "move_rlzsa.idx", "-", ref_fa], cwd=w)
        mv_m_b = (w / "move_move.idx").stat().st_size + (w / "move_move.idx.bounds").stat().st_size + id_b
        mv_r_b = (w / "move_rlzsa.idx").stat().st_size + (w / "move_rlzsa.idx.bounds").stat().st_size + id_b
        pf_d = build_pf2_single(ref_fa, w / "pf2_dense", 15, w)
        pf_s4 = build_pf2_sbv4(w / "pf2_dense", w / "pf2_sbv4", w)
        pf_d_files = [w / "pf2_dense" / f for f in PF2_DENSE_NEEDED if (w / "pf2_dense" / f).exists()]

        arms = [
            ("clmt_packed", SERVE_PACKED, "clmt_packed", w / "clmt.idx", b_clmt["index_bytes"] + id_b, [w / "clmt.idx", ids_p]),
            ("clmt_decoded", SERVE_DECODED, "clmt_decoded", w / "clmt.idx", b_clmt["index_bytes"] + id_b, [w / "clmt.idx", ids_p]),
            ("content_decoded", SERVE_DECODED, "content_decoded", w / "cdc.idx", b_cdc["index_bytes"] + id_b, [w / "cdc.idx", ids_p]),
            ("regular_packed", SERVE_PACKED, "regular_packed", w / "reg20.idx", b_reg20["index_bytes"] + id_b, [w / "reg20.idx", ids_p]),
            ("move_rlzsa", SERVE_PACKED, "move_rlzsa", w / "move_rlzsa.idx", mv_r_b, [w / "move_rlzsa.idx", w / "move_rlzsa.idx.bounds", ids_p]),
            ("move_move", SERVE_PACKED, "move_move", w / "move_move.idx", mv_m_b, [w / "move_move.idx", w / "move_move.idx.bounds", ids_p]),
            ("pf2_dense", SERVE_PACKED, "pf2_dense", w / "pf2_dense", pf_d["dense_bytes"] + id_b, pf_d_files + [ids_p]),
            ("pf2_sbv4", SERVE_PACKED, "pf2_sbv4", w / "pf2_sbv4", pf_s4["engine_bytes"] + id_b, pf_s4["files"] + [ids_p]),
        ]
        s1 = run_rotated_suite1(w, arms, q_path, ref_fa, "time", 6)
        sm = s1["summary"]
        print(f"  [chr19 {loc}] CLMT_dec={sm['clmt_decoded']['median_wall_s']:.3f}s ({sm['clmt_decoded']['deployed_bytes']/1024:.0f}KiB) | "
              f"CDC_dec={sm['content_decoded']['median_wall_s']:.3f}s | PF2_d={sm['pf2_dense']['median_wall_s']:.3f}s | "
              f"Move_rlz={sm['move_rlzsa']['median_wall_s']:.3f}s", flush=True)
        loci_out.append({
            "locus": loc, "donor": donor,
            "builds": {
                "clmt": b_clmt, "cdc": b_cdc, "reg20": b_reg20,
                "move_move": {"build_s": bm_s, "build_rss_kib": bm_rss, "deployed_bytes": mv_m_b},
                "move_rlzsa": {"build_s": br_s, "build_rss_kib": br_rss, "deployed_bytes": mv_r_b},
                "pf2_dense": {**pf_d, "deployed_bytes": pf_d["dense_bytes"] + id_b},
                "pf2_sbv4": {"sparsify_s": pf_s4["sparsify_s"], "sparsify_rss_kib": pf_s4["sparsify_rss_kib"],
                             "deployed_bytes": pf_s4["engine_bytes"] + id_b},
            },
            "suite1": s1,
        })
        shutil.rmtree(w, ignore_errors=True)
    return loci_out


def run_part3_mhc_checks():
    print("\n================ PART 3: MHC GROUND-TRUTH AUDITS + PF2 k=31 + PF2_SBV4 (N=50) + MANIFEST ================", flush=True)
    panel = read_fa(DATA_MHC / "mhc_panel.fa")
    holdout = read_fa(DATA_MHC / "mhc_holdout.fa")
    assert sum(len(s) - len(re.sub(r"[^ACGT]", "", s)) for _, s in panel) == 0
    rng_ord = random.Random(20261214)
    order = list(range(len(panel)))
    rng_ord.shuffle(order)
    ordered = [panel[i] for i in order]

    # Regenerate exact deterministic 50k queries matching Job 2
    rng_q = random.Random(20261214)
    q50k = []
    for _ in range(50000):
        _, seq = holdout[rng_q.randrange(len(holdout))]
        pos = rng_q.randrange(0, len(seq) - 15)
        q50k.append(seq[pos:pos + 15])

    out = {"sha256_manifest": {
        "mhc_panel.fa": sha256_file(DATA_MHC / "mhc_panel.fa"),
        "mhc_holdout.fa": sha256_file(DATA_MHC / "mhc_holdout.fa"),
    }}

    # 1. Exhaustive FASTA audit on MHC N=10
    w10 = WORK / "mhc_n10_audit"
    shutil.rmtree(w10, ignore_errors=True)
    w10.mkdir(parents=True)
    sub10 = ordered[:10]
    (w10 / "ref.fa").write_text("".join(f">{n}\n{s}\n" for n, s in sub10))
    (w10 / "ids").write_text("".join(f"{n}\n" for n, _ in sub10))
    (w10 / "q50k").write_text("\n".join(q50k) + "\n")
    build_tile(w10 / "ref.fa", -23, w10 / "clmt.idx", "clmt", w10)
    build_tile(w10 / "ref.fa", 0, w10 / "cdc.idx", "cdc", w10)
    au10_clmt = run_cmd([SERVE_PACKED, "audit", "clmt_packed", w10 / "clmt.idx", w10 / "q50k", w10 / "ref.fa"], cwd=w10).strip()
    au10_cdc = run_cmd([SERVE_PACKED, "audit", "content_packed", w10 / "cdc.idx", w10 / "q50k", w10 / "ref.fa"], cwd=w10).strip()
    assert au10_clmt == au10_cdc, f"MHC N=10 exhaustive audit mismatch: {au10_clmt} vs {au10_cdc}"
    out["mhc_n10_exhaustive_audit"] = au10_clmt
    print(f"  [MHC N=10 Exhaustive FASTA Audit PASS] {au10_clmt}", flush=True)
    shutil.rmtree(w10, ignore_errors=True)

    # 2. MHC N=50: Pufferfish2 strided-bv (s=4) rotated against CLMT
    w50 = WORK / "mhc_n50_sbv4"
    shutil.rmtree(w50, ignore_errors=True)
    w50.mkdir(parents=True)
    sub50 = ordered[:50]
    (w50 / "ref.fa").write_text("".join(f">{n}\n{s}\n" for n, s in sub50))
    (w50 / "ids").write_text("".join(f"{n}\n" for n, _ in sub50))
    (w50 / "q50k").write_text("\n".join(q50k) + "\n")
    id50 = (w50 / "ids").stat().st_size
    b50_c = build_tile(w50 / "ref.fa", -23, w50 / "clmt.idx", "clmt", w50)
    pf50_d = build_pf2_single(w50 / "ref.fa", w50 / "pf2_dense", 15, w50)
    pf50_s4 = build_pf2_sbv4(w50 / "pf2_dense", w50 / "pf2_sbv4", w50)
    arms50 = [
        ("clmt_packed", SERVE_PACKED, "clmt_packed", w50 / "clmt.idx", b50_c["index_bytes"] + id50, [w50 / "clmt.idx", w50 / "ids"]),
        ("clmt_decoded", SERVE_DECODED, "clmt_decoded", w50 / "clmt.idx", b50_c["index_bytes"] + id50, [w50 / "clmt.idx", w50 / "ids"]),
        ("pf2_sbv4", SERVE_PACKED, "pf2_sbv4", w50 / "pf2_sbv4", pf50_s4["engine_bytes"] + id50, pf50_s4["files"] + [w50 / "ids"]),
    ]
    s1_50 = run_rotated_suite1(w50, arms50, w50 / "q50k", w50 / "ref.fa", "time", 3)
    out["mhc_n50_sbv4"] = {
        "pf2_dense_bytes": pf50_d["dense_bytes"] + id50,
        "pf2_sbv4_bytes": pf50_s4["engine_bytes"] + id50,
        "pf2_sbv4_sparsify_s": pf50_s4["sparsify_s"],
        "pf2_sbv4_sparsify_rss_kib": pf50_s4["sparsify_rss_kib"],
        "suite1": s1_50,
    }
    print(f"  [MHC N=50 PF2_sbv4] disk={out['mhc_n50_sbv4']['pf2_sbv4_bytes']/1048576:.2f}MiB "
          f"wall={s1_50['summary']['pf2_sbv4']['median_wall_s']:.3f}s rss={s1_50['summary']['pf2_sbv4']['median_rss_kib']/1024:.0f}MiB | "
          f"CLMT_dec={s1_50['summary']['clmt_decoded']['median_wall_s']:.3f}s", flush=True)
    shutil.rmtree(w50, ignore_errors=True)

    # 3. MHC N=100: sample_audit against raw FASTA (50k holdout + 4,096 absent) + Pufferfish2 k=31 structural check!
    w100 = WORK / "mhc_n100_k31"
    shutil.rmtree(w100, ignore_errors=True)
    w100.mkdir(parents=True)
    sub100 = ordered[:100]
    (w100 / "ref.fa").write_text("".join(f">{n}\n{s}\n" for n, s in sub100))
    (w100 / "ids").write_text("".join(f"{n}\n" for n, _ in sub100))
    (w100 / "q50k").write_text("\n".join(q50k) + "\n")
    build_tile(w100 / "ref.fa", -23, w100 / "clmt.idx", "clmt", w100)
    sa100 = run_cmd([SERVE_PACKED, "sample_audit", "clmt_packed", w100 / "clmt.idx", w100 / "q50k", w100 / "ref.fa"], cwd=w100).strip()
    out["mhc_n100_sample_audit"] = sa100
    print(f"  [MHC N=100 Ground-Truth Sample Audit] {sa100}", flush=True)
    pf100_k31 = build_pf2_single(w100 / "ref.fa", w100 / "pf2_k31", 31, w100)
    out["mhc_n100_pf2_k31"] = pf100_k31
    print(f"  [MHC N=100 PF2 k=31] dense={pf100_k31['dense_bytes']/1048576:.2f}MiB ctable={pf100_k31['ctable_bytes']/1048576:.2f}MiB "
          f"unitigs={pf100_k31['num_contigs']:,} occs={pf100_k31['contig_vec_entries']:,} ({pf100_k31['contig_vec_entries']/100:.1f}/hap)", flush=True)
    shutil.rmtree(w100, ignore_errors=True)
    return out


def main():
    t0 = time.time()
    RES.mkdir(parents=True, exist_ok=True)
    WORK.mkdir(parents=True, exist_ok=True)
    meta = host_meta()
    out = {"host": meta}
    out["hla"] = run_part1_and_2_hla()
    out["chr19"] = run_part1_chr19()
    out["mhc_checks"] = run_part3_mhc_checks()
    out["host"]["freq_khz_end"] = cpu_freq_khz()
    out["elapsed_s"] = time.time() - t0
    p = RES / "closeout_job3_results.json"
    p.write_text(json.dumps(out, indent=2))
    shutil.rmtree(WORK, ignore_errors=True)
    print(f"\nDONE Job 3 Closeout in {out['elapsed_s']:.1f}s -> {p}", flush=True)


if __name__ == "__main__":
    main()
