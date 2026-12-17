#!/usr/bin/env python3
"""Job 1 (Bare-Metal Postman, pinned single-core, sequential):
Head-to-head evaluation of Canonical Center-Owned Local-Minimum Tiling (CLMT, rule=3, s=16, r=23, M=256)
against Forward Stateful CDC (rule=0, m=32, p=16, M=256), Regular Grids (w=20, 47, 48), Move-r, and Pufferfish2:
  Part A: Suite 1 rotated bare-metal query/load/RSS + exhaustive audit on HLA 3.66 & 10 HPRC chr19 panels
  Part B: Suite 2 rotated exact diagonal voting (8 arms incl. CLMT_tile_chain, direct per-read elementwise verification)
  Part C: Fixed-L (3,000 bp, N=200) Private-SNP + 50% Inversion Ablation (CLMT vs CDC vs REG48 vs PF2)
  Part D: CLMT radius sensitivity sweep (r in {11, 15, 23, 31, 47}) on HLA 3.66
"""
from pathlib import Path
import gzip, hashlib, json, os, platform, random, re, shutil, statistics as st, subprocess as sp, sys, time

os.sched_setaffinity(0, {0})
ENV = dict(os.environ, LC_ALL="C", OMP_NUM_THREADS="1", RAYON_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")

V2 = Path.home() / "tesslocate_v2"
BUILD = V2 / "build"
RES = V2 / "results"
WORK = V2 / "work_job1"
UNIFIED = Path.home() / "postman_unified_20261213"
TABLE6 = Path.home() / "table6_clean_mFB45YsV/table6"
REP_DIR = Path.home() / "native_provider_replication_dec13"

PF_BIN = UNIFIED / "bin/pufferfish"
SP_BIN = UNIFIED / "bin/sparsify_ctg_table"
BUILD_PANEL = BUILD / "build_panel"
SERVE_PACKED = BUILD / "serve_packed"
SERVE_DECODED = BUILD / "serve_decoded"
CHAIN_DEC = BUILD / "exp3_chaining_decoded"
CHAIN_PACK = BUILD / "exp3_chaining_packed"
MEASURE = BUILD / "measure"

PF2_DENSE_NEEDED = (
    "info.json mphf.bin seq.bin refseq.bin reflengths.bin refAccumLengths.bin "
    "complete_ref_lens.bin rank.bin pos.bin ctable.bin ctg_offsets.bin"
).split()

sys.path.insert(0, str(TABLE6 / "phase_all_chr19"))
from freeze import records as load_fa_records


def run_cmd(cmd, cwd=None):
    r = sp.run(list(map(str, cmd)), cwd=cwd, env=ENV, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError((list(map(str, cmd)), r.returncode, r.stdout[-1500:], r.stderr[-3000:]))
    return r.stdout + "\n" + r.stderr


def measure_cmd(cmd, cwd=None):
    rss_f = WORK / ".rss_tmp"
    rss_f.parent.mkdir(parents=True, exist_ok=True)
    full = ["taskset", "-c", "0", str(MEASURE), str(rss_f), *map(str, cmd)]
    t0 = time.monotonic_ns()
    r = sp.run(full, cwd=cwd, env=ENV, capture_output=True, text=True)
    wall = (time.monotonic_ns() - t0) / 1e9
    if r.returncode != 0:
        raise RuntimeError((full, r.returncode, r.stdout[-1500:], r.stderr[-2500:]))
    rss = int(rss_f.read_text().strip())
    return r.stdout, wall, rss


def get_idx_stats(idxp: Path, cwd: Path):
    out = run_cmd([SERVE_PACKED, "stats", "content_packed", idxp, "-", "-"], cwd=cwd)
    toks = out.strip().split()
    return {"tiles_stat": int(toks[0]), "origins": int(toks[1]), "heavy_stat": int(toks[2])}


def build_tile(ref_fa: Path, width: int, out_idx: Path, tag: str, cwd: Path):
    out, w_s, rss = measure_cmd([BUILD_PANEL, ref_fa, str(width), str(width), out_idx, tag], cwd=cwd)
    parts = [l for l in out.splitlines() if l.startswith(tag + ",")][-1].split(",")
    st_d = get_idx_stats(out_idx, cwd)
    return {
        "build_wall_s": w_s, "build_rss_kib": rss, "index_bytes": out_idx.stat().st_size,
        "tiles": int(parts[2]), "origins": st_d["origins"], "heavy": int(parts[3]),
        "heavy_bytes": int(parts[4]), "light_bytes": int(parts[5]), "other_bytes": int(parts[6]),
    }


def parse_serve_out(txt: str):
    toks = txt.strip().splitlines()[-1].split()
    load_s = float(toks[0])
    query_s = float(toks[1])
    return {
        "load_ms": load_s * 1000.0,
        "query_s": query_s,
        "wall_s": load_s + query_s,
        "hits": int(toks[2]),
        "digest": toks[3],
    }


def parse_chain_out(txt: str):
    verified = None
    rows = []
    for ln in txt.splitlines():
        if ln.startswith("ELEMENTWISE_VERIFIED "):
            kv = dict(re.findall(r"(\w+)=([^\s]+)", ln))
            verified = {k: int(v) for k, v in kv.items()}
        elif ln.startswith("ROW "):
            kv = dict(re.findall(r"(\w+)=([^\s]+)", ln))
            d_p = int(kv["direct_proj"])
            f_p = int(kv["deferred_proj"])
            rows.append({
                "arm": kv["arm"], "rep": int(kv["rep"]), "slot": int(kv["slot"]),
                "total_s": float(kv["time"]), "lookup_chain_s": float(kv["lookup_chain_s"]),
                "project_s": float(kv["project_s"]), "agg_s": float(kv["agg_s"]),
                "seeds": int(kv["seeds"]), "tile_hits": int(kv["tile_hits"]),
                "unique_chains": int(kv["unique_chains"]), "direct_proj": d_p,
                "deferred_proj": f_p, "weighted_proj_ratio": (d_p / f_p) if f_p > 0 else 1.0,
                "digest": kv["digest"],
            })
    assert verified is not None and rows, txt[-2000:]
    by_arm = {}
    for r in rows:
        by_arm.setdefault(r["arm"], []).append(r)
    summary = {}
    for arm, rs in sorted(by_arm.items()):
        summary[arm] = {
            "median_s": st.median(x["total_s"] for x in rs),
            "min_s": min(x["total_s"] for x in rs),
            "max_s": max(x["total_s"] for x in rs),
            "median_lookup_chain_s": st.median(x["lookup_chain_s"] for x in rs),
            "median_project_s": st.median(x["project_s"] for x in rs),
            "median_agg_s": st.median(x["agg_s"] for x in rs),
            "seeds": rs[0]["seeds"], "tile_hits": rs[0]["tile_hits"],
            "unique_chains": rs[0]["unique_chains"], "direct_proj": rs[0]["direct_proj"],
            "deferred_proj": rs[0]["deferred_proj"], "weighted_proj_ratio": rs[0]["weighted_proj_ratio"],
            "digest": rs[0]["digest"],
        }
    return {"verified": verified, "summary": summary, "rows": rows}


def build_pf2_dense(ref_fa: Path, out_dir: Path, threads: int = 4, force: bool = False):
    if not force and (out_dir / "info.json").exists():
        try:
            info = json.loads((out_dir / "info.json").read_text())
            if info.get("keep_duplicates") is True and (out_dir / "ctable.bin").exists() and (out_dir / "build.log").exists():
                log_txt = (out_dir / "build.log").read_text(errors="replace")
                m_ctg = re.search(r"Total # of Contigs\s*:\s*(\d+)", log_txt)
                m_occ = re.search(r"Total # of contig vec entries:\s*(\d+)", log_txt)
                return {
                    "num_contigs": int(m_ctg.group(1)) if m_ctg else int(info.get("num_contigs", 0)),
                    "contig_vec_entries": int(m_occ.group(1)) if m_occ else 0,
                    "dense_bytes": sum((out_dir / f).stat().st_size for f in PF2_DENSE_NEEDED if (out_dir / f).exists()),
                }
        except Exception:
            pass
    shutil.rmtree(out_dir, ignore_errors=True)
    out_dir.mkdir(parents=True, exist_ok=True)
    log_txt = run_cmd([PF_BIN, "index", "-r", ref_fa, "-o", out_dir, "-k", "15", "-p", str(threads),
                       "--noClip", "--keepDuplicates", "--keepFixedFasta"])
    (out_dir / "build.log").write_text(log_txt)
    info = json.loads((out_dir / "info.json").read_text())
    m_ctg = re.search(r"Total # of Contigs\s*:\s*(\d+)", log_txt)
    m_occ = re.search(r"Total # of contig vec entries:\s*(\d+)", log_txt)
    return {
        "num_contigs": int(m_ctg.group(1)) if m_ctg else int(info.get("num_contigs", 0)),
        "contig_vec_entries": int(m_occ.group(1)) if m_occ else 0,
        "dense_bytes": sum((out_dir / f).stat().st_size for f in PF2_DENSE_NEEDED if (out_dir / f).exists()),
    }


def save_ckpt(obj: dict):
    p = RES / "clmt_job1_checkpoint.json"
    tmp = p.with_suffix(".partial")
    tmp.write_text(json.dumps(obj, indent=2))
    tmp.replace(p)


def run_part_a_and_b(ckpt: dict):
    print("\n================ PART A & B: HLA 3.66 + 10 CHR19 (CLMT vs CDC vs REG vs PF2) ================", flush=True)
    WORK.mkdir(parents=True, exist_ok=True)
    RES.mkdir(parents=True, exist_ok=True)

    # ---- 1. Pooled HLA 3.66 ----
    hla_in = UNIFIED / "HLA_inputs"
    hla_ref = hla_in / "ref.fa"
    hla_ids = hla_in / "ids"
    hla_q = hla_in / "NA11995.queries"
    ids_bytes = hla_ids.stat().st_size

    w_hla = WORK / "HLA"
    w_hla.mkdir(exist_ok=True)
    shutil.copyfile(hla_ids, w_hla / "ids")
    b_clmt = build_tile(hla_ref, -23, w_hla / "clmt.idx", "clmt", w_hla)
    b_cdc = build_tile(hla_ref, 0, w_hla / "cdc.idx", "cdc", w_hla)
    b_reg20 = build_tile(hla_ref, 20, w_hla / "reg20.idx", "reg20", w_hla)
    b_reg47 = build_tile(hla_ref, 47, w_hla / "reg47.idx", "reg47", w_hla)
    b_reg48 = build_tile(hla_ref, 48, w_hla / "reg48.idx", "reg48", w_hla)
    print(f"  [HLA builds] CLMT={b_clmt['index_bytes']/1048576:.2f} MiB ({b_clmt['tiles']}t, {b_clmt['origins']:,}o, {b_clmt['heavy']}h, {b_clmt['build_wall_s']:.2f}s) | "
          f"CDC={b_cdc['index_bytes']/1048576:.2f} MiB ({b_cdc['tiles']}t, {b_cdc['origins']:,}o, {b_cdc['heavy']}h, {b_cdc['build_wall_s']:.2f}s)", flush=True)

    # Audit CLMT vs CDC exact coordinate agreement on HLA!
    a_cdc = run_cmd([SERVE_PACKED, "audit", "content_packed", w_hla / "cdc.idx", hla_q, hla_ref], cwd=w_hla)
    a_clmt = run_cmd([SERVE_PACKED, "audit", "clmt_packed", w_hla / "clmt.idx", hla_q, hla_ref], cwd=w_hla)
    assert a_cdc.strip() == a_clmt.strip(), f"HLA AUDIT MISMATCH:\nCDC: {a_cdc}\nCLMT: {a_clmt}"
    print(f"  [HLA Suite 1 Audit PASS] {a_clmt.strip()}", flush=True)

    # 6 balanced rotated Suite 1 runs comparing clmt_packed, clmt_decoded, content_packed, content_decoded, regular_packed
    s1_arms = [
        ("clmt_packed", SERVE_PACKED, w_hla / "clmt.idx", b_clmt["index_bytes"] + ids_bytes),
        ("clmt_decoded", SERVE_DECODED, w_hla / "clmt.idx", b_clmt["index_bytes"] + ids_bytes),
        ("content_packed", SERVE_PACKED, w_hla / "cdc.idx", b_cdc["index_bytes"] + ids_bytes),
        ("content_decoded", SERVE_DECODED, w_hla / "cdc.idx", b_cdc["index_bytes"] + ids_bytes),
        ("regular_packed", SERVE_PACKED, w_hla / "reg20.idx", b_reg20["index_bytes"] + ids_bytes),
    ]
    hla_s1_rows = []
    ref_dig = None
    for rep in range(6):
        order = s1_arms[rep % len(s1_arms):] + s1_arms[:rep % len(s1_arms)]
        if rep % 2 == 1:
            order = list(reversed(order))
        for slot, (name, binp, idxp, dep_b) in enumerate(order):
            out, m_wall, m_rss = measure_cmd([binp, "time", name, idxp, hla_q, hla_ref], cwd=w_hla)
            p = parse_serve_out(out)
            if ref_dig is None: ref_dig = p["digest"]
            assert p["digest"] == ref_dig, f"Digest mismatch on {name}"
            hla_s1_rows.append({"arm": name, "rep": rep, "slot": slot, "deployed_bytes": dep_b, "rss_kib": m_rss, **p})
    hla_s1_sum = {}
    for name, _, _, dep_b in s1_arms:
        rs = [x for x in hla_s1_rows if x["arm"] == name]
        hla_s1_sum[name] = {
            "deployed_bytes": dep_b,
            "median_load_ms": st.median(x["load_ms"] for x in rs),
            "median_query_s": st.median(x["query_s"] for x in rs),
            "median_wall_s": st.median(x["wall_s"] for x in rs),
            "median_rss_kib": st.median(x["rss_kib"] for x in rs),
            "digest": rs[0]["digest"],
        }
        print(f"  [HLA S1] {name:16s}: disk={dep_b/1048576:5.2f} MiB load={hla_s1_sum[name]['median_load_ms']:5.2f}ms "
              f"query={hla_s1_sum[name]['median_query_s']:.3f}s wall={hla_s1_sum[name]['median_wall_s']:.3f}s rss={hla_s1_sum[name]['median_rss_kib']/1024:.1f}MiB", flush=True)

    # Suite 2 on HLA (8 arms with CLMT_tile_chain!)
    pf2_hla = w_hla / "pf2_dense"
    print("  Ensuring Pufferfish2 dense (--noClip --keepDuplicates) for HLA...", flush=True)
    pf2_hla_meta = build_pf2_dense(hla_ref, pf2_hla, threads=4)

    if "hla" in ckpt:
        print("  [Checkpoint] Reusing completed HLA S1+S2.", flush=True)
        hla_block = ckpt["hla"]
    else:
        fqs_na12812 = [REP_DIR / "NA12812/1.fq", REP_DIR / "NA12812/2.fq"]
        fqs_all3 = [REP_DIR / f"{d}/{i}.fq" for d in ("NA12812", "HG00096", "NA06984") for i in (1, 2)]
        hla_s2 = {}
        for mode_bin, tag_m in [(CHAIN_DEC, "decoded"), (CHAIN_PACK, "packed")]:
            for wname, step, max_r, reps, fqs in [
                (f"HLA_step1_2k_{tag_m}", "1", "2000", "5", fqs_na12812),
                (f"HLA_minw4_15k_{tag_m}", "-4", "0", "3", fqs_all3),
                (f"HLA_step5_15k_{tag_m}", "5", "0", "3", fqs_all3),
            ]:
                out = run_cmd([mode_bin, w_hla / "cdc.idx", w_hla / "reg20.idx", w_hla / "reg47.idx", w_hla / "reg48.idx",
                               pf2_hla, step, max_r, reps, "--clmt", w_hla / "clmt.idx", *fqs])
                res = parse_chain_out(out)
                hla_s2[wname] = res
                sc = res["summary"]["CLMT_tile_chain"]
                sd = res["summary"]["CDC_tile_chain"]
                sp2 = res["summary"]["PF2_unitig_chain"]
                sr48 = res["summary"]["REG48_tile_chain"]
                print(f"  [HLA S2 {wname}] CLMT={sc['median_s']:.3f}s (rho={sc['weighted_proj_ratio']:.2f}x) | "
                      f"CDC={sd['median_s']:.3f}s ({sd['weighted_proj_ratio']:.2f}x) | REG48={sr48['median_s']:.3f}s | "
                      f"PF2={sp2['median_s']:.3f}s ({sp2['weighted_proj_ratio']:.2f}x) | CLMT vs PF2={sp2['median_s']/sc['median_s']:.2f}x, vs CDC={sd['median_s']/sc['median_s']:.2f}x", flush=True)
        hla_block = {"builds": {"clmt": b_clmt, "cdc": b_cdc, "reg20": b_reg20, "reg47": b_reg47, "reg48": b_reg48, "pf2_dense": pf2_hla_meta},
                     "suite1_summary": hla_s1_sum, "suite1_rows": hla_s1_rows, "suite2": hla_s2}
        ckpt["hla"] = hla_block
        save_ckpt(ckpt)

    # ---- 2. All 10 HPRC v2.1 chr19 panels ----
    freeze = json.loads((TABLE6 / "frozen.json").read_text())
    chr19_s1 = list(ckpt.get("chr19_suite1", []))
    chr19_s2 = list(ckpt.get("chr19_suite2", []))
    done_locs = {x["locus"] for x in chr19_s2}
    for item in freeze["rows"]:
        loc = item["locus"]
        if loc in done_locs:
            print(f"  [Checkpoint] Skipping completed chr19 {loc}", flush=True)
            continue
        donor = item["donor"]
        w_loc = WORK / loc
        w_loc.mkdir(exist_ok=True)
        recs = load_fa_records(loc, donor)
        ref_fa = w_loc / "ref.fa"
        ids_p = w_loc / "ids"
        ref_fa.write_text("".join(f">{n}\n{s}\n" for n, s in recs))
        ids_p.write_text("".join(f"{n}\n" for n, _ in recs))
        id_b = ids_p.stat().st_size

        # Extract 50,838 donor 15-mers and 2,000 donor reads
        fq_gz = TABLE6 / "fresh_represented_chr19" / donor / f"{loc}.fq.gz"
        q_path = w_loc / "queries"
        fq_plain = w_loc / "reads.fq"
        q_list = []
        n_rd = 0
        with gzip.open(fq_gz, "rt") as inp, fq_plain.open("w") as out_fq:
            while True:
                h1 = inp.readline()
                if not h1: break
                seq = inp.readline().strip()
                h3 = inp.readline()
                qual = inp.readline().strip()
                if n_rd < 2000:
                    out_fq.write(f"{h1}{seq}\n{h3}{qual}\n")
                    n_rd += 1
                if len(q_list) < 50838:
                    for i in range(len(seq) - 14):
                        km = seq[i:i + 15]
                        if set(km) <= {"A", "C", "G", "T"}:
                            q_list.append(km)
                            if len(q_list) >= 50838: break
                if n_rd >= 2000 and len(q_list) >= 50838:
                    break
        q_path.write_text("\n".join(q_list) + "\n")

        bc = build_tile(ref_fa, -23, w_loc / "clmt.idx", "clmt", w_loc)
        bd = build_tile(ref_fa, 0, w_loc / "cdc.idx", "cdc", w_loc)
        b20 = build_tile(ref_fa, 20, w_loc / "reg20.idx", "reg20", w_loc)
        b47 = build_tile(ref_fa, 47, w_loc / "reg47.idx", "reg47", w_loc)
        b48 = build_tile(ref_fa, 48, w_loc / "reg48.idx", "reg48", w_loc)
        pf2_dir = w_loc / "pf2_dense"
        build_pf2_dense(ref_fa, pf2_dir, threads=4)

        # Audit CLMT == CDC exact on chr19!
        au_d = run_cmd([SERVE_PACKED, "audit", "content_packed", w_loc / "cdc.idx", q_path, ref_fa], cwd=w_loc)
        au_c = run_cmd([SERVE_PACKED, "audit", "clmt_packed", w_loc / "clmt.idx", q_path, ref_fa], cwd=w_loc)
        assert au_d.strip() == au_c.strip(), f"chr19 audit mismatch {loc}"

        # Suite 1 rotated (6 reps)
        loc_arms = [
            ("clmt_packed", SERVE_PACKED, w_loc / "clmt.idx", bc["index_bytes"] + id_b),
            ("clmt_decoded", SERVE_DECODED, w_loc / "clmt.idx", bc["index_bytes"] + id_b),
            ("content_packed", SERVE_PACKED, w_loc / "cdc.idx", bd["index_bytes"] + id_b),
            ("content_decoded", SERVE_DECODED, w_loc / "cdc.idx", bd["index_bytes"] + id_b),
        ]
        l_rows = []
        ldig = None
        for rep in range(6):
            order = loc_arms[rep % len(loc_arms):] + loc_arms[:rep % len(loc_arms)]
            if rep % 2 == 1: order = list(reversed(order))
            for slot, (name, binp, idxp, dep_b) in enumerate(order):
                out, _, mrss = measure_cmd([binp, "time", name, idxp, q_path, ref_fa], cwd=w_loc)
                p = parse_serve_out(out)
                if ldig is None: ldig = p["digest"]
                assert p["digest"] == ldig
                l_rows.append({"arm": name, "rep": rep, "slot": slot, "deployed_bytes": dep_b, "rss_kib": mrss, **p})
        lsum = {}
        for name, _, _, dep_b in loc_arms:
            rs = [x for x in l_rows if x["arm"] == name]
            lsum[name] = {
                "deployed_bytes": dep_b,
                "median_load_ms": st.median(x["load_ms"] for x in rs),
                "median_query_s": st.median(x["query_s"] for x in rs),
                "median_wall_s": st.median(x["wall_s"] for x in rs),
                "median_rss_kib": st.median(x["rss_kib"] for x in rs),
            }
        chr19_s1.append({"locus": loc, "donor": donor, "builds": {"clmt": bc, "cdc": bd}, "summary": lsum})

        # Suite 2 rotated (5 reps, 8 arms)
        loc_c2 = {"locus": loc, "donor": donor, "index_bytes": {"clmt": bc["index_bytes"], "cdc": bd["index_bytes"], "reg20": b20["index_bytes"], "reg47": b47["index_bytes"], "reg48": b48["index_bytes"]}}
        for mkey, step in [("step1", "1"), ("minw4", "-4"), ("step5", "5")]:
            out = run_cmd([CHAIN_DEC, w_loc / "cdc.idx", w_loc / "reg20.idx", w_loc / "reg47.idx", w_loc / "reg48.idx",
                           pf2_dir, step, "2000", "5", "--clmt", w_loc / "clmt.idx", fq_plain])
            loc_c2[mkey] = parse_chain_out(out)
        chr19_s2.append(loc_c2)
        sc1 = loc_c2["step1"]["summary"]["CLMT_tile_chain"]
        sd1 = loc_c2["step1"]["summary"]["CDC_tile_chain"]
        sp1 = loc_c2["step1"]["summary"]["PF2_unitig_chain"]
        print(f"  [chr19 {loc}] S1 wall: CLMT_dec={lsum['clmt_decoded']['median_wall_s']:.3f}s vs CDC_dec={lsum['content_decoded']['median_wall_s']:.3f}s | "
              f"S2 step1: CLMT={sc1['median_s']:.4f}s vs CDC={sd1['median_s']:.4f}s vs PF2={sp1['median_s']:.4f}s", flush=True)
        ckpt["chr19_suite1"] = chr19_s1
        ckpt["chr19_suite2"] = chr19_s2
        save_ckpt(ckpt)

    # Keep pf2_hla until Part D finishes so we don't rebuild it
    return {
        "hla": hla_block,
        "chr19_suite1": chr19_s1,
        "chr19_suite2": chr19_s2,
    }


def comp_dna(s: str) -> str:
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def run_part_c_snp_and_inversion():
    print("\n================ PART C: FIXED-L PRIVATE-SNP & 50% INVERSION ABLATION ================", flush=True)
    w_c = WORK / "part_c"
    w_c.mkdir(parents=True, exist_ok=True)
    rows = []
    for treatment in ["aligned", "shifted48", "shifted48_inv50"]:
        for B in [0, 4, 8, 16, 32, 64, 128, 160]:
            rng = random.Random(20261213)
            bb = [rng.choice("ACGT") for _ in range(3000)]
            usable = list(range(60, 3000 - 60, 16))
            sites = sorted(rng.sample(usable, B)) if B > 0 else []
            recs = []
            for i in range(200):
                seq = list(bb)
                if i < B:
                    pos = sites[i]
                    seq[pos] = {"A": "C", "C": "G", "G": "T", "T": "A"}[seq[pos]]
                s = "".join(seq)
                if "shifted48" in treatment:
                    pad = i % 48
                    fl = "".join(rng.choices("ACGT", k=48))
                    s = fl[:pad] + s + fl[pad:]
                if treatment == "shifted48_inv50" and (i % 2 == 1):
                    s = comp_dna(s)
                recs.append((f"h{i}", s))
            fa = w_c / f"{treatment}_B{B}.fa"
            fa.write_text("".join(f">{n}\n{s}\n" for n, s in recs))
            bc = build_tile(fa, -23, w_c / "clmt.idx", "clmt", w_c)
            bd = build_tile(fa, 0, w_c / "cdc.idx", "cdc", w_c)
            br = build_tile(fa, 48, w_c / "reg48.idx", "reg48", w_c)
            pf_d = w_c / "pf2_d"
            pf_meta = build_pf2_dense(fa, pf_d, threads=4, force=True)
            pf2_dense_b = pf_meta["dense_bytes"]
            pf_s = w_c / "pf2_s4"
            shutil.rmtree(pf_s, ignore_errors=True)
            run_cmd([SP_BIN, "-i", pf_d, "-o", pf_s, "strided-bv", "--stride", "4"])
            pf2_sbv4_b = sum(f.stat().st_size for f in pf_s.rglob("*") if f.is_file() and not f.is_symlink())
            row = {
                "treatment": treatment, "N": 200, "L": 3000, "B": B,
                "pf2_unitigs": pf_meta["num_contigs"], "pf2_occs": pf_meta["contig_vec_entries"],
                "pf2_dense_bytes": pf2_dense_b, "pf2_sbv4_bytes": pf2_sbv4_b,
                "clmt_tiles": bc["tiles"], "clmt_heavy": bc["heavy"], "clmt_bytes": bc["index_bytes"],
                "cdc_tiles": bd["tiles"], "cdc_heavy": bd["heavy"], "cdc_bytes": bd["index_bytes"],
                "reg48_tiles": br["tiles"], "reg48_heavy": br["heavy"], "reg48_bytes": br["index_bytes"],
            }
            rows.append(row)
            if B in (0, 32, 64, 160):
                print(f"  [{treatment:15s} B={B:3d}] CLMT={bc['tiles']:4d}t {bc['index_bytes']/1024:6.1f}KiB | "
                      f"CDC={bd['tiles']:4d}t {bd['index_bytes']/1024:6.1f}KiB | REG48={br['index_bytes']/1024:6.1f}KiB | "
                      f"PF2_d={pf2_dense_b/1024:6.1f}KiB ({pf_meta['contig_vec_entries']} occs)", flush=True)
    shutil.rmtree(w_c, ignore_errors=True)
    return rows


def run_part_d_radius_sweep():
    print("\n================ PART D: CLMT RADIUS SENSITIVITY SWEEP ON HLA 3.66 ================", flush=True)
    w_d = WORK / "part_d"
    w_d.mkdir(parents=True, exist_ok=True)
    hla_in = UNIFIED / "HLA_inputs"
    hla_ref, hla_ids, hla_q = hla_in / "ref.fa", hla_in / "ids", hla_in / "NA11995.queries"
    fqs_na12812 = [REP_DIR / "NA12812/1.fq", REP_DIR / "NA12812/2.fq"]
    pf2_hla = WORK / "HLA/pf2_dense"
    build_pf2_dense(hla_ref, pf2_hla, threads=4)
    sweep = []
    w_hla = WORK / "HLA"
    for rad in [11, 15, 23, 31, 47]:
        idxp = w_d / f"clmt_r{rad}.idx"
        b = build_tile(hla_ref, -rad, idxp, f"r{rad}", w_hla)
        # Time 3 reps Suite 1 decoded + 2 reps Suite 2 step=1
        qs, ws = [], []
        for _ in range(3):
            out, _, rss = measure_cmd([SERVE_DECODED, "time", "clmt_decoded", idxp, hla_q, hla_ref], cwd=w_hla)
            p = parse_serve_out(out)
            qs.append(p["query_s"]); ws.append(p["wall_s"])
        out_c = run_cmd([CHAIN_DEC, WORK / "HLA/cdc.idx", WORK / "HLA/reg20.idx", WORK / "HLA/reg47.idx", WORK / "HLA/reg48.idx",
                         pf2_hla, "1", "2000", "2", "--clmt", idxp, *fqs_na12812])
        c_res = parse_chain_out(out_c)["summary"]["CLMT_tile_chain"]
        row = {
            "radius": rad, "expected_len_bp": 2 * rad + 1,
            "tiles": b["tiles"], "heavy": b["heavy"],
            "deployed_bytes": b["index_bytes"] + hla_ids.stat().st_size,
            "build_s": b["build_wall_s"],
            "s1_decoded_query_s": st.median(qs), "s1_decoded_wall_s": st.median(ws),
            "s2_step1_s": c_res["median_s"], "s2_step1_rho": c_res["weighted_proj_ratio"],
            "s2_step1_deferred_proj": c_res["deferred_proj"],
        }
        sweep.append(row)
        print(f"  [r={rad:2d} E[l]={2*rad+1:2d}] disk={row['deployed_bytes']/1048576:5.2f}MiB tiles={b['tiles']:6d} heavy={b['heavy']:4d} "
              f"S1_wall={row['s1_decoded_wall_s']:.3f}s S2_step1={row['s2_step1_s']:.3f}s rho={row['s2_step1_rho']:.2f}x", flush=True)
    shutil.rmtree(pf2_hla, ignore_errors=True)
    shutil.rmtree(w_d, ignore_errors=True)
    return sweep


def main():
    t0 = time.time()
    RES.mkdir(parents=True, exist_ok=True)
    out_p = RES / "clmt_job1_results.json"
    if "--only-part-c" in sys.argv and out_p.exists():
        d = json.loads(out_p.read_text())
        d["part_c_snp_inversion"] = run_part_c_snp_and_inversion()
        out_p.write_text(json.dumps(d, indent=2))
        print(f"UPDATED_PART_C in {time.time()-t0:.1f}s -> {out_p}", flush=True)
        return
    ckpt_p = RES / "clmt_job1_checkpoint.json"
    ckpt = json.loads(ckpt_p.read_text()) if ckpt_p.exists() else {}
    part_ab = run_part_a_and_b(ckpt)
    part_c = ckpt.get("part_c_snp_inversion")
    if part_c is None:
        part_c = run_part_c_snp_and_inversion()
        ckpt["part_c_snp_inversion"] = part_c
        save_ckpt(ckpt)
    part_d = ckpt.get("part_d_radius_sweep")
    if part_d is None:
        part_d = run_part_d_radius_sweep()
        ckpt["part_d_radius_sweep"] = part_d
        save_ckpt(ckpt)
    out = {
        "host": {"platform": platform.platform(), "cpu": platform.processor()},
        "part_ab": part_ab,
        "part_c_snp_inversion": part_c,
        "part_d_radius_sweep": part_d,
        "elapsed_s": time.time() - t0,
    }
    out_p = RES / "clmt_job1_results.json"
    out_p.write_text(json.dumps(out, indent=2))
    print(f"\nDONE Job 1 in {out['elapsed_s']:.1f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
