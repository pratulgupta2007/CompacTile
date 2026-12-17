#!/usr/bin/env python3
"""Job 2 (Bare-Metal Postman, pinned single-core, sequential):
Full 5 Mbp HPRC v2.1 Human MHC Pangenome Scaling & Benchmark (GRCh38.chr6:28,510,120-33,480,577; up to N=460 haplotypes = 2.244 Gbp).
Tests ALL three pre-registered scaling predictions + Suite 1 Pareto + Suite 2 exact diagonal voting + CLMT vs Forward CDC
across N in {10, 25, 50, 100, 200, 460} real human MHC haplotypes!"""
from pathlib import Path
import json, os, platform, random, re, shutil, statistics as st, subprocess as sp, sys, time

os.sched_setaffinity(0, {0})
ENV = dict(os.environ, LC_ALL="C", OMP_NUM_THREADS="1", RAYON_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")

V2 = Path.home() / "tesslocate_v2"
BUILD = V2 / "build"
RES = V2 / "results"
DATA = V2 / "data/mhc"
WORK = V2 / "work_mhc"
UNIFIED = Path.home() / "postman_unified_20261213"

PF_BIN = UNIFIED / "bin/pufferfish"
BUILD_PANEL = BUILD / "build_panel"
SERVE_PACKED = BUILD / "serve_packed"
SERVE_DECODED = BUILD / "serve_decoded"
CHAIN_DEC = BUILD / "exp3_chaining_decoded"
MEASURE = BUILD / "measure"

PF2_DENSE_NEEDED = (
    "info.json mphf.bin seq.bin refseq.bin reflengths.bin refAccumLengths.bin "
    "complete_ref_lens.bin rank.bin pos.bin ctable.bin ctg_offsets.bin"
).split()


def run_cmd(cmd, cwd=None, timeout=1800):
    r = sp.run(list(map(str, cmd)), cwd=cwd, env=ENV, capture_output=True, text=True, timeout=timeout)
    if r.returncode != 0:
        raise RuntimeError((list(map(str, cmd)), r.returncode, r.stdout[-1500:], r.stderr[-3000:]))
    return r.stdout + "\n" + r.stderr


def measure_cmd(cmd, cwd=None, timeout=3600, combine_err=False):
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


def read_fa(p: Path):
    recs, name, seq = [], None, []
    for ln in p.read_text().splitlines():
        if ln.startswith(">"):
            if name is not None: recs.append((name, "".join(seq)))
            name, seq = ln[1:].strip().split()[0], []
        else:
            seq.append(ln.strip().upper())
    if name is not None: recs.append((name, "".join(seq)))
    return recs


def sanitize_acgt(s: str) -> str:
    # Replace rare non-ACGT IUPAC/N characters deterministically? Better: check if any exist!
    return re.sub(r"[^ACGT]", "", s)


def parse_serve(txt: str):
    toks = txt.strip().splitlines()[-1].split()
    load_s = float(toks[0])
    query_s = float(toks[1])
    return {
        "load_ms": load_s * 1000.0, "query_s": query_s,
        "wall_s": load_s + query_s, "hits": int(toks[2]), "digest": toks[3],
    }


def parse_chain(txt: str):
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
    for r in rows: by_arm.setdefault(r["arm"], []).append(r)
    summary = {}
    for arm, rs in sorted(by_arm.items()):
        summary[arm] = {
            "median_s": st.median(x["total_s"] for x in rs),
            "min_s": min(x["total_s"] for x in rs), "max_s": max(x["total_s"] for x in rs),
            "median_lookup_chain_s": st.median(x["lookup_chain_s"] for x in rs),
            "median_project_s": st.median(x["project_s"] for x in rs),
            "median_agg_s": st.median(x["agg_s"] for x in rs),
            "seeds": rs[0]["seeds"], "tile_hits": rs[0]["tile_hits"],
            "unique_chains": rs[0]["unique_chains"], "direct_proj": rs[0]["direct_proj"],
            "deferred_proj": rs[0]["deferred_proj"], "weighted_proj_ratio": rs[0]["weighted_proj_ratio"],
            "digest": rs[0]["digest"],
        }
    return {"verified": verified, "summary": summary}


def build_tile(ref_fa: Path, width: int, out_idx: Path, tag: str, cwd: Path):
    out, w_s, rss = measure_cmd([BUILD_PANEL, ref_fa, str(width), str(width), out_idx, tag], cwd=cwd)
    parts = [l for l in out.splitlines() if l.startswith(tag + ",")][-1].split(",")
    st_out = run_cmd([SERVE_PACKED, "stats", "content_packed", out_idx, "-", "-"], cwd=cwd)
    st_toks = st_out.strip().split()
    return {
        "build_s": w_s, "build_rss_kib": rss, "index_bytes": out_idx.stat().st_size,
        "tiles": int(parts[2]), "origins": int(st_toks[1]), "heavy": int(parts[3]),
        "heavy_bytes": int(parts[4]), "light_bytes": int(parts[5]),
    }


def main():
    t0 = time.time()
    WORK.mkdir(parents=True, exist_ok=True)
    RES.mkdir(parents=True, exist_ok=True)

    panel_raw = read_fa(DATA / "mhc_panel.fa")
    holdout_raw = read_fa(DATA / "mhc_holdout.fa")
    # Check non-ACGT count
    non_acgt = sum(len(s) - len(sanitize_acgt(s)) for _, s in panel_raw)
    print(f"Loaded {len(panel_raw)} MHC panel haplotypes, {len(holdout_raw)} holdout haplotypes (non-ACGT chars={non_acgt}).", flush=True)
    panel = [(n, sanitize_acgt(s)) for n, s in panel_raw]
    holdout = [(n, sanitize_acgt(s)) for n, s in holdout_raw]

    # Deterministic shuffled order for nested subsets N in {10, 25, 50, 100, 200, 460}
    rng_ord = random.Random(20261214)
    order = list(range(len(panel)))
    rng_ord.shuffle(order)
    ordered_panel = [panel[i] for i in order]

    # Deterministic held-out HG00097 queries (50,000 15-mers for Suite 1) & 2,000 150-bp reads (0.1% sub rate) for Suite 2
    rng_q = random.Random(20261214)
    q_path = WORK / "mhc_holdout_50k.queries"
    fq_path = WORK / "mhc_holdout_2k.fq"
    queries = []
    for _ in range(50000):
        _, seq = holdout[rng_q.randrange(len(holdout))]
        pos = rng_q.randrange(0, len(seq) - 15)
        queries.append(seq[pos:pos + 15])
    q_path.write_text("\n".join(queries) + "\n")

    sub_map = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
    with fq_path.open("w") as fq:
        for ri in range(2000):
            _, seq = holdout[ri % len(holdout)]
            pos = rng_q.randrange(0, len(seq) - 150)
            rd = list(seq[pos:pos + 150])
            for bi in range(150):
                if rng_q.random() < 0.001:
                    rd[bi] = sub_map[rd[bi]][rng_q.randrange(3)]
            s_rd = "".join(rd)
            if ri % 2 == 1:
                s_rd = s_rd.translate(str.maketrans("ACGT", "TGCA"))[::-1]
            fq.write(f"@mhc_r{ri}\n{s_rd}\n+\n{'I'*150}\n")
    print(f"Prepared {len(queries)} holdout 15-mers and 2,000 150-bp holdout reads (50% RC, 0.1% error).", flush=True)

    out_path = RES / "mhc_5mbp_scaling.json"
    if out_path.exists():
        results = json.loads(out_path.read_text())
        done_ns = {e["N"] for e in results.get("series", [])}
        print(f"Resuming MHC scaling from checkpoint; already completed Ns={sorted(done_ns)}", flush=True)
    else:
        results = {
            "host": {"platform": platform.platform(), "cpu": platform.processor()},
            "locus": "GRCh38.chr6:28510120-33480577",
            "holdout_haplotypes": [n for n, _ in holdout],
            "non_acgt_stripped": non_acgt,
            "series": [],
        }
        done_ns = set()

    Ns = [10, 25, 50, 100, 200, len(ordered_panel)]
    for N in Ns:
        if N in done_ns:
            print(f"\n[Checkpoint] Skipping completed N = {N}", flush=True)
            continue
        print(f"\n================ MHC 5 Mbp SCALING: N = {N} haplotypes ================", flush=True)
        sub = ordered_panel[:N]
        tot_bp = sum(len(s) for _, s in sub)
        wn = WORK / f"N{N}"
        shutil.rmtree(wn, ignore_errors=True)
        wn.mkdir(parents=True)
        ref_fa = wn / "ref.fa"
        ids_p = wn / "ids"
        ref_fa.write_text("".join(f">{n}\n{s}\n" for n, s in sub))
        ids_p.write_text("".join(f"{n}\n" for n, _ in sub))
        id_b = ids_p.stat().st_size

        # 1. Build TessLocate CLMT, Forward CDC, REG48, REG20 (handle regular-grid 2^22 tile overflow gracefully!)
        b_clmt = build_tile(ref_fa, -23, wn / "clmt.idx", "clmt", wn)
        b_cdc = build_tile(ref_fa, 0, wn / "cdc.idx", "cdc", wn)
        try:
            b_r48 = build_tile(ref_fa, 48, wn / "reg48.idx", "reg48", wn)
            r48_ok = True
        except Exception as exc:
            b_r48 = {"overflow_2p22": True, "error": str(exc)[:300]}
            r48_ok = False
        try:
            b_r20 = build_tile(ref_fa, 20, wn / "reg20.idx", "reg20", wn)
            r20_ok = True
        except Exception as exc:
            b_r20 = {"overflow_2p22": True, "error": str(exc)[:300]}
            r20_ok = False
        r48_s = f"{((b_r48['index_bytes']+id_b)/1048576):.2f}MiB" if r48_ok else "OVERFLOW(>2^22 tiles)"
        r20_s = f"{((b_r20['index_bytes']+id_b)/1048576):.2f}MiB" if r20_ok else "OVERFLOW(>2^22 tiles)"
        print(f"  [TessLocate] CLMT={((b_clmt['index_bytes']+id_b)/1048576):.2f}MiB ({b_clmt['tiles']:,}t, {b_clmt['origins']:,}o, {b_clmt['build_s']:.2f}s) | "
              f"CDC={((b_cdc['index_bytes']+id_b)/1048576):.2f}MiB ({b_cdc['tiles']:,}t, {b_cdc['origins']:,}o, {b_cdc['build_s']:.2f}s) | "
              f"REG48={r48_s} | REG20={r20_s}", flush=True)

        # 2. Build Move-r (locate-move and locate-rlzsa)
        mv_m = wn / "move_move.idx"
        mv_r = wn / "move_rlzsa.idx"
        _, bm_s, bm_rss = measure_cmd([SERVE_PACKED, "build", "move_move", mv_m, "-", ref_fa], cwd=wn)
        _, br_s, br_rss = measure_cmd([SERVE_PACKED, "build", "move_rlzsa", mv_r, "-", ref_fa], cwd=wn)
        mv_m_b = mv_m.stat().st_size + Path(str(mv_m) + ".bounds").stat().st_size + id_b
        mv_r_b = mv_r.stat().st_size + Path(str(mv_r) + ".bounds").stat().st_size + id_b
        print(f"  [Move-r] locate-move={mv_m_b/1048576:.2f}MiB ({bm_s:.2f}s, {bm_rss/1024:.0f}MiB RSS) | "
              f"locate-rlzsa={mv_r_b/1048576:.2f}MiB ({br_s:.2f}s, {br_rss/1024:.0f}MiB RSS)", flush=True)

        # 3. Build Pufferfish2 dense
        pf2_d = wn / "pf2_dense"
        pf2_d.mkdir()
        pf2_ok = True
        pf2_err = None
        try:
            pf_log, bp_s, bp_rss = measure_cmd(
                [PF_BIN, "index", "-r", ref_fa, "-o", pf2_d, "-k", "15", "-p", "1",
                 "--noClip", "--keepDuplicates", "--keepFixedFasta"],
                cwd=wn, timeout=3600, combine_err=True)
            pf2_info = json.loads((pf2_d / "info.json").read_text())
            m_ctg = re.search(r"Total # of Contigs\s*:\s*(\d+)", pf_log)
            m_occ = re.search(r"Total # of contig vec entries:\s*(\d+)", pf_log)
            n_ctgs = int(m_ctg.group(1)) if m_ctg else int(pf2_info.get("num_contigs", 0))
            n_occs = int(m_occ.group(1)) if m_occ else 0
            pf2_b = sum((pf2_d / f).stat().st_size for f in PF2_DENSE_NEEDED if (pf2_d / f).exists()) + id_b
            ctable_b = (pf2_d / "ctable.bin").stat().st_size if (pf2_d / "ctable.bin").exists() else 0
            print(f"  [Pufferfish2 dense] {pf2_b/1048576:.2f}MiB (ctable={ctable_b/1048576:.2f}MiB, {n_ctgs:,} unitigs, "
                  f"{n_occs:,} occs, {n_occs/N:.1f}/hap, {bp_s:.2f}s, {bp_rss/1024:.0f}MiB RSS)", flush=True)
        except Exception as exc:
            pf2_ok = False
            pf2_err = str(exc)[:600]
            print(f"  [Pufferfish2 dense FAILED at N={N}] {pf2_err}", flush=True)

        # 4. Suite 1 rotated bare-metal Locate (50,000 holdout 15-mers, 3 rotations, digest-verified across ALL engines!)
        s1_arms = [
            ("clmt_packed", SERVE_PACKED, "clmt_packed", wn / "clmt.idx", b_clmt["index_bytes"] + id_b),
            ("clmt_decoded", SERVE_DECODED, "clmt_decoded", wn / "clmt.idx", b_clmt["index_bytes"] + id_b),
            ("cdc_packed", SERVE_PACKED, "content_packed", wn / "cdc.idx", b_cdc["index_bytes"] + id_b),
            ("cdc_decoded", SERVE_DECODED, "content_decoded", wn / "cdc.idx", b_cdc["index_bytes"] + id_b),
            ("move_rlzsa", SERVE_PACKED, "move_rlzsa", mv_r, mv_r_b),
            ("move_move", SERVE_PACKED, "move_move", mv_m, mv_m_b),
        ]
        if pf2_ok:
            s1_arms.append(("pf2_dense", SERVE_PACKED, "pf2_dense", pf2_d, pf2_b))
        s1_rows = []
        ref_dig = None
        for rep in range(3):
            ord_a = s1_arms[rep % len(s1_arms):] + s1_arms[:rep % len(s1_arms)]
            if rep % 2 == 1: ord_a = list(reversed(ord_a))
            for slot, (name, binp, kind, idxp, dep_b) in enumerate(ord_a):
                out, _, mrss = measure_cmd([binp, "time", kind, idxp, q_path, ref_fa], cwd=wn)
                p = parse_serve(out)
                if ref_dig is None: ref_dig = p["digest"]
                assert p["digest"] == ref_dig, f"MHC N={N} S1 digest mismatch on {name}: {p['digest']} != {ref_dig}"
                s1_rows.append({"arm": name, "rep": rep, "slot": slot, "deployed_bytes": dep_b, "rss_kib": mrss, **p})
        s1_sum = {}
        for name, _, _, _, dep_b in s1_arms:
            rs = [x for x in s1_rows if x["arm"] == name]
            s1_sum[name] = {
                "deployed_bytes": dep_b,
                "kib_per_hap": dep_b / N / 1024.0,
                "median_load_ms": st.median(x["load_ms"] for x in rs),
                "median_query_s": st.median(x["query_s"] for x in rs),
                "median_wall_s": st.median(x["wall_s"] for x in rs),
                "median_rss_kib": st.median(x["rss_kib"] for x in rs),
                "hits": rs[0]["hits"],
                "digest": rs[0]["digest"],
            }
        pf2_str = f"PF2={s1_sum['pf2_dense']['median_wall_s']:.3f}s ({s1_sum['pf2_dense']['median_rss_kib']/1024:.0f}MiB)" if pf2_ok else "PF2=FAILED"
        print(f"  [S1 50k hits={s1_sum['clmt_decoded']['hits']:,}] CLMT_dec={s1_sum['clmt_decoded']['median_wall_s']:.3f}s ({s1_sum['clmt_decoded']['median_rss_kib']/1024:.0f}MiB) | "
              f"CDC_dec={s1_sum['cdc_decoded']['median_wall_s']:.3f}s | {pf2_str} | "
              f"Move_rlz={s1_sum['move_rlzsa']['median_wall_s']:.3f}s | Move_mv={s1_sum['move_move']['median_wall_s']:.3f}s", flush=True)

        # 5. Suite 2 exact diagonal voting (2,000 holdout 150-bp reads, step=1 & min_w4, 3 rotations, elementwise verified!)
        # Note: reuse reg48.idx in the reg47 slot so we benchmark CLMT, CDC, REG48, REG20, PF2_unitig, CDC_per_seed, PF2_per_seed!
        s2_out = {}
        if pf2_ok:
            r20_arg = (wn / "reg20.idx") if r20_ok else (wn / "cdc.idx")
            r48_arg = (wn / "reg48.idx") if r48_ok else (wn / "cdc.idx")
            for mkey, step in [("step1", "1"), ("minw4", "-4")]:
                out = run_cmd([CHAIN_DEC, wn / "cdc.idx", r20_arg, r48_arg, r48_arg,
                               pf2_d, step, "2000", "3", "--clmt", wn / "clmt.idx", fq_path], cwd=wn, timeout=3600)
                parsed = parse_chain(out)
                if not r20_ok:
                    parsed["summary"].pop("REG20_tile_chain", None)
                if not r48_ok:
                    parsed["summary"].pop("REG47_tile_chain", None)
                    parsed["summary"].pop("REG48_tile_chain", None)
                s2_out[mkey] = parsed
                sc = s2_out[mkey]["summary"]["CLMT_tile_chain"]
                sd = s2_out[mkey]["summary"]["CDC_tile_chain"]
                sr_s = f"{s2_out[mkey]['summary']['REG48_tile_chain']['median_s']:.3f}s" if r48_ok else "OVERFLOW"
                sp2 = s2_out[mkey]["summary"]["PF2_unitig_chain"]
                print(f"  [S2 {mkey}] CLMT={sc['median_s']:.3f}s (rho={sc['weighted_proj_ratio']:.2f}x) | "
                      f"CDC={sd['median_s']:.3f}s ({sd['weighted_proj_ratio']:.2f}x) | REG48={sr_s} | "
                      f"PF2={sp2['median_s']:.3f}s ({sp2['weighted_proj_ratio']:.2f}x) | CLMT vs PF2={sp2['median_s']/sc['median_s']:.2f}x", flush=True)

        pf2_build_entry = (
            {
                "build_s": bp_s, "build_rss_kib": bp_rss, "deployed_bytes": pf2_b, "ctable_bytes": ctable_b,
                "unitigs": n_ctgs, "occs": n_occs,
                "occs_per_hap": n_occs / N,
            } if pf2_ok else {"error": pf2_err}
        )
        entry = {
            "N": N, "total_bp": tot_bp, "mean_bp": tot_bp / N,
            "builds": {
                "clmt": b_clmt, "cdc": b_cdc, "reg48": b_r48, "reg20": b_r20,
                "move_move": {"build_s": bm_s, "build_rss_kib": bm_rss, "deployed_bytes": mv_m_b},
                "move_rlzsa": {"build_s": br_s, "build_rss_kib": br_rss, "deployed_bytes": mv_r_b},
                "pf2_dense": pf2_build_entry,
            },
            "suite1": s1_sum,
            "suite2": s2_out,
        }
        results["series"].append(entry)
        results["elapsed_s"] = time.time() - t0
        out_path.write_text(json.dumps(results, indent=2))

        # Clean large temporary indexes before next N to stay gentle on disk
        shutil.rmtree(wn, ignore_errors=True)

    print(f"\nDONE Job 2 (5 Mbp HPRC v2.1 MHC up to N={Ns[-1]}) in {time.time()-t0:.1f}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
