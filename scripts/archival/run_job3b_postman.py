#!/usr/bin/env python3
"""Bare-metal single-core benchmark for vote-aggregator fairness and k in {15, 21, 31} decomposition:
  Part A: Best-of-Radix-or-Hash deferred diagonal voting on HLA 3.66 (step=1, min_w4, step=5),
          all 10 chr19 panels (step=1), and 5 Mbp MHC (N=50, step=1 & min_w4),
          elementwise verified per read across both aggregators.
  Part B: Single-haplotype (N=1) vs. pooled bidirected cDBG unitig fragmentation
          and read-level projection (rho) decomposition on HLA 3.66, all 10 chr19 panels,
          and 5 Mbp MHC (N=10, 50, 100).
"""
from pathlib import Path
import gzip, json, os, random, re, shutil, statistics as st, subprocess as sp, sys, time

os.sched_setaffinity(0, {0})
ENV = dict(os.environ, LC_ALL="C", OMP_NUM_THREADS="1", RAYON_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")

V2 = Path.home() / "tesslocate_v2"
BUILD = V2 / "build"
RES = V2 / "results"
WORK = V2 / "work_job3b"
UNIFIED = Path.home() / "postman_unified_20261213"
TABLE6 = Path.home() / "table6_clean_mFB45YsV/table6"
REP_DIR = Path.home() / "native_provider_replication_dec13"
DATA_MHC = V2 / "data/mhc"

PF_BIN = UNIFIED / "bin/pufferfish"
BUILD_PANEL = BUILD / "build_panel"
CHAIN_DEC = BUILD / "exp3_chaining_decoded"
K_DECOMP = BUILD / "k_decomp"

sys.path.insert(0, str(TABLE6 / "phase_all_chr19"))
from freeze import records as load_chr19_records


def run_cmd(cmd, cwd=None, timeout=1800):
    r = sp.run(list(map(str, cmd)), cwd=cwd, env=ENV, capture_output=True, text=True, timeout=timeout)
    if r.returncode != 0:
        raise RuntimeError((list(map(str, cmd)), r.returncode, r.stdout[-1500:], r.stderr[-3000:]))
    return r.stdout + "\n" + r.stderr


def parse_chain(txt: str):
    ver = None
    rows = []
    for ln in txt.splitlines():
        if ln.startswith("ELEMENTWISE_VERIFIED "):
            ver = dict(re.findall(r"(\w+)=([^\s]+)", ln))
        elif ln.startswith("ROW "):
            kv = dict(re.findall(r"(\w+)=([^\s]+)", ln))
            dp, fp = int(kv["direct_proj"]), int(kv["deferred_proj"])
            rows.append({
                "arm": kv["arm"], "rep": int(kv["rep"]), "slot": int(kv["slot"]),
                "total_s": float(kv["time"]), "lookup_chain_s": float(kv["lookup_chain_s"]),
                "project_s": float(kv["project_s"]), "agg_s": float(kv["agg_s"]),
                "direct_proj": dp, "deferred_proj": fp, "rho": (dp / fp) if fp > 0 else 1.0,
                "digest": kv["digest"],
            })
    assert ver is not None and rows, txt[-1500:]
    by_arm = {}
    for r in rows:
        by_arm.setdefault(r["arm"], []).append(r)
    summ = {}
    for arm, rs in sorted(by_arm.items()):
        summ[arm] = {
            "median_s": st.median(x["total_s"] for x in rs),
            "min_s": min(x["total_s"] for x in rs), "max_s": max(x["total_s"] for x in rs),
            "median_lookup_chain_s": st.median(x["lookup_chain_s"] for x in rs),
            "median_project_s": st.median(x["project_s"] for x in rs),
            "median_agg_s": st.median(x["agg_s"] for x in rs),
            "direct_proj": rs[0]["direct_proj"], "deferred_proj": rs[0]["deferred_proj"],
            "rho": rs[0]["rho"], "digest": rs[0]["digest"],
        }
    return {"verified": ver, "summary": summ, "rows": rows}


def parse_kdecomp(txt: str):
    ln = [l for l in txt.splitlines() if l.startswith("K_DECOMP ")][-1]
    kv = dict(re.findall(r"(\w+)=([^\s]+)", ln))
    return {k: (int(v) if v.isdigit() else float(v)) for k, v in kv.items()}


def read_fa(p: Path):
    recs, name, seq = [], None, []
    for ln in p.read_text().splitlines():
        if ln.startswith(">"):
            if name is not None: recs.append((name, "".join(seq)))
            name, seq = ln[1:].strip().split()[0], []
        else: seq.append(ln.strip().upper())
    if name is not None: recs.append((name, "".join(seq)))
    return recs


def build_pf2(ref_fa: Path, out_dir: Path):
    shutil.rmtree(out_dir, ignore_errors=True)
    out_dir.mkdir(parents=True)
    run_cmd([PF_BIN, "index", "-r", ref_fa, "-o", out_dir, "-k", "15", "-p", "4",
             "--noClip", "--keepDuplicates", "--keepFixedFasta"])


def run_part_a_agg_fairness():
    print("\n================ PART A: RADIX vs. OPEN-ADDRESSING HASH AGGREGATOR (BARE-METAL POSTMAN) ================", flush=True)
    out = {}

    # 1. HLA 3.66
    w = WORK / "hla_agg"
    shutil.rmtree(w, ignore_errors=True)
    w.mkdir(parents=True)
    hla_ref = UNIFIED / "HLA_inputs/ref.fa"
    run_cmd([BUILD_PANEL, hla_ref, "-23", "-23", w / "clmt.idx", "clmt"])
    run_cmd([BUILD_PANEL, hla_ref, "0", "0", w / "cdc.idx", "cdc"])
    run_cmd([BUILD_PANEL, hla_ref, "47", "47", w / "reg47.idx", "reg47"])
    build_pf2(hla_ref, w / "pf2_dense")

    fqs_na = [REP_DIR / "NA12812/1.fq", REP_DIR / "NA12812/2.fq"]
    fqs_all = [REP_DIR / f"{d}/{i}.fq" for d in ("NA12812", "HG00096", "NA06984") for i in (1, 2)]
    hla_res = {}
    for wname, step, maxr, reps, fqs in [
        ("HLA_step1_2k", "1", "2000", "3", fqs_na),
        ("HLA_minw4_15k", "-4", "0", "3", fqs_all),
        ("HLA_step5_15k", "5", "0", "3", fqs_all),
    ]:
        r_rad = parse_chain(run_cmd([CHAIN_DEC, w / "cdc.idx", w / "reg47.idx", w / "reg47.idx", w / "reg47.idx",
                                     w / "pf2_dense", step, maxr, reps, "--clmt", w / "clmt.idx", "--core-only", *fqs]))
        r_hsh = parse_chain(run_cmd([CHAIN_DEC, w / "cdc.idx", w / "reg47.idx", w / "reg47.idx", w / "reg47.idx",
                                     w / "pf2_dense", step, maxr, reps, "--clmt", w / "clmt.idx", "--core-only", "--hash-agg", *fqs]))
        # Assert bit-for-bit identical digest between radix and hash!
        assert r_rad["summary"]["CLMT_tile_chain"]["digest"] == r_hsh["summary"]["CLMT_tile_chain"]["digest"]
        assert r_rad["summary"]["PF2_unitig_chain"]["digest"] == r_hsh["summary"]["PF2_unitig_chain"]["digest"]
        best_clmt = min(r_rad["summary"]["CLMT_tile_chain"]["median_s"], r_hsh["summary"]["CLMT_tile_chain"]["median_s"])
        best_pf2 = min(r_rad["summary"]["PF2_unitig_chain"]["median_s"], r_hsh["summary"]["PF2_unitig_chain"]["median_s"])
        best_r47 = min(r_rad["summary"]["REG47_tile_chain"]["median_s"], r_hsh["summary"]["REG47_tile_chain"]["median_s"])
        print(f"  [{wname}] CLMT(rad={r_rad['summary']['CLMT_tile_chain']['median_s']:.3f}s, hsh={r_hsh['summary']['CLMT_tile_chain']['median_s']:.3f}s) | "
              f"PF2(rad={r_rad['summary']['PF2_unitig_chain']['median_s']:.3f}s, hsh={r_hsh['summary']['PF2_unitig_chain']['median_s']:.3f}s) | "
              f"BEST-PER-ARM: CLMT vs PF2={best_pf2/best_clmt:.2f}x, vs REG47={best_r47/best_clmt:.2f}x", flush=True)
        hla_res[wname] = {"radix": r_rad, "hash": r_hsh, "best_clmt_s": best_clmt, "best_pf2_s": best_pf2, "best_reg47_s": best_r47}
    out["hla"] = hla_res
    shutil.rmtree(w, ignore_errors=True)

    # 2. 10 HPRC chr19 panels (step=1, radix vs hash)
    freeze = json.loads((TABLE6 / "frozen.json").read_text())
    chr19_agg = []
    tot_c_rad = tot_c_hsh = tot_p_rad = tot_p_hsh = 0.0
    for item in freeze["rows"]:
        loc, donor = item["locus"], item["donor"]
        wl = WORK / loc
        shutil.rmtree(wl, ignore_errors=True)
        wl.mkdir(parents=True)
        recs = load_chr19_records(loc, donor)
        ref_fa = wl / "ref.fa"
        ref_fa.write_text("".join(f">{n}\n{s}\n" for n, s in recs))
        fq_gz = TABLE6 / "fresh_represented_chr19" / donor / f"{loc}.fq.gz"
        fq_p = wl / "reads.fq"
        with gzip.open(fq_gz, "rt") as inp, fq_p.open("w") as ofq:
            for _ in range(2000):
                h1 = inp.readline()
                if not h1: break
                ofq.write(h1 + inp.readline() + inp.readline() + inp.readline())
        run_cmd([BUILD_PANEL, ref_fa, "-23", "-23", wl / "clmt.idx", "clmt"])
        run_cmd([BUILD_PANEL, ref_fa, "0", "0", wl / "cdc.idx", "cdc"])
        run_cmd([BUILD_PANEL, ref_fa, "47", "47", wl / "reg47.idx", "reg47"])
        build_pf2(ref_fa, wl / "pf2_dense")
        rr = parse_chain(run_cmd([CHAIN_DEC, wl / "cdc.idx", wl / "reg47.idx", wl / "reg47.idx", wl / "reg47.idx",
                                  wl / "pf2_dense", "1", "2000", "3", "--clmt", wl / "clmt.idx", "--core-only", fq_p]))
        rh = parse_chain(run_cmd([CHAIN_DEC, wl / "cdc.idx", wl / "reg47.idx", wl / "reg47.idx", wl / "reg47.idx",
                                  wl / "pf2_dense", "1", "2000", "3", "--clmt", wl / "clmt.idx", "--core-only", "--hash-agg", fq_p]))
        assert rr["summary"]["CLMT_tile_chain"]["digest"] == rh["summary"]["CLMT_tile_chain"]["digest"]
        tot_c_rad += rr["summary"]["CLMT_tile_chain"]["median_s"]
        tot_c_hsh += rh["summary"]["CLMT_tile_chain"]["median_s"]
        tot_p_rad += rr["summary"]["PF2_unitig_chain"]["median_s"]
        tot_p_hsh += rh["summary"]["PF2_unitig_chain"]["median_s"]
        chr19_agg.append({"locus": loc, "radix": rr["summary"], "hash": rh["summary"]})
        shutil.rmtree(wl, ignore_errors=True)
    print(f"  [chr19 10-locus step=1 TOTAL] CLMT(rad={tot_c_rad:.3f}s, hsh={tot_c_hsh:.3f}s) | "
          f"PF2(rad={tot_p_rad:.3f}s, hsh={tot_p_hsh:.3f}s) | BEST-PER-ARM={min(tot_p_rad,tot_p_hsh)/min(tot_c_rad,tot_c_hsh):.2f}x", flush=True)
    out["chr19_step1"] = chr19_agg

    # 3. 5 Mbp MHC N=50 (radix vs hash!)
    wm = WORK / "mhc_n50_agg"
    shutil.rmtree(wm, ignore_errors=True)
    wm.mkdir(parents=True)
    panel = read_fa(DATA_MHC / "mhc_panel.fa")
    holdout = read_fa(DATA_MHC / "mhc_holdout.fa")
    rng_ord = random.Random(20261214)
    order = list(range(len(panel))); rng_ord.shuffle(order)
    sub50 = [panel[i] for i in order[:50]]
    ref50 = wm / "ref.fa"
    ref50.write_text("".join(f">{n}\n{s}\n" for n, s in sub50))
    rng_q = random.Random(20261214)
    for _ in range(50000):
        _, seq = holdout[rng_q.randrange(len(holdout))]; rng_q.randrange(0, len(seq) - 15)
    sub_map = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
    fq50 = wm / "reads.fq"
    with fq50.open("w") as fq:
        for ri in range(2000):
            _, seq = holdout[ri % len(holdout)]
            pos = rng_q.randrange(0, len(seq) - 150)
            rd = list(seq[pos:pos + 150])
            for bi in range(150):
                if rng_q.random() < 0.001: rd[bi] = sub_map[rd[bi]][rng_q.randrange(3)]
            s_rd = "".join(rd)
            if ri % 2 == 1: s_rd = s_rd.translate(str.maketrans("ACGT", "TGCA"))[::-1]
            fq.write(f"@mhc_r{ri}\n{s_rd}\n+\n{'I'*150}\n")
    run_cmd([BUILD_PANEL, ref50, "-23", "-23", wm / "clmt.idx", "clmt"])
    run_cmd([BUILD_PANEL, ref50, "0", "0", wm / "cdc.idx", "cdc"])
    build_pf2(ref50, wm / "pf2_dense")
    mhc_res = {}
    for wname, step in [("MHC_N50_step1", "1"), ("MHC_N50_minw4", "-4")]:
        rr = parse_chain(run_cmd([CHAIN_DEC, wm / "cdc.idx", wm / "cdc.idx", wm / "cdc.idx", wm / "cdc.idx",
                                  wm / "pf2_dense", step, "2000", "3", "--clmt", wm / "clmt.idx", "--core-only", fq50]))
        rh = parse_chain(run_cmd([CHAIN_DEC, wm / "cdc.idx", wm / "cdc.idx", wm / "cdc.idx", wm / "cdc.idx",
                                  wm / "pf2_dense", step, "2000", "3", "--clmt", wm / "clmt.idx", "--core-only", "--hash-agg", fq50]))
        assert rr["summary"]["CLMT_tile_chain"]["digest"] == rh["summary"]["CLMT_tile_chain"]["digest"]
        bc = min(rr["summary"]["CLMT_tile_chain"]["median_s"], rh["summary"]["CLMT_tile_chain"]["median_s"])
        bp = min(rr["summary"]["PF2_unitig_chain"]["median_s"], rh["summary"]["PF2_unitig_chain"]["median_s"])
        print(f"  [{wname}] CLMT(rad={rr['summary']['CLMT_tile_chain']['median_s']:.3f}s, hsh={rh['summary']['CLMT_tile_chain']['median_s']:.3f}s) | "
              f"PF2(rad={rr['summary']['PF2_unitig_chain']['median_s']:.3f}s, hsh={rh['summary']['PF2_unitig_chain']['median_s']:.3f}s) | "
              f"BEST-PER-ARM: CLMT vs PF2={bp/bc:.2f}x", flush=True)
        mhc_res[wname] = {"radix": rr["summary"], "hash": rh["summary"], "best_clmt_s": bc, "best_pf2_s": bp}
    out["mhc_n50"] = mhc_res
    shutil.rmtree(wm, ignore_errors=True)
    return out


def run_part_b_k_decomp():
    print("\n================ PART B: k in {15, 21, 31} SINGLE-HAPLOTYPE vs. POOLED DECOMPOSITION ================", flush=True)
    out = {"hla": [], "chr19": [], "mhc": []}
    # 1. HLA 3.66
    hla_ref = UNIFIED / "HLA_inputs/ref.fa"
    fqs_na = [REP_DIR / "NA12812/1.fq", REP_DIR / "NA12812/2.fq"]
    for k in (15, 21, 31):
        d = parse_kdecomp(run_cmd([K_DECOMP, hla_ref, str(k), "2000", *fqs_na]))
        out["hla"].append(d)
        print(f"  [HLA k={k}] pooled_u={d['pooled_u_occs']:,} solo_share={d['solo_share']*100:.1f}% clmt={d['clmt_origins']:,} "
              f"occ_ratio={d['occ_ratio']:.2f}x u_rho={d['u_rho']:.2f}x t_rho={d['t_rho']:.2f}x work_ratio={d['work_ratio']:.2f}x", flush=True)

    # 2. 10 chr19 panels pooled
    freeze = json.loads((TABLE6 / "frozen.json").read_text())
    wc = WORK / "chr19_kd"
    shutil.rmtree(wc, ignore_errors=True)
    wc.mkdir(parents=True)
    for k in (15, 21, 31):
        pu = su = co = ud = uf = td = tf = 0
        for item in freeze["rows"]:
            loc, donor = item["locus"], item["donor"]
            recs = load_chr19_records(loc, donor)
            rf = wc / f"{loc}.fa"
            fq = wc / f"{loc}.fq"
            if not rf.exists():
                rf.write_text("".join(f">{n}\n{s}\n" for n, s in recs))
                with gzip.open(TABLE6 / "fresh_represented_chr19" / donor / f"{loc}.fq.gz", "rt") as inp, fq.open("w") as ofq:
                    for _ in range(2000):
                        h1 = inp.readline()
                        if not h1: break
                        ofq.write(h1 + inp.readline() + inp.readline() + inp.readline())
            d = parse_kdecomp(run_cmd([K_DECOMP, rf, str(k), "2000", fq]))
            pu += d["pooled_u_occs"]; su += d["solo_u_occs_est"]; co += d["clmt_origins"]
            ud += d["u_dir"]; uf += d["u_def"]; td += d["t_dir"]; tf += d["t_def"]
        row = {
            "k": k, "pooled_u_occs": pu, "solo_u_occs_est": su, "solo_share": su / pu,
            "clmt_origins": co, "occ_ratio": pu / co,
            "u_rho": ud / uf, "t_rho": td / tf, "work_ratio": uf / tf,
        }
        out["chr19"].append(row)
        print(f"  [chr19-10 k={k}] pooled_u={pu:,} solo_share={row['solo_share']*100:.1f}% clmt={co:,} "
              f"occ_ratio={row['occ_ratio']:.2f}x u_rho={row['u_rho']:.2f}x t_rho={row['t_rho']:.2f}x work_ratio={row['work_ratio']:.2f}x", flush=True)
    shutil.rmtree(wc, ignore_errors=True)

    # 3. 5 Mbp MHC (N=10, 50, 100)
    wm = WORK / "mhc_kd"
    shutil.rmtree(wm, ignore_errors=True)
    wm.mkdir(parents=True)
    panel = read_fa(DATA_MHC / "mhc_panel.fa")
    holdout = read_fa(DATA_MHC / "mhc_holdout.fa")
    rng_ord = random.Random(20261214)
    order = list(range(len(panel))); rng_ord.shuffle(order)
    rng_q = random.Random(20261214)
    for _ in range(50000):
        _, seq = holdout[rng_q.randrange(len(holdout))]; rng_q.randrange(0, len(seq) - 15)
    sub_map = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
    fqm = wm / "reads.fq"
    with fqm.open("w") as fq:
        for ri in range(2000):
            _, seq = holdout[ri % len(holdout)]
            pos = rng_q.randrange(0, len(seq) - 150)
            rd = list(seq[pos:pos + 150])
            for bi in range(150):
                if rng_q.random() < 0.001: rd[bi] = sub_map[rd[bi]][rng_q.randrange(3)]
            s_rd = "".join(rd)
            if ri % 2 == 1: s_rd = s_rd.translate(str.maketrans("ACGT", "TGCA"))[::-1]
            fq.write(f"@mhc_r{ri}\n{s_rd}\n+\n{'I'*150}\n")
    for N in (10, 50, 100):
        rf = wm / f"mhc_N{N}.fa"
        rf.write_text("".join(f">{panel[i][0]}\n{panel[i][1]}\n" for i in order[:N]))
        for k in (15, 21, 31):
            d = parse_kdecomp(run_cmd([K_DECOMP, rf, str(k), "2000", fqm]))
            d["N"] = N
            out["mhc"].append(d)
            print(f"  [MHC N={N:3d} k={k}] pooled_u={d['pooled_u_occs']:,} solo_share={d['solo_share']*100:.1f}% clmt={d['clmt_origins']:,} "
                  f"occ_ratio={d['occ_ratio']:.2f}x u_rho={d['u_rho']:.2f}x t_rho={d['t_rho']:.2f}x work_ratio={d['work_ratio']:.2f}x", flush=True)
    shutil.rmtree(wm, ignore_errors=True)
    return out


def main():
    t0 = time.time()
    WORK.mkdir(parents=True, exist_ok=True)
    RES.mkdir(parents=True, exist_ok=True)
    p = RES / "job3b_agg_and_k_results.json"
    if "--only-part-b" in sys.argv and p.exists():
        out = json.loads(p.read_text())
        out["part_b_k_decomp"] = run_part_b_k_decomp()
        p.write_text(json.dumps(out, indent=2))
        shutil.rmtree(WORK, ignore_errors=True)
        print(f"\nUPDATED Part B in {time.time()-t0:.1f}s -> {p}", flush=True)
        return
    out = {
        "part_a_agg_fairness": run_part_a_agg_fairness(),
        "part_b_k_decomp": run_part_b_k_decomp(),
        "elapsed_s": time.time() - t0,
    }
    p.write_text(json.dumps(out, indent=2))
    shutil.rmtree(WORK, ignore_errors=True)
    print(f"\nDONE Job 3B in {out['elapsed_s']:.1f}s -> {p}", flush=True)


if __name__ == "__main__":
    main()
