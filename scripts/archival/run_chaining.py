#!/usr/bin/env python3
"""Suite 2 V2 (Bulletproof): Length-matched REG47/REG48 + Rotated (5 reps) + Direct Per-Read Elementwise Verification
+ Zero-Copy PF2 dense_project_votes on bare-metal Postman (HLA 3.66 + all 10 HPRC v2.1 chr19 panels)."""
from pathlib import Path
import gzip, json, os, platform, re, shutil, statistics as st, subprocess as sp, sys

ROOT = Path(__file__).resolve().parent.parent
UNIFIED = Path(os.environ.get("TESSLOCATE_WORK_DIR", ROOT / "build"))
TABLE6 = Path(os.environ.get("TESSLOCATE_TABLE6_DIR", ROOT / "data/table6"))
REP_DIR = Path(os.environ.get("TESSLOCATE_READS_DIR", ROOT / "data/reads"))
if (TABLE6 / "phase_all_chr19").exists():
    sys.path.insert(0, str(TABLE6 / "phase_all_chr19"))
    from freeze import records
else:
    def records(path):
        recs, name, seq = [], None, []
        for ln in Path(path).read_text().splitlines():
            if ln.startswith(">"):
                if name is not None: recs.append((name, "".join(seq)))
                name, seq = ln[1:].strip().split()[0], []
            else:
                seq.append(ln.strip())
        if name is not None: recs.append((name, "".join(seq)))
        return recs

ENV = dict(os.environ, LC_ALL="C", OMP_NUM_THREADS="1", RAYON_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")


def run_cmd(cmd, cwd=None):
    r = sp.run(list(map(str, cmd)), cwd=cwd, env=ENV, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError((list(map(str, cmd)), r.returncode, r.stdout[-2000:], r.stderr[-4000:]))
    return r.stdout


def parse_v2_out(txt: str):
    verified = None
    rows = []
    for ln in txt.splitlines():
        if ln.startswith("ELEMENTWISE_VERIFIED "):
            kv = dict(re.findall(r"(\w+)=([^\s]+)", ln))
            verified = {k: int(v) for k, v in kv.items()}
        elif ln.startswith("ROW "):
            kv = dict(re.findall(r"(\w+)=([^\s]+)", ln))
            row = {}
            for k, v in kv.items():
                if k == "arm":
                    row[k] = v
                elif k in ("time", "lookup_chain_s", "project_s", "agg_s"):
                    row[k] = float(v)
                else:
                    row[k] = int(v)
            rows.append(row)
    assert verified is not None and rows, txt[-1000:]
    by_arm = {}
    for arm in sorted({r["arm"] for r in rows}):
        ar = [r for r in rows if r["arm"] == arm]
        ts = [r["time"] for r in ar]
        by_arm[arm] = {
            "reps": len(ar),
            "median_s": st.median(ts),
            "min_s": min(ts),
            "max_s": max(ts),
            "median_lookup_chain_s": st.median(r["lookup_chain_s"] for r in ar),
            "median_project_s": st.median(r["project_s"] for r in ar),
            "median_agg_s": st.median(r["agg_s"] for r in ar),
            "seeds": ar[0]["seeds"],
            "tile_hits": ar[0]["tile_hits"],
            "unique_chains": ar[0]["unique_chains"],
            "direct_proj": ar[0]["direct_proj"],
            "deferred_proj": ar[0]["deferred_proj"],
            "weighted_proj_ratio": (ar[0]["direct_proj"] / ar[0]["deferred_proj"]) if ar[0]["deferred_proj"] else 1.0,
            "unweighted_seeds_per_chain": (ar[0]["tile_hits"] / ar[0]["unique_chains"]) if ar[0]["unique_chains"] else 1.0,
            "digest": ar[0]["digest"],
        }
    return {"verified": verified, "summary": by_arm, "rows": rows}


def main():
    out_dir = ROOT / "results_v2"
    out_dir.mkdir(exist_ok=True)
    work = ROOT / "work_v2"
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(exist_ok=True)
    lib = UNIFIED / "bin/libpufferfish.a"
    inc_dir = UNIFIED

    flags = ["-std=c++20", "-O3", "-DNDEBUG", "-march=native", f"-I{inc_dir}"]
    for tag, defs in [("packed", ["-DADDRESSES=0", "-DORIGINS=0"]), ("decoded", ["-DADDRESSES=1", "-DORIGINS=1"])]:
        run_cmd(["g++", *flags, *defs, ROOT / "exp3_chaining_v2.cpp", lib, "-ldl", "-lpthread", "-o", work / f"exp3_v2_{tag}"])
    print("[COMPILED] exp3_v2_packed & exp3_v2_decoded (zero-copy PF2 + REG47/48 + per-read verification).", flush=True)

    # 1. HLA 3.66 panel
    hla_w = work / "HLA"
    hla_w.mkdir(exist_ok=True)
    ref_fa = UNIFIED / "HLA_inputs/ref.fa"
    idx_bytes = {}
    for nm, w in [("cdc", "0"), ("reg20", "20"), ("reg47", "47"), ("reg48", "48")]:
        run_cmd([UNIFIED / "build/build_panel", ref_fa, w, w, hla_w / f"{nm}.idx", "HLA"])
        idx_bytes[nm] = (hla_w / f"{nm}.idx").stat().st_size
    run_cmd([UNIFIED / "bin/pufferfish", "index", "-r", ref_fa, "-o", hla_w / "pf2_dense", "-k", "15", "-p", "1", "--noClip", "--keepDuplicates", "--keepFixedFasta"])
    print("[BUILT] HLA indexes:", idx_bytes, flush=True)

    hla_fqs_all = [REP_DIR / d / m for d in ["NA12812", "HG00096", "NA06984"] for m in ["1.fq", "2.fq"]]
    hla_res = {"index_bytes": idx_bytes, "workloads": {}}
    # 5 rotated reps on HLA decoded & packed (step=1 on 2k NA12812 reads; min_w4 & step=5 on 5000 reads or full 15,108 reads:
    # 5 reps * 15,108 on minw4 would take ~5*100s=8m; let's do 3 reps on full 15,108 minw4 & step5, and 5 reps on step1 2k & all 10 chr19!)
    for tag, exe in [("decoded", work / "exp3_v2_decoded"), ("packed", work / "exp3_v2_packed")]:
        for wname, stp, maxr, reps, fqs in [
            ("step1_2k", "1", "2000", "5", [REP_DIR / "NA12812/1.fq", REP_DIR / "NA12812/2.fq"]),
            ("minw4_15k", "-4", "0", "3", hla_fqs_all),
            ("step5_15k", "5", "0", "3", hla_fqs_all),
        ]:
            key = f"HLA_{wname}_{tag}"
            txt = run_cmd(["taskset", "-c", "0", exe, hla_w / "cdc.idx", hla_w / "reg20.idx", hla_w / "reg47.idx", hla_w / "reg48.idx", hla_w / "pf2_dense", stp, maxr, reps, *fqs])
            parsed = parse_v2_out(txt)
            hla_res["workloads"][key] = parsed
            s = parsed["summary"]
            print(
                f"[{key}] CDC={s['CDC_tile_chain']['median_s']:.3f}s REG47={s['REG47_tile_chain']['median_s']:.3f}s "
                f"REG48={s['REG48_tile_chain']['median_s']:.3f}s REG20={s['REG20_tile_chain']['median_s']:.3f}s "
                f"PF2_u={s['PF2_unitig_chain']['median_s']:.3f}s (rho_CDC={s['CDC_tile_chain']['weighted_proj_ratio']:.2f}x vs rho_PF2={s['PF2_unitig_chain']['weighted_proj_ratio']:.2f}x)",
                flush=True,
            )

    # 2. All 10 HPRC v2.1 chr19 panels (5 rotated reps each, decoded)
    frozen_chr19 = json.loads((TABLE6 / "frozen.json").read_text())
    chr19_res = []
    for row in frozen_chr19["rows"]:
        locus, donor = row["locus"], row["donor"]
        cw = work / locus
        cw.mkdir(exist_ok=True)
        seqs = records(locus, donor)
        (cw / "ref.fa").write_text("".join(f">{n}\n{s}\n" for n, s in seqs))
        fq_gz = TABLE6 / "fresh_represented_chr19" / donor / f"{locus}.fq.gz"
        with gzip.open(fq_gz, "rt") as g, (cw / "reads.fq").open("w") as w:
            for i, ln in enumerate(g):
                w.write(ln)
                if i + 1 >= 4 * 2000:
                    break
        c_bytes = {}
        for nm, width in [("cdc", "0"), ("reg20", "20"), ("reg47", "47"), ("reg48", "48")]:
            run_cmd([UNIFIED / "build/build_panel", cw / "ref.fa", width, width, cw / f"{nm}.idx", locus])
            c_bytes[nm] = (cw / f"{nm}.idx").stat().st_size
        run_cmd([UNIFIED / "bin/pufferfish", "index", "-r", cw / "ref.fa", "-o", cw / "pf2_dense", "-k", "15", "-p", "1", "--noClip", "--keepDuplicates", "--keepFixedFasta"])
        p_out = {"locus": locus, "donor": donor, "prior": row["prior"], "index_bytes": c_bytes}
        for label, stp in [("step1", "1"), ("minw4", "-4"), ("step5", "5")]:
            txt = run_cmd(["taskset", "-c", "0", work / "exp3_v2_decoded", cw / "cdc.idx", cw / "reg20.idx", cw / "reg47.idx", cw / "reg48.idx", cw / "pf2_dense", stp, "2000", "5", cw / "reads.fq"])
            p_out[label] = parse_v2_out(txt)
        chr19_res.append(p_out)
        s1 = p_out["step1"]["summary"]
        print(
            f"[chr19 {locus} step=1] CDC={s1['CDC_tile_chain']['median_s']:.4f}s REG47={s1['REG47_tile_chain']['median_s']:.4f}s "
            f"REG48={s1['REG48_tile_chain']['median_s']:.4f}s REG20={s1['REG20_tile_chain']['median_s']:.4f}s "
            f"PF2_u={s1['PF2_unitig_chain']['median_s']:.4f}s",
            flush=True,
        )
        shutil.rmtree(cw)

    shutil.rmtree(hla_w)
    (out_dir / "chaining_v2.json").write_text(json.dumps({"hla": hla_res, "chr19": chr19_res}, indent=2))
    (out_dir / "environment.json").write_text(json.dumps({
        "host": platform.uname()._asdict(),
        "compiler": sp.check_output(["g++", "--version"], text=True).splitlines()[0],
    }, indent=2))
    print("SUITE 2 V2 COMPLETED SUCCESSFULLY.", flush=True)


if __name__ == "__main__":
    main()
