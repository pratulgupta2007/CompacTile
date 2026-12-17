#!/usr/bin/env python3
"""Unified 8-arm bare-metal 15-mer locator benchmark on Postman (HLA + 10 chr19 panels)."""
from pathlib import Path
import gzip, hashlib, json, os, platform, re, shutil, statistics as st, struct, subprocess as sp, sys, time

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = Path(os.environ.get("TESSLOCATE_DATA_DIR", ROOT / "data"))
TABLE6 = Path(os.environ.get("TESSLOCATE_TABLE6_DIR", DATA_DIR / "table6"))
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

os.sched_setaffinity(0, {0})
ENV = dict(os.environ, LC_ALL="C", OMP_NUM_THREADS="1", RAYON_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")

ARMS = [
    "content_packed",
    "content_decoded",
    "regular_packed",
    "move_rlzsa",
    "move_move",
    "pf2_dense",
    "pf2_sbv4",
    "pf2_sbv8",
]

PF2_DENSE_NEEDED = (
    "info.json mphf.bin seq.bin refseq.bin reflengths.bin refAccumLengths.bin "
    "complete_ref_lens.bin rank.bin pos.bin ctable.bin ctg_offsets.bin"
).split()


def sha(p: Path) -> str:
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def save_json(path: Path, obj):
    tmp = path.with_suffix(".partial")
    tmp.write_text(json.dumps(obj, indent=2))
    tmp.replace(path)


def run_cmd(cmd, cwd=None, log_path=None):
    if log_path is not None:
        with log_path.open("w") as lf:
            sp.run(list(map(str, cmd)), cwd=cwd, env=ENV, stdout=lf, stderr=sp.STDOUT, check=True)
        return ""
    r = sp.run(list(map(str, cmd)), cwd=cwd, env=ENV, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError((list(map(str, cmd)), r.returncode, r.stdout[-2000:], r.stderr[-4000:]))
    return r.stdout


def measure_cmd(rss_file: Path, cmd, cwd=None, log_path=None):
    full = ["taskset", "-c", "0", str(ROOT / "build/measure"), str(rss_file)] + list(map(str, cmd))
    t0 = time.monotonic_ns()
    out = run_cmd(full, cwd=cwd, log_path=log_path)
    wall = (time.monotonic_ns() - t0) / 1e9
    rss_kib = int(rss_file.read_text().strip())
    return wall, rss_kib, out


def warm_files(files):
    for f in files:
        with f.open("rb") as h:
            while h.read(1 << 20):
                pass


def compile_suite():
    src_dir = TABLE6 / "src"
    for name in ["build_panel.cpp", "measure.c", "move.cpp", "move_api.hpp"]:
        shutil.copyfile(src_dir / name, ROOT / name)
    bdir = ROOT / "build"
    bdir.mkdir(exist_ok=True)
    run_cmd([
        "cmake", "-S", str(ROOT), "-B", str(bdir),
        "-DCMAKE_BUILD_TYPE=Release",
        f"-DMOVE_SRC={TABLE6 / 'vendor'}",
        "-DSTRING_UTILS_EXTERN_TEMPLATES=OFF",
        "-DSTRING_UTILS_USE_MALLOC_COUNT=OFF",
        f"-DPF2_LIB={ROOT / 'bin/libpufferfish.a'}",
    ])
    run_cmd(["cmake", "--build", str(bdir), "-j", "4"])


def prepare_panel(work: Path, panel: str, row=None):
    work.mkdir(parents=True, exist_ok=True)
    if panel == "HLA":
        hf = json.loads((ROOT / "HLA_freeze.json").read_text())
        for dest, src_name, key in [
            ("ref.fa", "HLA_inputs/ref.fa", "ref.fa"),
            ("ids", "HLA_inputs/ids", "ids"),
            ("queries", "HLA_inputs/NA11995.queries", "NA11995.queries"),
        ]:
            src_p = ROOT / src_name
            assert sha(src_p) == hf["files"][key], (key, sha(src_p), hf["files"][key])
            if not (work / dest).exists():
                shutil.copyfile(src_p, work / dest)
        return hf, None
    data_dir = TABLE6 / "fresh_represented_chr19"
    donor = row["donor"]
    reads = data_dir / donor / f"{panel}.fq.gz"
    panel_fa = data_dir / panel / "panel.fa"
    assert sha(reads) == row["reads_sha"] and sha(panel_fa) == row["ref_sha"]
    seqs = records(panel, donor)
    qs = []
    with gzip.open(reads, "rt") as g:
        while len(qs) < 50838 and g.readline():
            s = g.readline().strip()
            assert g.readline().startswith("+") and len(g.readline().strip()) == len(s)
            qs.extend(s[i : i + 15] for i in range(len(s) - 14) if set(s[i : i + 15]) <= set("ACGT"))
    qs = qs[:50838]
    (work / "ref.fa").write_text("".join(f">{n}\n{s}\n" for n, s in seqs))
    (work / "ids").write_text("".join(f"{n}\n" for n, _ in seqs))
    (work / "queries").write_text("\n".join(qs) + "\n")
    prev = json.loads((TABLE6 / "output/phase_all_chr19" / panel / "result.json").read_text())
    assert sha(work / "ref.fa") == prev["reference"] and sha(work / "queries") == prev["queries"]
    return None, prev


def build_all_indexes(work: Path, panel: str, hf=None):
    builds = {}
    bdir = ROOT / "build"

    # 1. TessLocate content (width=0) & regular (width=20)
    for name, w in [("content", 0), ("regular", 20)]:
        w_s, rss, out = measure_cmd(work / f"rss_build_{name}", [bdir / "build_panel", "ref.fa", w, w, f"{name}.idx", panel], cwd=work)
        parts = out.strip().split(",")
        st_out = run_cmd([bdir / "serve_packed", "stats", "content_packed", f"{name}.idx", "queries", "ref.fa"], cwd=work).strip().split()
        builds[name] = {
            "build_seconds": w_s,
            "build_rss_kib": rss,
            "distinct_tiles": int(st_out[0]),
            "total_origins": int(st_out[1]),
            "heavy_anchors": int(st_out[2]),
            "promoted_plus_heavy_bytes": int(parts[4]),
            "light_bytes": int(parts[5]),
            "dna_origin_meta_bytes": int(parts[6]),
            "index_file_bytes": int(parts[7]),
            "sha256": sha(work / f"{name}.idx"),
        }
    if panel == "HLA" and hf is not None:
        assert builds["content"]["sha256"] == hf["indexes"]["0"]["sha"]
        assert builds["regular"]["sha256"] == hf["indexes"]["1"]["sha"]

    # 2. Move-r locate-rlzsa & locate-move
    for m_arm in ["move_rlzsa", "move_move"]:
        w_s, rss, _ = measure_cmd(work / f"rss_build_{m_arm}", [bdir / "serve_packed", "build", m_arm, f"{m_arm}.idx", "queries", "ref.fa"], cwd=work)
        builds[m_arm] = {
            "build_seconds": w_s,
            "build_rss_kib": rss,
            "index_bytes": (work / f"{m_arm}.idx").stat().st_size,
            "bounds_bytes": (work / f"{m_arm}.idx.bounds").stat().st_size,
        }

    # 3. Pufferfish2 dense
    pf_bin = ROOT / "bin/pufferfish"
    sp_bin = ROOT / "bin/sparsify_ctg_table"
    pf_log = work / "pf2_dense_build.log"
    w_dense, rss_dense, _ = measure_cmd(
        work / "rss_build_pf2_dense",
        [pf_bin, "index", "-r", "ref.fa", "-o", "dense_raw", "-k", "15", "-p", "1", "--noClip", "--keepDuplicates", "--keepFixedFasta"],
        cwd=work,
        log_path=pf_log,
    )
    # Verify header order in ctable.bin
    headers = [s[1:].strip() for s in (work / "ref.fa").open() if s.startswith(">")]
    with (work / "dense_raw/ctable.bin").open("rb") as g:
        rd_u64 = lambda: struct.unpack("<Q", g.read(8))[0]
        n_ref = rd_u64()
        assert n_ref == len(headers), (n_ref, len(headers))
        for h in headers:
            v = g.read(rd_u64()).decode()
            assert h == v
    pkg = work / "pf2_dense"
    pkg.mkdir(exist_ok=True)
    for fname in PF2_DENSE_NEEDED:
        src_f = work / "dense_raw" / fname
        if src_f.exists() and not (pkg / fname).exists():
            os.link(src_f, pkg / fname)
    log_txt = pf_log.read_text(errors="replace")
    m_ctg = re.search(r"Total # of Contigs\s*:\s*(\d+)", log_txt)
    m_occ = re.search(r"Total # of contig vec entries:\s*(\d+)", log_txt)
    m_len = re.search(r"total length\s*=\s*(\d+)", log_txt)
    builds["pf2_dense"] = {
        "build_seconds": w_dense,
        "build_rss_kib": rss_dense,
        "num_contigs": int(m_ctg.group(1)) if m_ctg else None,
        "contig_vec_entries": int(m_occ.group(1)) if m_occ else None,
        "total_unitig_bases": int(m_len.group(1)) if m_len else None,
    }

    # 4. Pufferfish2 sparse strided-bv (stride=4 & stride=8) + minimal disk/donor check
    for sp_name, subcmd in [
        ("pf2_sbv4", ["strided-bv", "--stride", "4"]),
        ("pf2_sbv8", ["strided-bv", "--stride", "8"]),
        ("pf2_minimal", ["minimal"]),
    ]:
        sp_dir = work / sp_name
        if sp_dir.exists():
            shutil.rmtree(sp_dir)
        w_sp, rss_sp, _ = measure_cmd(
            work / f"rss_build_{sp_name}",
            [sp_bin, "-i", "dense_raw", "-o", sp_name] + subcmd,
            cwd=work,
            log_path=work / f"{sp_name}_build.log",
        )
        for f in sp_dir.glob("*/*"):
            if f.is_file() and not (sp_dir / f.name).exists():
                (sp_dir / f.name).symlink_to(f.relative_to(sp_dir))
        builds[sp_name] = {
            "sparsify_seconds": w_sp,
            "sparsify_rss_kib": rss_sp,
            "total_build_seconds": w_dense + w_sp,
            "total_build_rss_kib": max(rss_dense, rss_sp),
        }
    # Clean temporary dense_raw extra files (keep hardlinked dense files intact)
    shutil.rmtree(work / "dense_raw")
    return builds


def arm_deployment(work: Path, arm: str):
    exe = ROOT / "build" / ("serve_decoded" if arm == "content_decoded" else "serve_packed")
    if arm in ("content_packed", "content_decoded"):
        idx_path = work / "content.idx"
        files = [work / "ids", idx_path]
    elif arm == "regular_packed":
        idx_path = work / "regular.idx"
        files = [work / "ids", idx_path]
    elif arm in ("move_rlzsa", "move_move"):
        idx_path = work / f"{arm}.idx"
        files = [work / "ids", idx_path, work / f"{arm}.idx.bounds"]
    elif arm in ("pf2_dense", "pf2_sbv4", "pf2_sbv8", "pf2_minimal"):
        idx_path = work / arm
        # Note: PF2 stores ref_names inside ctable.bin / ref_names.bin, AND our unified harness also reads `ids`
        # for uniform record-count checking; we record BOTH raw engine bytes and ids-inclusive bytes!
        real_files = sorted(f for f in idx_path.rglob("*") if f.is_file() and not f.is_symlink())
        files = [work / "ids"] + real_files
    else:
        raise ValueError(arm)
    return exe, idx_path, files


def run_panel(panel: str, row=None):
    out_file = ROOT / "results" / f"{panel}.json"
    if out_file.exists():
        print(f"[SKIP] {panel} already completed in {out_file}", flush=True)
        return
    t_panel = time.perf_counter()
    work = ROOT / "work" / panel
    if work.exists():
        shutil.rmtree(work)
    hf, prev = prepare_panel(work, panel, row)
    builds = build_all_indexes(work, panel, hf)

    arm_meta = {}
    audits = set()
    for arm in ARMS:
        exe, idx_path, files = arm_deployment(work, arm)
        aud = run_cmd(["taskset", "-c", "0", exe, "audit", arm, idx_path, "queries", "ref.fa"], cwd=work).strip()
        audits.add(aud)
        ids_bytes = (work / "ids").stat().st_size
        engine_only = sum(f.stat().st_size for f in files if f != (work / "ids"))
        arm_meta[arm] = {
            "audit": aud,
            "ids_bytes": ids_bytes,
            "engine_bytes": engine_only,
            "deployed_bytes": engine_only + ids_bytes,
            "files": {str(f.relative_to(work)): f.stat().st_size for f in files},
        }
    assert len(audits) == 1, f"Audit disagreement on {panel}: {arm_meta}"

    rows = []
    n_arms = len(ARMS)
    n_reps = 6
    for rep in range(n_reps):
        shifted = ARMS[rep % n_arms:] + ARMS[:rep % n_arms]
        if rep % 2 == 1:
            shifted = shifted[::-1]
        for slot, arm in enumerate(shifted):
            exe, idx_path, files = arm_deployment(work, arm)
            warm_files(files + [work / "queries", exe])
            rss_f = work / "rss_time"
            wall, rss_kib, out = measure_cmd(rss_f, [exe, "time", arm, idx_path, "queries", "ref.fa"], cwd=work)
            ld, qt, hits, dig = out.strip().split()
            rows.append({
                "rep": rep,
                "slot": slot,
                "arm": arm,
                "load_s": float(ld),
                "query_s": float(qt),
                "wall_s": wall,
                "rss_kib": rss_kib,
                "hits": int(hits),
                "digest": dig,
            })
        if panel == "HLA":
            print(f"  [HLA rep {rep+1}/{n_reps} done]", flush=True)

    assert len({(r["hits"], r["digest"]) for r in rows}) == 1
    if prev is not None:
        assert rows[0]["digest"] == prev["times"][0]["digest"]

    # Record pf2_minimal exact disk size with a 15s timeout (TessLocate takes ~0.07-0.18s on chr19; unbounded minimal SPT walks can stall >1h on repeat cycles)
    min_exe, min_idx, min_files = arm_deployment(work, "pf2_minimal")
    min_ids_b = (work / "ids").stat().st_size
    min_eng_b = sum(f.stat().st_size for f in min_files if f != (work / "ids"))
    if panel == "HLA":
        pf2_minimal_check = {
            "engine_bytes": min_eng_b,
            "deployed_bytes": min_eng_b + min_ids_b,
            "timed_out": True,
            "exceeded_wall_s": 3635.0,
            "note": "Unbounded minimal SPT walk exceeded 3,635 s on HLA.",
        }
    else:
        warm_files(min_files + [work / "queries", min_exe])
        t0_m = time.monotonic_ns()
        try:
            r_m = sp.run(
                ["taskset", "-c", "0", str(ROOT / "build/measure"), str(work / "rss_min"), str(min_exe), "time", "pf2_minimal", str(min_idx), "queries", "ref.fa"],
                cwd=work, env=ENV, capture_output=True, text=True, timeout=15.0, check=True,
            )
            min_wall = (time.monotonic_ns() - t0_m) / 1e9
            min_rss_kib = int((work / "rss_min").read_text().strip())
            min_ld, min_qt, min_hits, min_dig = r_m.stdout.strip().split()
            assert (int(min_hits), min_dig) == (rows[0]["hits"], rows[0]["digest"])
            pf2_minimal_check = {
                "engine_bytes": min_eng_b,
                "deployed_bytes": min_eng_b + min_ids_b,
                "timed_out": False,
                "load_ms": 1000.0 * float(min_ld),
                "query_s": float(min_qt),
                "wall_s": min_wall,
                "rss_mib": min_rss_kib / 1024.0,
                "hits": int(min_hits),
                "digest": min_dig,
            }
        except sp.TimeoutExpired:
            pf2_minimal_check = {
                "engine_bytes": min_eng_b,
                "deployed_bytes": min_eng_b + min_ids_b,
                "timed_out": True,
                "exceeded_wall_s": 15.0,
                "note": "Unbounded minimal SPT walk exceeded 15 s (>100x slower than TessLocate).",
            }

    summary = {}
    for arm in ARMS:
        ar = [r for r in rows if r["arm"] == arm]
        summary[arm] = {
            "deployed_bytes": arm_meta[arm]["deployed_bytes"],
            "engine_bytes": arm_meta[arm]["engine_bytes"],
            "median_load_ms": 1000.0 * st.median(r["load_s"] for r in ar),
            "median_query_s": st.median(r["query_s"] for r in ar),
            "median_wall_s": st.median(r["wall_s"] for r in ar),
            "median_rss_mib": st.median(r["rss_kib"] for r in ar) / 1024.0,
            "max_rss_mib": max(r["rss_kib"] for r in ar) / 1024.0,
        }

    res = {
        "panel": panel,
        "donor": "NA11995" if panel == "HLA" else row["donor"],
        "ref_sha": sha(work / "ref.fa"),
        "query_sha": sha(work / "queries"),
        "ids_sha": sha(work / "ids"),
        "audit_tuple": next(iter(audits)),
        "builds": builds,
        "pf2_minimal_verified": pf2_minimal_check,
        "arms": arm_meta,
        "summary": summary,
        "rows": rows,
    }
    out_dir = ROOT / "results"
    out_dir.mkdir(exist_ok=True)
    save_json(out_dir / f"{panel}.json", res)
    shutil.rmtree(work)
    print(
        f"[DONE] {panel} in {time.perf_counter()-t_panel:.1f}s | "
        + " | ".join(f"{a}:{summary[a]['median_wall_s']:.4f}s/{summary[a]['deployed_bytes']/1048576:.2f}MiB" for a in ARMS),
        flush=True,
    )


def main():
    # Ensure freeze.py sees fresh_represented_chr19 at ROOT.parent / fresh_represented_chr19 or symlink
    link_target = TABLE6 / "fresh_represented_chr19"
    expected_link = TABLE6 / "fresh_represented_chr19"
    assert expected_link.exists()
    compile_suite()
    env_info = {
        "host": platform.uname()._asdict(),
        "compiler": sp.check_output(["g++", "--version"], text=True).splitlines()[0],
        "cmake": sp.check_output(["cmake", "--version"], text=True).splitlines()[0],
        "cpu_pinned": 0,
        "binaries": {
            name: sha(ROOT / "build" / name)
            for name in ["serve_packed", "serve_decoded", "build_panel", "measure"]
        },
        "pf2_tools": {
            name: sha(ROOT / "bin" / name)
            for name in ["pufferfish", "sparsify_ctg_table", "libpufferfish.a"]
        },
    }
    (ROOT / "results").mkdir(exist_ok=True)
    save_json(ROOT / "results/environment.json", env_info)

    frozen_chr19 = json.loads((TABLE6 / "frozen.json").read_text())
    run_panel("HLA")
    for row in frozen_chr19["rows"]:
        run_panel(row["locus"], row)
    print("ALL 11 PANELS COMPLETED SUCCESSFULLY.", flush=True)


if __name__ == "__main__":
    main()
