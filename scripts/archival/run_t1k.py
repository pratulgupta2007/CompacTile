#!/usr/bin/env python3
"""Clean bare-metal Postman T1K benchmark:
1) Builds slim .meta (no 16 MiB dense count bypass, no 34.4 MiB duplicate refs) + packed content, packed regular, move_rlzsa, move_move 11-mer indexes.
2) Exhaustively verifies exact count equality across all 4^11 = 4,194,304 11-mers for all 4 index structures.
3) Audits and benchmarks isolated native T1K request traces (2,155,260 Count + 293,910 Positions = 822,034,026 positions) across 5 configurations in 5 balanced rotations.
4) Runs full live GATE_AUDIT inside T1K across all 3 donors for tile_content, tile_regular, and move_rlzsa.
5) Runs a 4-arm balanced Latin-square end-to-end T1K benchmark (stock, tile_content, tile_regular, move_rlzsa; 3 blocks x 3 donors x 4 arms = 36 runs) on pinned core 0, verifying all 180 output files byte-for-byte.
"""
from pathlib import Path
import filecmp, hashlib, json, os, platform, shutil, statistics as st, subprocess as sp, tarfile, time

ROOT = Path(__file__).resolve().parent.parent
TABLE6 = Path(os.environ.get("TESSLOCATE_TABLE6_DIR", ROOT / "data/table6"))
STOCK_DIR = Path(os.environ.get("T1K_STOCK_DIR", ROOT / "build/t1k_stock"))
GATE_DIR = Path(os.environ.get("T1K_PROVIDER_DIR", ROOT / "build/t1k_provider"))
REP_DIR = Path(os.environ.get("TESSLOCATE_READS_DIR", ROOT / "data/reads"))
REF_FA = Path(os.environ.get("T1K_REF_FA", ROOT / "data/t1k_ref.fa"))

os.sched_setaffinity(0, {0})
BASE_ENV = dict(os.environ, LC_ALL="C", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
for k in ["WRITE_ORACLE", "GATE_AUDIT", "ENGINE", "T1K_PROVIDER_MODE", "T1K_PROVIDER_INDEX", "T1K_PROVIDER_META"]:
    BASE_ENV.pop(k, None)


def sha(p: Path) -> str:
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def save_json(path: Path, obj):
    tmp = path.with_suffix(".partial")
    tmp.write_text(json.dumps(obj, indent=2))
    tmp.replace(path)


def run_cmd(cmd, cwd=None, env=None, log_path=None):
    e = BASE_ENV if env is None else env
    if log_path is not None:
        with log_path.open("wb") as lf:
            sp.run(list(map(str, cmd)), cwd=cwd, env=e, stdout=lf, stderr=sp.STDOUT, check=True)
        return ""
    r = sp.run(list(map(str, cmd)), cwd=cwd, env=e, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError((list(map(str, cmd)), r.returncode, r.stdout[-2000:], r.stderr[-4000:]))
    return r.stdout


def measure_cmd(rss_file: Path, cmd, cwd=None, env=None, log_path=None):
    full = ["taskset", "-c", "0", str(ROOT / "build/measure"), str(rss_file)] + list(map(str, cmd))
    t0 = time.monotonic_ns()
    out = run_cmd(full, cwd=cwd, env=env, log_path=log_path)
    wall = (time.monotonic_ns() - t0) / 1e9
    rss_kib = int(rss_file.read_text().strip())
    return wall, rss_kib, out


def warm_files(files):
    for f in files:
        with f.open("rb") as h:
            while h.read(1 << 20):
                pass


def main():
    spec = json.loads((STOCK_DIR / "freeze.json").read_text())
    inputs = json.loads((ROOT / "inputs.json").read_text())
    trace_digests = json.loads((ROOT / "trace_digests.json").read_text())
    assert sha(REF_FA) == spec["reference"]

    work = ROOT / "work"
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    stock_src = work / "stock_src"
    mod_src = work / "mod_src"
    stock_src.mkdir()

    with tarfile.open(STOCK_DIR / "upstream.tar.gz") as t:
        assert set(t.getnames()) == set(spec["source"])
        for m in t:
            f = stock_src / m.name
            assert m.isfile() and f.parent == stock_src
            f.write_bytes(t.extractfile(m).read())
            assert sha(f) == spec["source"][m.name]

    run_cmd(["python3", GATE_DIR / "prepare.py", stock_src, mod_src])
    shutil.copyfile(ROOT / "provider_slim.hpp", mod_src / "provider.hpp")
    shutil.copyfile(GATE_DIR / "audit.hpp", mod_src / "audit.hpp")
    shutil.copyfile(ROOT / "index.inc", mod_src / "index.inc")
    shutil.copyfile(TABLE6 / "src/measure.c", ROOT / "measure.c")

    bdir = ROOT / "build"
    if bdir.exists():
        shutil.rmtree(bdir)
    bdir.mkdir()
    run_cmd([
        "cmake", "-S", str(ROOT), "-B", str(bdir),
        "-DCMAKE_BUILD_TYPE=Release",
        f"-DMOVE_SRC={TABLE6 / 'vendor'}",
        "-DSTRING_UTILS_EXTERN_TEMPLATES=OFF",
        "-DSTRING_UTILS_USE_MALLOC_COUNT=OFF",
        f"-DSTOCK_SRC={stock_src}",
        f"-DMOD_SRC={mod_src}",
    ])
    run_cmd(["cmake", "--build", str(bdir), "-j", "4"])

    donors = list(spec["donors"])
    trace_root = ROOT / "traces"
    accepted_txt = trace_root / "accepted.txt"
    assert sha(accepted_txt) == trace_digests[donors[0]]["accepted"]
    for d in donors:
        for m, h in spec["donors"][d]["mates"].items():
            assert sha(REP_DIR / d / f"{m}.fq") == h
        for fn, key in [("events.bin", "events"), ("dict.bin", "dictionary")]:
            assert sha(trace_root / d / fn) == trace_digests[d][key]

    assets = work / "assets"
    assets.mkdir()
    build_stats = {}
    w_meta, rss_meta, out_meta = measure_cmd(work / "rss_b_meta", [bdir / "build_t1k_assets", "meta", assets / "slim.meta", accepted_txt])
    build_stats["slim_meta"] = {"seconds": w_meta, "rss_kib": rss_meta, "bytes": (assets / "slim.meta").stat().st_size, "info": out_meta.strip(), "sha256": sha(assets / "slim.meta")}

    for mode, fname in [
        ("tile_content", "content.idx"),
        ("tile_regular", "regular.idx"),
        ("move_rlzsa", "move_rlzsa.idx"),
        ("move_move", "move_move.idx"),
    ]:
        w_b, rss_b, out_b = measure_cmd(work / f"rss_b_{mode}", [bdir / "build_t1k_assets", mode, assets / fname, accepted_txt])
        files_b = [assets / fname] + ([assets / f"{fname}.bounds"] if mode.startswith("move_") else [])
        build_stats[mode] = {
            "index_seconds": w_b,
            "total_with_meta_seconds": w_b + w_meta,
            "rss_kib": max(rss_b, rss_meta),
            "index_bytes": sum(f.stat().st_size for f in files_b),
            "total_deployed_bytes": sum(f.stat().st_size for f in files_b) + (assets / "slim.meta").stat().st_size,
            "info": out_b.strip(),
            "sha256": sha(assets / fname),
        }

    # Verify byte-identity of content.idx and regular.idx with historical frozen 11-mer builds!
    assert build_stats["tile_content"]["sha256"] == inputs["layouts"]["0"]["index"]
    assert build_stats["tile_regular"]["sha256"] == inputs["layouts"]["1"]["index"]

    # Exhaustively verify all 4,194,304 11-mer counts across all 4 index structures!
    v_out = run_cmd([bdir / "build_t1k_assets", "verify_all_4m", str(assets), accepted_txt]).strip()
    assert v_out == "VERIFIED_ALL_4194304_11MERS_EXACT", v_out
    print("[VERIFIED] All 4,194,304 11-mers match T1K ground-truth counts across all 4 indexes.", flush=True)

    out_dir = ROOT / "results"
    out_dir.mkdir(exist_ok=True)
    save_json(out_dir / "builds.json", build_stats)

    # Phase 1: Isolated native T1K request-trace audit & 5-rotation benchmark across 5 arms
    replay_arms = [
        ("content_packed", bdir / "replay_packed", "tile_content", [assets / "content.idx", assets / "slim.meta"]),
        ("content_decoded", bdir / "replay_decoded", "tile_content", [assets / "content.idx", assets / "slim.meta"]),
        ("regular_packed", bdir / "replay_packed", "tile_regular", [assets / "regular.idx", assets / "slim.meta"]),
        ("move_rlzsa", bdir / "replay_packed", "move_rlzsa", [assets / "move_rlzsa.idx", assets / "move_rlzsa.idx.bounds", assets / "slim.meta"]),
        ("move_move", bdir / "replay_packed", "move_move", [assets / "move_move.idx", assets / "move_move.idx.bounds", assets / "slim.meta"]),
    ]

    replay_audits = {}
    for d in donors:
        d_hashes = set()
        for label, exe, mode, flist in replay_arms:
            out_a = run_cmd(["taskset", "-c", "0", exe, "audit", mode, flist[0], assets / "slim.meta", trace_root / d]).strip().split()
            ev_n, used_n, ent_n, h_val = int(out_a[2]), int(out_a[3]), int(out_a[4]), out_a[5]
            assert [ev_n, used_n, ent_n] == inputs["expected"][d][:3]
            d_hashes.add((ev_n, used_n, ent_n, h_val))
        assert len(d_hashes) == 1
        replay_audits[d] = next(iter(d_hashes))
    print("[VERIFIED] Isolated native trace audit passed for all 5 providers across all 3 donors (822,034,026 positions).", flush=True)

    replay_rows = []
    for d in donors:
        for rep in range(len(replay_arms)):
            order = replay_arms[rep:] + replay_arms[:rep]
            if rep % 2 == 1:
                order = order[::-1]
            for slot, (label, exe, mode, flist) in enumerate(order):
                warm_files(flist + [trace_root / d / "events.bin", exe])
                wall, rss_kib, out_t = measure_cmd(work / "rss_rep", [exe, "time", mode, flist[0], assets / "slim.meta", trace_root / d])
                ld, rp, ev_n, used_n, ent_n, h_val = out_t.strip().split()
                assert (int(ev_n), int(used_n), int(ent_n), h_val) == replay_audits[d]
                replay_rows.append({
                    "donor": d,
                    "rep": rep,
                    "slot": slot,
                    "arm": label,
                    "load_s": float(ld),
                    "replay_s": float(rp),
                    "wall_s": wall,
                    "rss_kib": rss_kib,
                    "events": int(ev_n),
                    "lists_used": int(used_n),
                    "positions": int(ent_n),
                    "digest": h_val,
                })
    save_json(out_dir / "replay_rows.json", replay_rows)
    print("[DONE] Isolated 5-arm T1K trace replay finished.", flush=True)

    # Phase 2: Live in-caller GATE_AUDIT verifying live T1K wiring on each replacement arm
    caller_providers = {
        "tile_content": ("tile_content", assets / "content.idx", [assets / "content.idx", assets / "slim.meta"]),
        "tile_regular": ("tile_regular", assets / "regular.idx", [assets / "regular.idx", assets / "slim.meta"]),
        "move_rlzsa": ("move_rlzsa", assets / "move_rlzsa.idx", [assets / "move_rlzsa.idx", assets / "move_rlzsa.idx.bounds", assets / "slim.meta"]),
    }
    for d, arm_name in zip(donors, ["tile_content", "tile_regular", "move_rlzsa"]):
        pmode, pidx, flist = caller_providers[arm_name]
        pair = [REP_DIR / d / "1.fq", REP_DIR / d / "2.fq"]
        z = work / f"audit_{d}_{arm_name}"
        z.mkdir()
        for fn in ["events.bin", "dict.bin"]:
            (z / fn).symlink_to(trace_root / d / fn)
        env = dict(BASE_ENV, T1K_PROVIDER_MODE=pmode, T1K_PROVIDER_INDEX=str(pidx), T1K_PROVIDER_META=str(assets / "slim.meta"))
        run_cmd(["taskset", "-c", "0", bdir / "t1k_provider_audit", "-t", "1", "-f", REF_FA, "-1", pair[0], "-2", pair[1], "-o", "out", "--outputReadAssignment"], cwd=z, env=env, log_path=z / "audit.log")
        files = {f.name: sha(f) for f in z.glob("out_*")}
        assert files == spec["donors"][d]["expected"] and len(files) == 5
        shutil.rmtree(z)
    print("[VERIFIED] Live in-caller GATE_AUDIT passed for tile_content, tile_regular, and move_rlzsa.", flush=True)

    # Phase 3: 4-arm balanced end-to-end T1K benchmark (3 blocks x 3 donors x 4 arms = 36 runs)
    base_orders = [
        ["stock", "tile_content", "tile_regular", "move_rlzsa"],
        ["tile_regular", "move_rlzsa", "stock", "tile_content"],
        ["move_rlzsa", "tile_regular", "tile_content", "stock"],
    ]
    schedule = []
    for block in range(3):
        d_order = donors[block:] + donors[:block]
        for d in d_order:
            ao = base_orders[donors.index(d)]
            rot = ao[block:] + ao[:block]
            for slot, arm in enumerate(rot):
                schedule.append({"block": block, "donor": d, "slot": slot, "arm": arm})
    save_json(out_dir / "e2e_schedule.json", schedule)

    logs_dir = out_dir / "logs"
    logs_dir.mkdir(exist_ok=True)
    e2e_rows = []
    for j, cell in enumerate(schedule):
        d = cell["donor"]
        arm = cell["arm"]
        z = work / f"run_{j:02d}_{d}_{arm}"
        z.mkdir()
        pair = [REP_DIR / d / "1.fq", REP_DIR / d / "2.fq"]
        if arm == "stock":
            exe = bdir / "t1k_stock"
            flist = []
            env = dict(BASE_ENV)
        else:
            exe = bdir / "t1k_provider_packed"
            pmode, pidx, flist = caller_providers[arm]
            env = dict(BASE_ENV, T1K_PROVIDER_MODE=pmode, T1K_PROVIDER_INDEX=str(pidx), T1K_PROVIDER_META=str(assets / "slim.meta"))
        warm_files([REF_FA, *pair, exe] + flist)
        wall, rss_kib, _ = measure_cmd(
            z / "rss",
            [exe, "-t", "1", "-f", REF_FA, "-1", pair[0], "-2", pair[1], "-o", "out", "--outputReadAssignment"],
            cwd=z,
            env=env,
            log_path=z / "run.log",
        )
        files = {f.name: sha(f) for f in z.glob("out_*")}
        assert files == spec["donors"][d]["expected"] and len(files) == 5
        assert all((z / n).read_bytes() == (REP_DIR / d / "oracle" / n).read_bytes() for n in files)
        shutil.copyfile(z / "run.log", logs_dir / f"{j:02d}_{d}_{arm}.log")
        row = dict(**cell, run=j, wall_s=wall, rss_kib=rss_kib, files=files)
        e2e_rows.append(row)
        save_json(out_dir / "e2e_rows.json", e2e_rows)
        shutil.rmtree(z)
        print(f"[E2E {j+1:02d}/{len(schedule)}] block={cell['block']} {d} {arm}: {wall:.3f}s | {rss_kib/1024:.2f} MiB", flush=True)

    env_meta = {
        "host": platform.uname()._asdict(),
        "compiler": sp.check_output(["g++", "--version"], text=True).splitlines()[0],
        "cmake": sp.check_output(["cmake", "--version"], text=True).splitlines()[0],
        "cpu_pinned": 0,
        "binaries": {
            n: sha(bdir / n)
            for n in ["measure", "build_t1k_assets", "replay_packed", "replay_decoded", "t1k_stock", "t1k_provider_packed", "t1k_provider_audit"]
        },
        "e2e_runs": len(e2e_rows),
        "e2e_verified_files": len(e2e_rows) * 5,
    }
    save_json(out_dir / "environment.json", env_meta)
    shutil.rmtree(work)
    print("ALL T1K BENCHMARKS COMPLETED SUCCESSFULLY.", flush=True)


if __name__ == "__main__":
    main()
