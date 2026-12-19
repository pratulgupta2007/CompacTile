"""Local k=15 Locate replay. Never writes to the historical results directory."""
import argparse
import json
import os
from pathlib import Path
import platform
import random
import re
import shlex
import subprocess
import sys
import time

import fetch_move_replay
import hla_panel as hla

ROOT = Path(__file__).resolve().parents[1]
TARGETS = ["bench_clade", "bench_v2", "bench_mover_64"]
PUBLIC = "b23b3a7cc0233856e3f5a54f7ef10eff169c2ffcf34ecb9657cd2f9795c811c0"
DONOR = "27dfbb45025c421a24577f1e7d0b84a4b77eef05a45ff0c6d93254e79609804e"


def public_queries(ref, dest):
    """Sample both orientations with replacement, then add 100 uniform probes."""
    seqs = ref.read_text().splitlines()[1::2]
    rng = random.Random(20261215)
    queries = []
    for i in range(1000):
        seq = rng.choice(seqs)
        start = rng.randrange(len(seq) - 14)
        word = seq[start:start + 15]
        if i % 2:
            word = word.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        queries.append(word)
    for _ in range(100):
        queries.append("".join(rng.choice("ACGT") for _ in range(15)))
    dest.write_bytes(("\n".join(queries) + "\n").encode())


def fields(output, prefix):
    rows = [s for s in output.splitlines() if s.startswith(prefix)]
    if len(rows) != 1:
        raise ValueError(f"Expected one {prefix} line, got {rows}")
    return dict(t.split("=", 1) for t in rows[0].split() if "=" in t)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--workdir", type=Path, required=True, help="New directory for artifacts")
    ap.add_argument("--fasta", type=Path, help="Unmodified v3.66 hla_gen.fasta")
    ap.add_argument("--queries", type=Path, help="One uppercase 15-mer per line")
    ap.add_argument("--bin-dir", type=Path, help="Reuse three CMake targets, skipping download/build")
    ap.add_argument("--reps", type=int, default=3)
    args = ap.parse_args()
    if args.reps < 1:
        ap.error("--reps must be positive")
    w = args.workdir.resolve()
    w.mkdir(parents=True, exist_ok=False)
    os.environ["OMP_NUM_THREADS"] = "1"
    rec = dict(platform=platform.platform(), python=sys.version, reps=args.reps,
               scope="Local replay only, independent of locked-clock tables", commands=[])

    def run(*cmd):
        cmd = list(map(str, cmd))
        print("+", shlex.join(cmd), flush=True)
        start = time.perf_counter()
        p = subprocess.run(cmd, cwd=w, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                           text=True, errors="replace")
        seconds = time.perf_counter() - start
        rec["commands"].append(dict(argv=cmd, wall_s=seconds))
        with (w / "run.log").open("a") as log:
            print("$", shlex.join(cmd), "\n", p.stdout, file=log)
        if p.returncode:
            raise RuntimeError(f"Exit {p.returncode}, see {w / 'run.log'}\n{p.stdout[-1200:]}")
        return p.stdout

    ref, ids, q = w / "ref.fa", w / "ids", w / "queries.txt"
    rec["records"], rec["bp"] = hla.panel(args.fasta or hla.download(w), ref, ids)
    if args.queries:
        q.write_bytes(args.queries.read_bytes())
    else:
        public_queries(ref, q)
        hla.check(q, PUBLIC)
    words = q.read_bytes().splitlines()
    if not words or any(not re.fullmatch(b"[ACGT]{15}", word) for word in words):
        ap.error("Expected nonempty uppercase DNA 15-mers")
    rec["sha256"] = {f.name: hla.sha(f) for f in (ref, ids, q)}
    donor = hla.sha(q) == DONOR
    rec["stream"] = "NA11995" if donor else ("custom" if args.queries else "public")
    rec["compiler"] = run("g++", "--version").splitlines()[0]
    b = args.bin_dir.resolve() if args.bin_dir else w / "build"
    if not args.bin_dir:
        rec["move_sources"] = json.loads(fetch_move_replay.PINS.read_text())
        rec["archives"] = fetch_move_replay.fetch(w / "move")
        run("cmake", "-S", ROOT, "-B", b, "-DCMAKE_BUILD_TYPE=Release",
            "-DSTRING_UTILS_EXTERN_TEMPLATES=OFF", f"-DMOVE_SRC={w / 'move'}")
        run("cmake", "--build", b, "--parallel", 1, "--target", *TARGETS)
    rec["prebuilt"] = bool(args.bin_dir)
    oracle = w / "oracle"
    run("g++", "-O3", "-std=c++20", "-DNDEBUG", ROOT / "src/replay_oracle.cpp", "-o", oracle)
    ct, flat, mv = (b / t for t in TARGETS)
    rec["binaries"] = {f.name: hla.sha(f) for f in (ct, flat, mv, oracle)}
    c, f, m = w / "panel.tlv4", w / "flat.idx", w / "mv.idx"
    rec["construction_wall_s"] = {}
    for arm, command in [
        ("CompacTile", (ct, "build", "clmt", c, ref, 15, 4, 23, 4096, 1)),
        ("flat", (flat, "build", "clmt", f, ref, 15, 4, 23)),
        ("Move-r", (mv, "build", m, ref)),
    ]:
        run(*command)
        rec["construction_wall_s"][arm] = rec["commands"][-1]["wall_s"]
    bounds = w / "mv.idx.bounds64"
    rec["bytes"] = {x.name: x.stat().st_size for x in (c, f, m, bounds, ids)}
    rec["deployed_bytes"] = {"CompacTile": c.stat().st_size,
                             "Move-r": m.stat().st_size + bounds.stat().st_size}
    cl = run(ct, "locate", c, f, "none", 15, args.reps, q, "none")
    ml = run(mv, "query", m, q, "none", args.reps)
    v = fields(cl, "LOCATE_VERIFY=PASS ")
    other = fields(ml, "MOVER64_LOAD ")
    if int(v["queries"]) != len(words) or any(
            v[key] != other[key] for key in ("queries", "total_hits", "hit_digest")):
        raise ValueError(f"Locate mismatch: {v} vs {other}")
    if not args.queries and (v["queries"], v["total_hits"], v["hit_digest"]) != (
            "1100", "5813260", "2a10b4071806c8cb"):
        raise ValueError("Unexpected public query results")
    if donor and (v["queries"], v["total_hits"], v["hit_digest"]) != (
            "50838", "75836770", "d89edd5add1c0ade"):
        raise ValueError("Mismatch with Table S4B")
    rec["verification"] = v
    for label, output, prefix, command in [
        ("CompacTile", cl, "LOCATE_SUMMARY task=locate_sorted arm=CLMT_clade ",
         (ct, "rss", "clade", c, 15, q)),
        ("Move-r", ml, "MOVER64_SUMMARY task=locate_sorted ", (mv, "rss", m, q)),
    ]:
        rss = fields(run(*command), "RSS_RUN ")
        if rss["hits"] != v["total_hits"]:
            raise ValueError(f"Standalone {label} total mismatch")
        rec[label] = dict(sorted=fields(output, prefix), standalone=rss)
    scan = fields(run(oracle, ref, q, c, 15), "PASS ")
    if scan["hits"] != v["total_hits"] or scan["queries"] != v["queries"]:
        raise ValueError("Independent scan mismatch")
    rec["scan"] = scan
    (w / "receipt.json").write_text(json.dumps(rec, indent=2) + "\n")
    print("PASS", rec["stream"], v, scan, flush=True)


if __name__ == "__main__":
    main()

