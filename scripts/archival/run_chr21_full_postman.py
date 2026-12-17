#!/usr/bin/env python3
"""
Move 3 — Whole Human Chromosome Benchmark (GRCh38.chr21, N=100 real HPRC v2.1 haplotypes, ~4 Gbp, k=31):
  1. Compiles fresh bench_v2, bench_clade, and 64-bit bench_mover_64.
  2. Stream-decompresses chr21_slice.bgzf directly in RAM (no huge temp MAF on disk)
     into true native-orientation contigs (preserving natural inversions & mixed strands).
  3. Selects 100 shuffled full-span haplotypes (>= 25 Mbp) -> chr21_N100.fa,
     plus 1 held-out haplotype -> 50,000 exact 31-mer queries & 2,000 150-bp reads.
  4. Benchmarks strictly sequentially pinned to CPU 0 (taskset -c 0):
       - CLMT_clade (k=31, w=13 / m=19 matching piscem, r=23, W_anc=4096): build, disk, RSS (dec & packed)
       - CLMT_clade_w8 (k=31, w=8 / m=24 sensitivity cell): build, disk, Locate/Count/Absent
       - CLMT_flat  (k=31, w=13 / m=19, r=23): build, disk, RSS (dec & packed)
       - CDC_flat & CDC_clade (k=31, w=13 / m=19, min=32): build, disk (native-orientation synergy!)
       - Move-r locate-move (64-bit bench_mover_64): build, disk, load_rss_mib, peak RSS,
         AND live Locate (sorted & unsorted), Count, 1M Absent (verifying exact hit parity!)
       - piscem 0.25.0 --dict sshash (-k 31 -m 19): build, disk, build RSS
       - Co-rotated Locate + Count + 1M Absent + Voting: CLMT_clade vs CLMT_flat
"""
from collections import defaultdict
from pathlib import Path
import json, os, random, shutil, statistics, subprocess, sys, time, zlib

HOME = Path.home()
V2 = HOME / "tesslocate_v2"
BUILD = V2 / "build"
WORK = V2 / "work_v2" / "chr21_full"
WORK.mkdir(parents=True, exist_ok=True)
OUT_JSON = V2 / "results" / "chr21_full_k31.json"
OUT_JSON.parent.mkdir(parents=True, exist_ok=True)

BENCH_CLADE = BUILD / "bench_clade"
BENCH_V2 = BUILD / "bench_v2"
BENCH_MOVER64 = BUILD / "bench_mover_64"
SERVE_PACKED = BUILD / "serve_packed"
PISCEM = BUILD / "piscem"
MEASURE = BUILD / "measure"
SRC = V2 / "src"
PF2_LIB = BUILD / "libpufferfish_fair.a"
RSS_TMP = WORK / ".rss"

def compile_fresh_binaries():
    print("=== Compiling fresh bench_v2, bench_clade, and bench_mover_64 ===", flush=True)
    for cmd in [
        f"g++ -O3 -march=native -std=c++20 -I{SRC} {SRC}/bench_v2.cpp {PF2_LIB} -lpthread -ldl -lm -o {BENCH_V2}",
        f"g++ -O3 -march=native -std=c++20 -I{SRC} {SRC}/bench_clade.cpp {PF2_LIB} -lpthread -ldl -lm -o {BENCH_CLADE}",
        (f"g++ -O3 -DNDEBUG -std=gnu++20 -march=native -fopenmp "
         f"-DLIBSAIS_OPENMP -DSTRING_UTILS_ENV_PREFIX='\"STRING_UTILS\"' -DSTRING_UTILS_NO_EXTERN_TEMPLATES -DSTRING_UTILS_USE_MALLOC_COUNT=0 "
         f"-I{HOME}/tess_move_gate/src/include -I{HOME}/tess_move_gate/src/external/string-utils/include "
         f"-I{HOME}/tess_move_gate/src/external/pfp-rlbwt/include -I{HOME}/tess_move_gate/src/external/move-data-structure/include "
         f"-I{HOME}/tess_move_gate/src/external/rlz-ref/include "
         f"-isystem {HOME}/tess_move_gate/src/external/string-utils/external/sdsl-lite/include "
         f"-isystem {HOME}/tess_move_gate/src/external/string-utils/external/ips4o/include "
         f"-isystem {HOME}/tess_move_gate/src/external/string-utils/external/ips2ra/include "
         f"-isystem {HOME}/tess_move_gate/src/external/string-utils/external/malloc_count "
         f"-isystem {HOME}/tess_move_gate/src/external/string-utils/external/sux "
         f"-isystem {HOME}/tess_move_gate/src/external/string-utils/external/libsais/include "
         f"-isystem {HOME}/tess_move_gate/src/external/string-utils/external/gtl/include "
         f"-isystem {HOME}/tess_move_gate/src/external/string-utils/external/emhash "
         f"-isystem {HOME}/tess_move_gate/src/external/sparse-map/include "
         f"{SRC}/bench_mover_64.cpp {HOME}/tess_move_gate/build/CMakeFiles/serve.dir/src/external/string-utils/cmake/malloc_count_stub.c.o "
         f"{HOME}/tess_move_gate/build/src/libmove_r_pfp_integer.a {HOME}/tess_move_gate/build/src/external/pfp-rlbwt/libpfp_rlbwt.a "
         f"{HOME}/tess_move_gate/build/src/liblibsais.a {HOME}/tess_move_gate/build/src/liblibsais40.a {HOME}/tess_move_gate/build/src/liblibsais48.a "
         f"{HOME}/tess_move_gate/build/src/external/move-data-structure/libmove_cache_lines.a "
         f"{HOME}/tess_move_gate/build/src/external/string-utils/libsdsl_core.a -ltbb -lgomp -latomic -lpthread -o {BENCH_MOVER64}"),
    ]:
        print(f"+ {cmd}", flush=True)
        r = subprocess.run(cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        if r.returncode != 0:
            print(r.stdout); print(r.stderr, file=sys.stderr)
            raise RuntimeError(f"Compile failed: {cmd}")

ENV = dict(os.environ, LC_ALL="C", OMP_NUM_THREADS="1", RAYON_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")

RC_TRANS = str.maketrans("ACGTacgt", "TGCAtgca")
def rc_dna(s: str) -> str:
    return s.translate(RC_TRANS)[::-1]

def run_measured(cmd, timeout=7200):
    print(f"+ taskset -c 0 {MEASURE} {RSS_TMP} {' '.join(map(str, cmd))}", flush=True)
    t0 = time.monotonic()
    r = subprocess.run(["taskset", "-c", "0", str(MEASURE), str(RSS_TMP), *map(str, cmd)],
                       env=ENV, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, timeout=timeout)
    wall = time.monotonic() - t0
    if r.stdout:
        print(r.stdout.rstrip(), flush=True)
    if r.stderr:
        print(r.stderr.rstrip(), file=sys.stderr, flush=True)
    if r.returncode != 0:
        raise RuntimeError(f"Command failed ({r.returncode}): {cmd}")
    rss_kb = int(RSS_TMP.read_text().strip().split()[-1]) if RSS_TMP.exists() else None
    return r.stdout, r.stderr, wall, rss_kb

def parse_kv(line):
    d = {}
    for tok in line.split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            try: d[k] = int(v)
            except ValueError:
                try: d[k] = float(v)
                except ValueError: d[k] = v
    return d

def parse_locate_out(out):
    res = {"verify": None, "tasks": {}}
    for line in out.splitlines():
        if line.startswith("LOCATE_VERIFY="): res["verify"] = parse_kv(line)
        elif line.startswith("LOCATE_SUMMARY "):
            kv = parse_kv(line[len("LOCATE_SUMMARY "):])
            t = kv.pop("task"); a = kv.pop("arm")
            res["tasks"].setdefault(t, {})[a] = kv
    return res

def parse_voting_out(out):
    res = {"verify": None, "cap_stats": None, "arms": {}}
    for line in out.splitlines():
        if line.startswith("SEED_CAP_STATS "): res["cap_stats"] = parse_kv(line[len("SEED_CAP_STATS "):])
        elif line.startswith("ELEMENTWISE_VERIFY="): res["verify"] = parse_kv(line)
        elif line.startswith("VOTE_SUMMARY "):
            kv = parse_kv(line[len("VOTE_SUMMARY "):])
            agg = kv.pop("agg"); arm = kv.pop("arm")
            res["arms"].setdefault(arm, {})[agg] = kv
    best = {}
    for arm, aggs in res["arms"].items():
        b_agg, b_rec = min(aggs.items(), key=lambda x: x[1]["median_s"])
        best[arm] = {"best_agg": b_agg, "median_s": b_rec["median_s"],
                     "lookup_s": b_rec["lookup_s"], "project_s": b_rec["project_s"], "agg_s": b_rec["agg_s"],
                     "direct": b_rec["direct"], "deferred": b_rec["deferred"], "rho": b_rec["rho"],
                     "digest": b_rec["digest"]}
    res["best"] = best
    return res

def extract_chr21():
    ref_fa = WORK / "chr21_N100.fa"
    q31_p = WORK / "chr21_holdout_50k_k31.q"
    fq_p = WORK / "chr21_holdout_2k.fq"
    meta_out = WORK / "chr21_dataset_meta.json"
    if ref_fa.exists() and q31_p.exists() and fq_p.exists() and meta_out.exists():
        print("Already extracted chr21_N100.fa & holdout queries/reads.", flush=True)
        return json.loads(meta_out.read_text())

    bgzf_p = WORK / "chr21_slice.bgzf"
    src_meta = json.loads((WORK / "chr21_bgzf_meta.json").read_text())
    v_start = src_meta["v_start"]
    v_end = src_meta["v_end"]
    b_start = src_meta["b_start"]
    limit = (v_end >> 16) - b_start

    print(f"Streaming & parsing {bgzf_p} ({bgzf_p.stat().st_size/1048576:.1f} MiB)...", flush=True)
    t0 = time.monotonic()
    data = bgzf_p.read_bytes()

    contig_segs = defaultdict(list)
    cur_block = []
    n_blocks = 0

    def process_block(blk):
        nonlocal n_blocks
        if not blk: return
        ref_ok = False
        for parts in blk:
            if parts[1] == "GRCh38.chr21":
                ref_ok = True
                break
        if not ref_ok: return
        n_blocks += 1
        for parts in blk:
            src = parts[1]
            if src.startswith("GRCh38.") or src.startswith("CHM13."): continue
            if "#" in src:
                toks = src.split("#")
                if len(toks) < 3: continue
                hap, contig = f"{toks[0]}#{toks[1]}", "#".join(toks[2:])
            else:
                toks = src.split(".", 2)
                if len(toks) < 3: continue
                hap, contig = f"{toks[0]}.{toks[1]}", toks[2]
            mstart, mlen, strand, src_size = int(parts[2]), int(parts[3]), parts[4], int(parts[5])
            seq = parts[6].replace("-", "").upper()
            if not seq: continue
            if any(c not in "ACGT" for c in seq):
                seq = "".join(c for c in seq if c in "ACGT")
                if not seq: continue
            nstart, nseq = (mstart, seq) if strand == "+" else (src_size - (mstart + mlen), rc_dna(seq))
            contig_segs[(hap, contig)].append((nstart, nstart + mlen, strand, nseq))

    # Stream BGZF blocks -> lines without ever materializing full uncompressed MAF!
    carry = ""
    i = 0
    while i <= limit:
        bsize = int.from_bytes(data[i + 16 : i + 18], "little") + 1
        block = zlib.decompress(data[i : i + bsize], 31)
        if i == limit:
            block = block[: (v_end & 0xFFFF)]
        if i == 0:
            block = block[(v_start & 0xFFFF) :]
        text = carry + block.decode("ascii", errors="ignore")
        lines = text.splitlines(keepends=True)
        if lines and not lines[-1].endswith("\n"):
            carry = lines.pop()
        else:
            carry = ""
        for ln in lines:
            if ln.startswith("a"):
                process_block(cur_block); cur_block = []
            elif ln.startswith("s\t") or ln.startswith("s "):
                cur_block.append(ln.split())
        i += bsize
    if carry:
        if carry.startswith("s\t") or carry.startswith("s "):
            cur_block.append(carry.split())
    process_block(cur_block)
    del data
    print(f"Parsed {n_blocks:,} chr21 blocks across {len(contig_segs):,} contigs in {time.monotonic()-t0:.1f}s", flush=True)

    # Group by haplotype, pick longest chr21 contig per haplotype, require >= 25 Mbp
    by_hap = defaultdict(list)
    for (hap, contig), segs in contig_segs.items():
        by_hap[hap].append((sum(len(x[3]) for x in segs), contig, segs))
    del contig_segs

    qualifying = []
    for hap in sorted(by_hap.keys()):
        by_hap[hap].sort(reverse=True)
        tot, contig, segs = by_hap[hap][0]
        if tot < 25_000_000:
            continue
        segs.sort(key=lambda x: (x[0], -len(x[3])))
        pieces, last_end, p_bp, m_bp = [], -1, 0, 0
        for ns, ne, st_ch, nseq in segs:
            if ns < last_end: continue
            pieces.append(nseq); last_end = ne
            if st_ch == "+": p_bp += len(nseq)
            else: m_bp += len(nseq)
        full_seq = "".join(pieces)
        if len(full_seq) >= 25_000_000:
            qualifying.append((hap, contig, p_bp, m_bp, full_seq))
    del by_hap
    print(f"Qualifying full-span chr21 haplotypes (>= 25 Mbp): {len(qualifying)}", flush=True)
    assert len(qualifying) >= 101, f"Need >= 101 haplotypes, got {len(qualifying)}"

    rng = random.Random(20261215)
    rng.shuffle(qualifying)
    indexed = qualifying[:100]
    holdout = qualifying[100]

    lengths = []
    p_tot = m_tot = maj_m = mixed = 0
    with ref_fa.open("w") as out_f:
        for hap, contig, p_bp, m_bp, seq in indexed:
            lengths.append(len(seq))
            p_tot += p_bp; m_tot += m_bp
            if m_bp > p_bp: maj_m += 1
            if p_bp >= 50000 and m_bp >= 50000: mixed += 1
            out_f.write(f">{hap}#{contig}\n{seq}\n")

    # Generate 50,000 uniform 31-mer queries & 2,000 150-bp reads from held-out haplotype (mixed strand 50/50)
    h_seq = holdout[4]
    h_len = len(h_seq)
    qs = []
    for _ in range(50000):
        pos = rng.randrange(0, h_len - 31)
        s = h_seq[pos : pos + 31]
        if rng.random() < 0.5: s = rc_dna(s)
        qs.append(s)
    q31_p.write_text("\n".join(qs) + "\n")

    with fq_p.open("w") as f:
        for ri in range(2000):
            pos = rng.randrange(0, h_len - 150)
            s = h_seq[pos : pos + 150]
            if rng.random() < 0.5: s = rc_dna(s)
            f.write(f"@chr21_holdout_{ri}\n{s}\n+\n{'I'*150}\n")

    meta = {
        "chrom": "GRCh38.chr21",
        "qualifying_haps_ge_25mbp": len(qualifying),
        "n_indexed": 100,
        "total_bp": sum(lengths),
        "total_gbp": round(sum(lengths) / 1e9, 4),
        "min_len": min(lengths),
        "median_len": int(statistics.median(lengths)),
        "max_len": max(lengths),
        "total_plus_bp": p_tot,
        "total_minus_bp": m_tot,
        "minus_frac_pct": round(100.0 * m_tot / (p_tot + m_tot), 2),
        "majority_minus_haps": maj_m,
        "mixed_internal_inv_haps_gt50kb": mixed,
        "holdout_hap": f"{holdout[0]}#{holdout[1]}",
        "holdout_len": h_len,
        "extract_wall_s": round(time.monotonic() - t0, 2),
    }
    meta_out.write_text(json.dumps(meta, indent=2))
    print("CHR21 EXTRACTED:", json.dumps(meta, indent=2), flush=True)
    return meta

def main():
    t_start = time.monotonic()
    compile_fresh_binaries()
    meta = extract_chr21()
    ref_fa = WORK / "chr21_N100.fa"
    q31_p = WORK / "chr21_holdout_50k_k31.q"
    fq_p = WORK / "chr21_holdout_2k.fq"
    abs_31 = V2 / "work_v2" / "u2_k31" / "absent_1m_k31.q"

    res = {
        "meta": {
            "host": os.uname().nodename,
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "k": 31, "w": 13, "m": 19, "clmt_r": 23, "cdc_min": 32, "W_anchor": 4096,
        },
        "dataset": meta,
        "builds": {},
        "rss": {},
        "locate": None,
        "voting": {},
    }
    OUT_JSON.write_text(json.dumps(res, indent=2))

    # 1. CLMT_clade (k=31, w=13 -> m=19 matching piscem, r=23, W_anc=4096)
    clade_p = WORK / "chr21_clmt_k31.tlv4"
    out, _, wall, rss_kb = run_measured([BENCH_CLADE, "build", "clmt", clade_p, ref_fa, "31", "13", "23", "4096"])
    kv = {}
    for ln in out.splitlines():
        if ln.startswith("CLADE_BUILD "): kv = parse_kv(ln[len("CLADE_BUILD "):])
    kv["disk_bytes"] = clade_p.stat().st_size
    kv["disk_mib"] = round(kv["disk_bytes"] / 1048576.0, 4)
    kv["bits_per_bp"] = round(kv["disk_bytes"] * 8.0 / meta["total_bp"], 4)
    kv["kib_per_hap"] = round(kv["disk_bytes"] / 1024.0 / 100.0, 3)
    kv["build_peak_rss_mib"] = round(rss_kb / 1024.0, 3) if rss_kb else None
    kv["wall_s"] = round(wall, 4)
    res["builds"]["CLMT_clade"] = kv
    OUT_JSON.write_text(json.dumps(res, indent=2))

    # Standalone serving RSS for CLMT_clade (decoded & packed)
    for mode_k, extra in [("clade_decoded", []), ("clade_packed", ["--packed"])]:
        out, _, _, rss_kb = run_measured([BENCH_CLADE, "rss", "clade", clade_p, "31", q31_p, *extra])
        rkv = {}
        for ln in out.splitlines():
            if ln.startswith("RSS_RUN "): rkv = parse_kv(ln[len("RSS_RUN "):])
        rkv["peak_rss_mib"] = round(rss_kb / 1024.0, 3) if rss_kb else None
        res["rss"][mode_k] = rkv
    OUT_JSON.write_text(json.dumps(res, indent=2))

    # 2. CLMT_flat (k=31, w=13 -> m=19, r=23)
    flat_p = WORK / "chr21_clmt_k31.idx"
    out, _, wall, rss_kb = run_measured([BENCH_V2, "build", "clmt", flat_p, ref_fa, "31", "13", "23"])
    kv = {}
    for ln in out.splitlines():
        if ln.startswith("BUILD "): kv = parse_kv(ln[len("BUILD "):])
    kv["disk_bytes"] = flat_p.stat().st_size
    kv["disk_mib"] = round(kv["disk_bytes"] / 1048576.0, 4)
    kv["bits_per_bp"] = round(kv["disk_bytes"] * 8.0 / meta["total_bp"], 4)
    kv["build_peak_rss_mib"] = round(rss_kb / 1024.0, 3) if rss_kb else None
    kv["wall_s"] = round(wall, 4)
    res["builds"]["CLMT_flat"] = kv

    for mode_k, extra in [("flat_decoded", []), ("flat_packed", ["--packed"])]:
        out, _, _, rss_kb = run_measured([BENCH_CLADE, "rss", "flat", flat_p, "31", q31_p, *extra])
        rkv = {}
        for ln in out.splitlines():
            if ln.startswith("RSS_RUN "): rkv = parse_kv(ln[len("RSS_RUN "):])
        rkv["peak_rss_mib"] = round(rss_kb / 1024.0, 3) if rss_kb else None
        res["rss"][mode_k] = rkv
    OUT_JSON.write_text(json.dumps(res, indent=2))

    # 3. Co-rotated Locate + Count + 1M Absent + Voting: CLMT_clade vs CLMT_flat
    out_loc, _, _, _ = run_measured([BENCH_CLADE, "locate", clade_p, flat_p, "none", "31", "3", q31_p, abs_31])
    res["locate"] = parse_locate_out(out_loc)
    OUT_JSON.write_text(json.dumps(res, indent=2))

    for label, step, cap in [
        ("step1_none", "1", 0),
        ("step1_2xN", "1", 200),
        ("minw4_none", "-4", 0),
        ("minw4_2xN", "-4", 200),
    ]:
        cmd = [BENCH_CLADE, "voting", clade_p, flat_p, "none", "31", step, "2000", "3", fq_p]
        if cap > 0: cmd += ["--seed-cap", str(cap)]
        out_v, _, _, _ = run_measured(cmd)
        res["voting"][label] = parse_voting_out(out_v)
        OUT_JSON.write_text(json.dumps(res, indent=2))

    # Clean flat_p to keep disk tidy before CDC/Move-r/piscem
    flat_p.unlink(missing_ok=True)

    # 4. CDC_flat & CDC_clade (k=31, w=13 -> m=19, min=32) — natural mixed-orientation comparison on full chr21!
    cdc_p = WORK / "chr21_cdc_k31.idx"
    out, _, wall, rss_kb = run_measured([BENCH_V2, "build", "cdc", cdc_p, ref_fa, "31", "13", "32"])
    kv = {}
    for ln in out.splitlines():
        if ln.startswith("BUILD "): kv = parse_kv(ln[len("BUILD "):])
    kv["disk_bytes"] = cdc_p.stat().st_size
    kv["disk_mib"] = round(kv["disk_bytes"] / 1048576.0, 4)
    kv["bits_per_bp"] = round(kv["disk_bytes"] * 8.0 / meta["total_bp"], 4)
    kv["build_peak_rss_mib"] = round(rss_kb / 1024.0, 3) if rss_kb else None
    kv["wall_s"] = round(wall, 4)
    res["builds"]["CDC_flat"] = kv
    cdc_p.unlink(missing_ok=True)

    cdc_cl_p = WORK / "chr21_cdc_k31.tlv4"
    out, _, wall, rss_kb = run_measured([BENCH_CLADE, "build", "cdc", cdc_cl_p, ref_fa, "31", "13", "32", "4096"])
    kv = {}
    for ln in out.splitlines():
        if ln.startswith("CLADE_BUILD "): kv = parse_kv(ln[len("CLADE_BUILD "):])
    kv["disk_bytes"] = cdc_cl_p.stat().st_size
    kv["disk_mib"] = round(kv["disk_bytes"] / 1048576.0, 4)
    kv["bits_per_bp"] = round(kv["disk_bytes"] * 8.0 / meta["total_bp"], 4)
    kv["build_peak_rss_mib"] = round(rss_kb / 1024.0, 3) if rss_kb else None
    kv["wall_s"] = round(wall, 4)
    res["builds"]["CDC_clade"] = kv
    cdc_cl_p.unlink(missing_ok=True)
    OUT_JSON.write_text(json.dumps(res, indent=2))

    # 4B. CLMT_clade w=8 (m=24) sensitivity cell on chr21 so reviewers see exact w=8 vs w=13 trade-off!
    cl_w8 = WORK / "chr21_clmt_k31_w8.tlv4"
    fl_w8 = WORK / "chr21_clmt_k31_w8.idx"
    out, _, wall, rss_kb = run_measured([BENCH_CLADE, "build", "clmt", cl_w8, ref_fa, "31", "8", "23", "4096"])
    kv = {}
    for ln in out.splitlines():
        if ln.startswith("CLADE_BUILD "): kv = parse_kv(ln[len("CLADE_BUILD "):])
    kv["disk_bytes"] = cl_w8.stat().st_size
    kv["disk_mib"] = round(kv["disk_bytes"] / 1048576.0, 4)
    kv["bits_per_bp"] = round(kv["disk_bytes"] * 8.0 / meta["total_bp"], 4)
    kv["build_peak_rss_mib"] = round(rss_kb / 1024.0, 3) if rss_kb else None
    kv["wall_s"] = round(wall, 4)
    res["builds"]["CLMT_clade_w8"] = kv
    out_r, _, _, rss_r = run_measured([BENCH_CLADE, "rss", "clade", cl_w8, "31", q31_p])
    rkv = {}
    for ln in out_r.splitlines():
        if ln.startswith("RSS_RUN "): rkv = parse_kv(ln[len("RSS_RUN "):])
    rkv["peak_rss_mib"] = round(rss_r / 1024.0, 3) if rss_r else None
    res["rss"]["clade_w8_decoded"] = rkv
    cl_w8.unlink(missing_ok=True)
    OUT_JSON.write_text(json.dumps(res, indent=2))

    # 5. 64-bit Move-r locate-move on full chr21 N=100 (BUILD + LIVE LOCATE/COUNT/ABSENT + RSS!)
    mr_p = WORK / "chr21_move_move64.idx"
    mr_b = Path(str(mr_p) + ".bounds64")
    try:
        out, _, wall, rss_kb = run_measured([BENCH_MOVER64, "build", mr_p, ref_fa])
        mr_bytes = mr_p.stat().st_size + (mr_b.stat().st_size if mr_b.exists() else 0)
        res["builds"]["Move_r"] = {
            "disk_bytes": mr_bytes,
            "disk_mib": round(mr_bytes / 1048576.0, 4),
            "bits_per_bp": round(mr_bytes * 8.0 / meta["total_bp"], 4),
            "kib_per_hap": round(mr_bytes / 1024.0 / 100.0, 3),
            "build_peak_rss_mib": round(rss_kb / 1024.0, 3) if rss_kb else None,
            "wall_s": round(wall, 4),
        }
        out_q, _, _, rss_q = run_measured([BENCH_MOVER64, "query", mr_p, q31_p, abs_31, "3"])
        mq = {"tasks": {}, "peak_rss_mib": round(rss_q / 1024.0, 3) if rss_q else None}
        for ln in out_q.splitlines():
            if ln.startswith("MOVER64_LOAD "): mq["load"] = parse_kv(ln[len("MOVER64_LOAD "):])
            elif ln.startswith("MOVER64_SUMMARY "):
                kv = parse_kv(ln[len("MOVER64_SUMMARY "):])
                mq["tasks"][kv.pop("task")] = kv
        res["move_r_query"] = mq
    except Exception as ex:
        res["builds"]["Move_r"] = {"error": str(ex)[:500]}
    mr_p.unlink(missing_ok=True)
    mr_b.unlink(missing_ok=True)
    OUT_JSON.write_text(json.dumps(res, indent=2))

    # 6. piscem 0.25.0 --dict sshash (-k 31 -m 19 -t 1) on full chr21 N=100
    pdir = WORK / "piscem_k31"
    shutil.rmtree(pdir, ignore_errors=True)
    pdir.mkdir(parents=True)
    tdir = pdir / "tmp"; tdir.mkdir()
    try:
        out, _, wall, rss_kb = run_measured(
            [PISCEM, "build", "-s", ref_fa, "-o", pdir / "idx", "-k", "31", "-m", "19",
             "-t", "1", "--no-ec-table", "--dict", "sshash", "--work-dir", tdir], timeout=7200)
        files = {f.name: f.stat().st_size for f in pdir.iterdir() if f.is_file()}
        tot_b = sum(files.values())
        res["builds"]["piscem_sshash"] = {
            "disk_bytes": tot_b,
            "disk_mib": round(tot_b / 1048576.0, 4),
            "bits_per_bp": round(tot_b * 8.0 / meta["total_bp"], 4),
            "build_peak_rss_mib": round(rss_kb / 1024.0, 3) if rss_kb else None,
            "wall_s": round(wall, 4),
            "files": files,
        }
    except Exception as ex:
        res["builds"]["piscem_sshash"] = {"error": str(ex)[:500]}
    shutil.rmtree(pdir, ignore_errors=True)

    # Clean up clade_p & huge raw ref_fa? Keep clade_p and ref_fa until pulled!
    res["meta"]["total_wall_s"] = round(time.monotonic() - t_start, 2)
    OUT_JSON.write_text(json.dumps(res, indent=2))
    print(f"\n=== ALL CHR21 FULL CHROMOSOME BENCHMARKS COMPLETE in {res['meta']['total_wall_s']}s ===", flush=True)
    print(f"Saved: {OUT_JSON}", flush=True)

if __name__ == "__main__":
    main()
