#!/usr/bin/env python3
"""U3 (Bare-Metal Postman, pinned single-core, sequential):
Real naturally mixed-orientation / polymorphic-inversion human pangenome loci
from HPRC v2.1 Minigraph-Cactus MAF (hprc-v2.1-mc-grch38.full.maf.gz):
  1. GRCh38.chr17:45,400,000-46,900,000 (1.5 Mbp 17q21.31 MAPT inversion, 459 haplotypes, 42 H2 inversions)
  2. GRCh38.chr8:7,500,000-12,500,000   (5.0 Mbp 8p23.1 polymorphic inversion, 459 haplotypes, 227 inversions)

Uses pre-staged native.fa.gz (reconstructed in native unprojected contig orientation with p= and m= strand bp
headers) and evaluates final IndexV2 CLMT (r=15,23,31 at k=15; r=23 at k=31) vs. Forward CDC (native,
whole-record lexicographic canonicalization, and oracle majority-strand orientation) + Move-r locate-move!
"""
from pathlib import Path
import gzip, json, os, re, subprocess as sp, time

os.sched_setaffinity(0, {0})
ENV = dict(os.environ, LC_ALL="C", OMP_NUM_THREADS="1", RAYON_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")

V2 = Path.home() / "tesslocate_v2"
WORK = V2 / "work_u3_inv"
BUILD = V2 / "build"
RES = V2 / "results"
BENCH_V2 = BUILD / "bench_v2"
SERVE_PK = BUILD / "serve_packed"


def rc_dna(s: str) -> str:
    return s.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def run_cmd(cmd, timeout=3600):
    r = sp.run(["taskset", "-c", "0", *map(str, cmd)], env=ENV, capture_output=True, text=True, timeout=timeout)
    if r.returncode != 0:
        raise RuntimeError((list(map(str, cmd)), r.returncode, r.stdout[-1500:], r.stderr[-3000:]))
    return r.stdout + "\n" + r.stderr


def build_and_parse(ref_fa: Path, mode: str, k: int, w: int, param: int, idx_p: Path):
    out = run_cmd([BENCH_V2, "build", mode, idx_p, ref_fa, str(k), str(w), str(param)])
    ln = [l for l in out.splitlines() if l.startswith("BUILD ")][-1]
    kv = dict(tok.split("=", 1) for tok in ln.split()[1:] if "=" in tok)
    b = int(kv["bytes"])
    return {
        "distinct_tiles": int(kv["tiles"]),
        "origins": int(kv["origins"]),
        "heavy_anchors": int(kv["heavy"]),
        "build_s": float(kv["build_s"]),
        "index_bytes": b,
        "index_mib": round(b / 1048576.0, 3),
    }


def unpack_native_gz(ldir: Path):
    gz_p = ldir / "native.fa.gz"
    native_fa = ldir / "native.fa"
    canon_fa = ldir / "whole_canon.fa"
    major_fa = ldir / "majority_orient.fa"
    n_haps = tot_bp = p_tot = m_tot = maj_m = mixed = 0
    with gzip.open(gz_p, "rt") as fin, native_fa.open("w") as f1, canon_fa.open("w") as f2, major_fa.open("w") as f3:
        hdr = None
        buf = []
        def flush():
            nonlocal n_haps, tot_bp, p_tot, m_tot, maj_m, mixed
            if hdr is None: return
            seq = "".join(buf).upper()
            mp = re.search(r"p=(\d+)", hdr)
            mm = re.search(r"m=(\d+)", hdr)
            p_bp = int(mp.group(1)) if mp else len(seq)
            m_bp = int(mm.group(1)) if mm else 0
            nm = hdr.split()[0]
            rseq = rc_dna(seq)
            f1.write(f">{nm}\n{seq}\n")
            f2.write(f">{nm}\n{rseq if rseq < seq else seq}\n")
            f3.write(f">{nm}\n{rseq if m_bp > p_bp else seq}\n")
            n_haps += 1; tot_bp += len(seq); p_tot += p_bp; m_tot += m_bp
            if m_bp > p_bp: maj_m += 1
            if p_bp >= 50000 and m_bp >= 50000: mixed += 1
        for ln in fin:
            ln = ln.strip()
            if not ln: continue
            if ln.startswith(">"):
                flush()
                hdr = ln[1:]
                buf = []
            else:
                buf.append(ln)
        flush()
    stats = {
        "n_haplotypes": n_haps, "total_bp": tot_bp,
        "total_plus_bp": p_tot, "total_minus_bp": m_tot,
        "minus_frac_pct": round(100.0 * m_tot / (p_tot + m_tot), 2) if (p_tot + m_tot) else 0.0,
        "majority_minus_haps": maj_m, "mixed_internal_inv_haps_gt50kb": mixed,
    }
    return native_fa, canon_fa, major_fa, stats


def main():
    t0 = time.time()
    out = {"loci": {}}
    targets = [
        ("chr17q21_MAPT", "GRCh38.chr17", 45400000, 46900000),
        ("chr8p23_inv", "GRCh38.chr8", 7500000, 12500000),
    ]
    for name, chrom, s, e in targets:
        ldir = WORK / name
        print(f"\n[U3] Unpacking {name}...", flush=True)
        native_fa, canon_fa, major_fa, stats = unpack_native_gz(ldir)
        print(f"[U3] {name}: {stats}", flush=True)

        builds = {}
        for r, m in ((15, 16), (23, 32), (31, 48)):
            builds[f"clmt_r{r}_native"] = build_and_parse(native_fa, "clmt", 15, 4, r, ldir / f"clmt_r{r}.idx")
            builds[f"cdc_m{m}_native"] = build_and_parse(native_fa, "cdc", 15, 4, m, ldir / f"cdc_m{m}_nat.idx")
            builds[f"cdc_m{m}_whole_canon"] = build_and_parse(canon_fa, "cdc", 15, 4, m, ldir / f"cdc_m{m}_can.idx")
            builds[f"cdc_m{m}_majority_orient"] = build_and_parse(major_fa, "cdc", 15, 4, m, ldir / f"cdc_m{m}_maj.idx")
            c = builds[f"clmt_r{r}_native"]
            dn = builds[f"cdc_m{m}_native"]
            dc = builds[f"cdc_m{m}_whole_canon"]
            dm = builds[f"cdc_m{m}_majority_orient"]
            print(f"  k=15 r={r}/m={m}: CLMT={c['index_mib']:.2f}MiB({c['distinct_tiles']:,}t) | "
                  f"CDC_nat={dn['index_mib']:.2f}MiB({dn['distinct_tiles']:,}t, +{(dn['index_bytes']/c['index_bytes']-1)*100:.1f}%, +{(dn['distinct_tiles']/c['distinct_tiles']-1)*100:.1f}%t) | "
                  f"CDC_can={dc['index_mib']:.2f}MiB(+{(dc['index_bytes']/c['index_bytes']-1)*100:.1f}%) | "
                  f"CDC_maj={dm['index_mib']:.2f}MiB({dm['distinct_tiles']:,}t, +{(dm['index_bytes']/c['index_bytes']-1)*100:.1f}%, +{(dm['distinct_tiles']/c['distinct_tiles']-1)*100:.1f}%t)", flush=True)

        builds["clmt_r23_native_k31"] = build_and_parse(native_fa, "clmt", 31, 8, 23, ldir / "clmt_r23_k31.idx")
        builds["cdc_m32_native_k31"] = build_and_parse(native_fa, "cdc", 31, 8, 32, ldir / "cdc_m32_nat_k31.idx")
        builds["cdc_m32_majority_orient_k31"] = build_and_parse(major_fa, "cdc", 31, 8, 32, ldir / "cdc_m32_maj_k31.idx")
        c31 = builds["clmt_r23_native_k31"]
        dn31 = builds["cdc_m32_native_k31"]
        dm31 = builds["cdc_m32_majority_orient_k31"]
        print(f"  k=31 r=23/m=32: CLMT={c31['index_mib']:.2f}MiB({c31['distinct_tiles']:,}t) | "
              f"CDC_nat={dn31['index_mib']:.2f}MiB(+{(dn31['index_bytes']/c31['index_bytes']-1)*100:.1f}%, +{(dn31['distinct_tiles']/c31['distinct_tiles']-1)*100:.1f}%t) | "
              f"CDC_maj={dm31['index_mib']:.2f}MiB(+{(dm31['index_bytes']/c31['index_bytes']-1)*100:.1f}%, +{(dm31['distinct_tiles']/c31['distinct_tiles']-1)*100:.1f}%t)", flush=True)

        # Also build Move-r locate-move on chr17q21 for direct disk comparison with Move 1!
        if name == "chr17q21_MAPT" and SERVE_PK.exists():
            mv_m = ldir / "move_move.idx"
            t_mv = time.time()
            run_cmd([SERVE_PK, "build", "move_move", mv_m, "-", native_fa])
            mv_b = mv_m.stat().st_size + Path(str(mv_m) + ".bounds").stat().st_size
            builds["move_move_native"] = {
                "build_s": round(time.time() - t_mv, 2),
                "index_bytes": mv_b,
                "index_mib": round(mv_b / 1048576.0, 3),
            }
            print(f"  Move-r locate-move: {mv_b/1048576:.2f}MiB ({builds['move_move_native']['build_s']}s)", flush=True)

        out["loci"][name] = {"chrom": chrom, "start": s, "end": e, "stats": stats, "builds": builds}
        # Clean bulky intermediate FASTAs/indexes to preserve disk space
        for fn in (canon_fa, major_fa):
            if fn.exists(): fn.unlink()
        for p in ldir.glob("*.idx*"):
            p.unlink()

    out["elapsed_s"] = time.time() - t0
    out_p = RES / "u3_real_inversions.json"
    out_p.write_text(json.dumps(out, indent=2))
    print(f"DONE U3 in {out['elapsed_s']:.1f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
