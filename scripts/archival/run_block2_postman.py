#!/usr/bin/env python3
"""Block 2 (Bare-Metal Postman, pinned single-core, sequential):
  Part 2A: Live piscem 0.25.0 build time, build RSS, and per-file disk size breakdown
           on HLA 3.66 (k=15, 31) and locked 5 Mbp MHC (N=50, 100, 460 at k=15; N=100 at k=31).
  Part 2B: Fixed-seed uniform shuffle of full chr19 donor FASTQs (Locate 15-mers + 2,000 voting reads)
           with 10-decile locus coverage verification, balanced HLA donor pool, and fixed k_decomp
           (asserting exact u_dir == t_dir) across HLA, MHC (N=10, 50, 100), and shuffled chr19.
"""
from pathlib import Path
import gzip, hashlib, json, os, random, re, resource, shutil, subprocess as sp, sys, time

os.sched_setaffinity(0, {0})
try:
    soft, hard = resource.getrlimit(resource.RLIMIT_NOFILE)
    resource.setrlimit(resource.RLIMIT_NOFILE, (min(max(soft, 4096), hard), hard))
except Exception:
    pass

ENV = dict(os.environ, LC_ALL="C", OMP_NUM_THREADS="1", RAYON_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
V2 = Path.home() / "tesslocate_v2"
BUILD = V2 / "build"
RES = V2 / "results"
UNIFIED = Path.home() / "postman_unified_20261213"
TABLE6 = Path.home() / "table6_clean_mFB45YsV/table6"
REP_DIR = Path.home() / "native_provider_replication_dec13"
DATA_MHC = V2 / "data/mhc"
PISCEM = BUILD / "piscem"
MEASURE = BUILD / "measure"
K_DECOMP = BUILD / "k_decomp"

sys.path.insert(0, str(TABLE6 / "phase_all_chr19"))
from freeze import records as load_chr19_records


def cpu_freq_khz():
    p = Path("/sys/devices/system/cpu/cpu0/cpufreq/scaling_cur_freq")
    return int(p.read_text().strip()) if p.exists() else -1


def governor():
    p = Path("/sys/devices/system/cpu/cpu0/cpufreq/scaling_governor")
    return p.read_text().strip() if p.exists() else "unknown"


def sha256_file(p: Path):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def run_measured(cmd, tmp_rss: Path, timeout=3600):
    t0 = time.perf_counter()
    r = sp.run(["taskset", "-c", "0", str(MEASURE), str(tmp_rss), *map(str, cmd)],
               env=ENV, capture_output=True, text=True, timeout=timeout)
    dt = time.perf_counter() - t0
    if r.returncode != 0:
        raise RuntimeError((list(map(str, cmd)), r.returncode, r.stdout[-1500:], r.stderr[-3000:]))
    rss_kib = int(tmp_rss.read_text().strip().split()[-1])
    return dt, rss_kib, r.stdout + "\n" + r.stderr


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


def write_fa(recs, p: Path):
    with p.open("w") as f:
        for nm, sq in recs:
            f.write(f">{nm}\n{sq}\n")


def run_part_2a_piscem():
    print("\n=== PART 2A: LIVE PISCEM 0.25.0 BUILD & DISK/RSS BENCHMARK ===", flush=True)
    w = V2 / "work_piscem"
    shutil.rmtree(w, ignore_errors=True)
    w.mkdir(parents=True)
    rss_tmp = w / ".rss"
    ver_out = sp.check_output([str(PISCEM), "--version"], text=True).strip()
    f_start = cpu_freq_khz()

    hla_fa = UNIFIED / "HLA_inputs/ref.fa"
    mhc_recs = read_fa(DATA_MHC / "mhc_panel.fa")
    jobs = [
        ("HLA_k15", hla_fa, 15, 11),
        ("HLA_k31", hla_fa, 31, 19),
    ]
    for N in (50, 100, 460):
        sub_fa = w / f"mhc_N{N}.fa"
        write_fa(mhc_recs[:N], sub_fa)
        jobs.append((f"MHC_N{N}_k15", sub_fa, 15, 11))
        if N == 100:
            jobs.append((f"MHC_N{N}_k31", sub_fa, 31, 19))

    rows = {}
    for label, fa, k, m in jobs:
        out_dir = w / label
        out_dir.mkdir(parents=True)
        stem = out_dir / "idx"
        tmp_dir = out_dir / "tmp"
        tmp_dir.mkdir()
        cmd = [PISCEM, "build", "-s", fa, "-o", stem, "-k", str(k), "-m", str(m),
               "-t", "1", "--no-ec-table", "--work-dir", tmp_dir]
        # Verify whether --work-dir or --tmp-dir is accepted
        try:
            dt, rss_kib, log = run_measured(cmd, rss_tmp, timeout=3600)
        except RuntimeError as ex:
            if "work-dir" in str(ex) or "unexpected argument" in str(ex):
                cmd = [PISCEM, "build", "-s", fa, "-o", stem, "-k", str(k), "-m", str(m),
                       "-t", "1", "--no-ec-table"]
                dt, rss_kib, log = run_measured(cmd, rss_tmp, timeout=3600)
            else:
                raise
        files = {}
        tot_b = 0
        for fp in sorted(out_dir.glob("idx*")):
            if fp.is_file():
                sz = fp.stat().st_size
                files[fp.name] = sz
                tot_b += sz
        meta_j = None
        for jf in sorted(out_dir.glob("idx*.json")):
            try:
                meta_j = json.loads(jf.read_text())
            except Exception:
                pass
        rows[label] = {
            "k": k, "m": m, "build_s": dt, "build_rss_kib": rss_kib,
            "total_bytes": tot_b, "total_mib": tot_b / 1048576.0,
            "files": files, "index_json": meta_j,
            "log_tail": log[-1200:],
        }
        print(f"  [{label}] build={dt:.1f}s rss={rss_kib/1024:.1f}MiB total={tot_b/1048576:.2f}MiB files={files}", flush=True)
        shutil.rmtree(out_dir, ignore_errors=True)

    f_end = cpu_freq_khz()
    res = {
        "piscem_version": ver_out,
        "governor": governor(),
        "freq_start_khz": f_start,
        "freq_end_khz": f_end,
        "rows": rows,
    }
    (RES / "piscem_sizes.json").write_text(json.dumps(res, indent=2) + "\n")
    shutil.rmtree(w, ignore_errors=True)
    print("Saved results/piscem_sizes.json", flush=True)


def load_fq_all(paths):
    reads = []
    for p in paths:
        opener = gzip.open if str(p).endswith(".gz") else open
        with opener(p, "rt") as f:
            while True:
                h1 = f.readline()
                if not h1:
                    break
                seq = f.readline().strip().upper()
                h3 = f.readline()
                qual = f.readline().strip()
                reads.append((h1.strip(), seq, qual))
    return reads


def parse_kdecomp(txt: str):
    ln = [l for l in txt.splitlines() if l.startswith("K_DECOMP ")][-1]
    kv = dict(re.findall(r"(\w+)=([^\s]+)", ln))
    return {k: (int(v) if v.isdigit() else float(v)) for k, v in kv.items()}


def run_part_2b_shuffle_and_kdecomp():
    print("\n=== PART 2B: SHUFFLED CHR19 + BALANCED HLA POOL + FIXED K_DECOMP ===", flush=True)
    f_start = cpu_freq_khz()
    c19_dir = V2 / "data/chr19_shuffled"
    c19_dir.mkdir(parents=True, exist_ok=True)
    freeze = json.loads((TABLE6 / "frozen.json").read_text())

    chr19_meta = {}
    for row in freeze["rows"]:
        locus = row["locus"]
        donor = row["donor"]
        l_dir = c19_dir / locus
        l_dir.mkdir(parents=True, exist_ok=True)
        ref_recs = load_chr19_records(locus, donor)
        ref_fa = l_dir / "ref.fa"
        write_fa(ref_recs, ref_fa)
        (l_dir / "ids").write_text("\n".join(nm for nm, _ in ref_recs) + "\n")

        fq_gz = TABLE6 / "fresh_represented_chr19" / donor / f"{locus}.fq.gz"
        all_reads = load_fq_all([fq_gz])
        rng = random.Random(20261214)
        rng.shuffle(all_reads)

        # 2,000 uniformly shuffled voting reads
        v_reads = all_reads[:2000]
        vfq = l_dir / "voting_2000.fq"
        with vfq.open("w") as f:
            for h1, sq, ql in v_reads:
                f.write(f"{h1}\n{sq}\n+\n{ql}\n")

        # 50,838 15-mer Locate queries drawn uniformly across shuffled reads (1 per read round-robin, random valid offset)
        q_list = []
        idx = 0
        while len(q_list) < 50838:
            _, sq, _ = all_reads[idx % len(all_reads)]
            idx += 1
            if len(sq) < 15:
                continue
            off = rng.randint(0, len(sq) - 15)
            km = sq[off:off + 15]
            if set(km) <= {"A", "C", "G", "T"}:
                q_list.append(km)
        qfile = l_dir / "locate_50838.queries"
        qfile.write_text("\n".join(q_list) + "\n")

        # Verify 10-decile positional coverage against first reference sequence
        ref0 = ref_recs[0][1]
        rc_ref0 = ref0.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        L0 = len(ref0)
        k_pos = {}
        for pos in range(0, L0 - 14, 1):
            k_pos.setdefault(ref0[pos:pos + 15], pos)
            k_pos.setdefault(rc_ref0[pos:pos + 15], L0 - 15 - pos)
        bins_q = [0] * 10
        bins_r = [0] * 10
        for km in q_list:
            p = k_pos.get(km)
            if p is not None:
                bins_q[min(9, int(10 * p / L0))] += 1
        for _, sq, _ in v_reads:
            for off in range(0, len(sq) - 14, 15):
                p = k_pos.get(sq[off:off + 15])
                if p is not None:
                    bins_r[min(9, int(10 * p / L0))] += 1
                    break
        chr19_meta[locus] = {
            "donor": donor, "total_fastq_reads": len(all_reads),
            "voting_fq_sha256": sha256_file(vfq),
            "locate_q_sha256": sha256_file(qfile),
            "locate_deciles": bins_q, "voting_deciles": bins_r,
        }
        print(f"  [chr19 {locus}] reads={len(all_reads)} q_deciles={bins_q} v_deciles={bins_r}", flush=True)

    # Balanced HLA donor pool (667 NA12812 + 667 HG00096 + 666 NA06984 = 2,000 reads; plus all 15,108)
    hla_dir = V2 / "data/hla_balanced"
    hla_dir.mkdir(parents=True, exist_ok=True)
    rng_h = random.Random(20261214)
    bal_reads, all_hla_reads = [], []
    for donor, take_n in [("NA12812", 667), ("HG00096", 667), ("NA06984", 666)]:
        dr = load_fq_all([REP_DIR / f"{donor}/1.fq", REP_DIR / f"{donor}/2.fq"])
        all_hla_reads.extend(dr)
        dr_shuf = list(dr)
        rng_h.shuffle(dr_shuf)
        bal_reads.extend(dr_shuf[:take_n])
    rng_h.shuffle(bal_reads)
    bal_fq = hla_dir / "balanced_2000.fq"
    with bal_fq.open("w") as f:
        for h1, sq, ql in bal_reads:
            f.write(f"{h1}\n{sq}\n+\n{ql}\n")
    all_fq = hla_dir / "all_15108.fq"
    with all_fq.open("w") as f:
        for h1, sq, ql in all_hla_reads:
            f.write(f"{h1}\n{sq}\n+\n{ql}\n")
    print(f"  [HLA balanced] 2000={len(bal_reads)} all={len(all_hla_reads)}", flush=True)

    # MHC simulated holdout reads (2,000 x 150 bp, 0.1% sub, 50% RC, seed 20261214)
    mhc_fq = DATA_MHC / "holdout_2000.fq"
    if not mhc_fq.exists():
        h_recs = read_fa(DATA_MHC / "mhc_holdout.fa")
        rng_m = random.Random(20261214)
        with mhc_fq.open("w") as f:
            for i in range(2000):
                _, sq = h_recs[i % len(h_recs)]
                off = rng_m.randint(0, len(sq) - 150)
                rd = list(sq[off:off + 150])
                for j in range(150):
                    if rng_m.random() < 0.001:
                        rd[j] = rng_m.choice([b for b in "ACGT" if b != rd[j]])
                s = "".join(rd)
                if rng_m.random() < 0.5:
                    s = s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
                f.write(f"@mhc_r{i}\n{s}\n+\n{'I'*150}\n")

    # Run fixed k_decomp (asserts u_dir == t_dir!) across HLA, MHC (N=10, 50, 100), and shuffled chr19
    kd_out = {"hla": [], "mhc": [], "chr19_per_locus": {}, "chr19_pooled": []}
    hla_fa = UNIFIED / "HLA_inputs/ref.fa"
    for k in (15, 21, 31):
        txt = sp.check_output(["taskset", "-c", "0", str(K_DECOMP), str(hla_fa), str(k), "2000", str(bal_fq)], env=ENV, text=True)
        d = parse_kdecomp(txt)
        assert d["u_dir"] == d["t_dir"], f"HLA k={k} mismatch: {d}"
        kd_out["hla"].append(d)
        print(f"  [k_decomp HLA k={k}] occ_ratio={d['occ_ratio']:.2f}x solo={100*d['solo_share']:.2f}% work_ratio={d['work_ratio']:.2f}x (u_dir==t_dir={d['u_dir']})", flush=True)

    mhc_recs = read_fa(DATA_MHC / "mhc_panel.fa")
    w_kd = V2 / "work_kdecomp"
    w_kd.mkdir(parents=True, exist_ok=True)
    for N in (10, 50, 100):
        sub_fa = w_kd / f"mhc_N{N}.fa"
        write_fa(mhc_recs[:N], sub_fa)
        for k in (15, 21, 31):
            txt = sp.check_output(["taskset", "-c", "0", str(K_DECOMP), str(sub_fa), str(k), "2000", str(mhc_fq)], env=ENV, text=True)
            d = parse_kdecomp(txt)
            assert d["u_dir"] == d["t_dir"], f"MHC N={N} k={k} mismatch: {d}"
            d["N"] = N
            kd_out["mhc"].append(d)
            print(f"  [k_decomp MHC N={N} k={k}] occ_ratio={d['occ_ratio']:.2f}x solo={100*d['solo_share']:.1f}% work_ratio={d['work_ratio']:.2f}x (u_dir==t_dir={d['u_dir']})", flush=True)
        sub_fa.unlink()
    shutil.rmtree(w_kd, ignore_errors=True)

    for k in (15, 21, 31):
        u_occs = solo_est = c_orig = u_dir = u_def = t_dir = t_def = 0
        for row in freeze["rows"]:
            locus = row["locus"]
            l_dir = c19_dir / locus
            txt = sp.check_output(["taskset", "-c", "0", str(K_DECOMP), str(l_dir / "ref.fa"), str(k), "2000", str(l_dir / "voting_2000.fq")], env=ENV, text=True)
            d = parse_kdecomp(txt)
            assert d["u_dir"] == d["t_dir"], f"chr19 {locus} k={k} mismatch: {d}"
            kd_out["chr19_per_locus"].setdefault(locus, []).append(d)
            u_occs += d["pooled_u_occs"]; solo_est += d["solo_u_occs_est"]
            c_orig += d["clmt_origins"]
            u_dir += d["u_dir"]; u_def += d["u_def"]
            t_dir += d["t_dir"]; t_def += d["t_def"]
        assert u_dir == t_dir
        pooled = {
            "k": k, "pooled_u_occs": u_occs, "solo_u_occs_est": solo_est,
            "solo_share": solo_est / u_occs, "clmt_origins": c_orig,
            "occ_ratio": u_occs / c_orig, "u_dir": u_dir, "u_def": u_def,
            "u_rho": u_dir / u_def, "t_dir": t_dir, "t_def": t_def,
            "t_rho": t_dir / t_def, "work_ratio": u_def / t_def,
        }
        kd_out["chr19_pooled"].append(pooled)
        print(f"  [k_decomp chr19_shuffled k={k}] occ_ratio={pooled['occ_ratio']:.2f}x solo={100*pooled['solo_share']:.1f}% work_ratio={pooled['work_ratio']:.2f}x (u_dir==t_dir={u_dir})", flush=True)

    f_end = cpu_freq_khz()
    final_kd = {
        "governor": governor(), "freq_start_khz": f_start, "freq_end_khz": f_end,
        "chr19_shuffled_meta": chr19_meta,
        "hla_balanced_2000_sha256": sha256_file(bal_fq),
        "hla_all_15108_sha256": sha256_file(all_fq),
        "k_decomp": kd_out,
    }
    (RES / "k_decomp_verified.json").write_text(json.dumps(final_kd, indent=2) + "\n")
    print("Saved results/k_decomp_verified.json", flush=True)


if __name__ == "__main__":
    t0 = time.perf_counter()
    if "--part2b-only" not in sys.argv:
        run_part_2a_piscem()
    run_part_2b_shuffle_and_kdecomp()
    print(f"\nBLOCK 2 COMPLETE in {(time.perf_counter()-t0)/60:.1f} min.", flush=True)
