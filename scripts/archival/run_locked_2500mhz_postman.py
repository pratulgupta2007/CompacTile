#!/usr/bin/env python3
"""
Option B Unified Locked-2.50-GHz Benchmark Suite on bare-metal Postman.
- Locks all 8 cores to performance governor + intel_pstate/no_turbo=1 (flat 2.50 GHz).
- Restores powersave + no_turbo=0 unconditionally in finally:.
- Single frozen binary set (/tmp/locked_2500mhz/bin/*) + unmodified upstream T1K (/tmp/t1k_upstream).
- Resumable per-section JSON output (/tmp/locked_2500mhz/locked_2500mhz_suite.json).
"""
import glob, gzip, json, os, random, re, resource, shutil, struct, subprocess as sp, sys, time
from pathlib import Path

HOME = Path.home()
ROOT = Path("/tmp/locked_2500mhz")
BIN = ROOT / "bin"
IDX = ROOT / "indexes"
LINKS = ROOT / "move_links"
OUT_JSON = ROOT / "locked_2500mhz_suite.json"
V2 = HOME / "tesslocate_v2"

BENCH_CLADE = str(BIN / "bench_clade")
BENCH_MC = str(BIN / "bench_multicore_clade")
BENCH_V2 = str(V2 / "build/bench_v2")
HLA_GENO = str(BIN / "hla_vote_genotype")
MOVER_MOVE = str(BIN / "bench_mover_64")
MOVER_RLZSA = str(BIN / "bench_mover_64_rlzsa")
T1K_BIN = "/tmp/t1k_upstream"
T1K_REF = "/tmp/t1k_hla366/hlaidx/_dna_seq.fa"

HLA_REF = str(HOME / "postman_unified_20261213/HLA_inputs/ref.fa")
HLA_IDS = str(HOME / "postman_unified_20261213/HLA_inputs/ids")
HLA_NA11995_Q = str(HOME / "postman_unified_20261213/HLA_inputs/NA11995.queries")
HLA_50K_K15_Q = str(V2 / "work_v2/u1_k15/hla_50k_k15.q")
HLA_50K_K31_Q = str(V2 / "work_v2/u2_k31/HLA/donor_50k_k31.q")
HLA_FQ = str(V2 / "data/hla_balanced/balanced_2000.fq")
HLA_FLAT_K15 = str(V2 / "work_v2/u1_k15/HLA_clmt_v2.idx")
HLA_FLAT_K31 = str(V2 / "work_v2/u2_k31/HLA/clmt_k31.idx")
HLA_PF2_K15 = str(V2 / "cache_hla/pf2_dense")
HLA_PF2_K31 = str(V2 / "work_v2/u2_k31/HLA/pf2_dense_k31")
HLA_MOVE_MOVE = str(V2 / "cache_hla/move_move.idx")
HLA_MOVE_RLZSA = str(V2 / "cache_hla/move_rlzsa.idx")

MHC460_REF = str(V2 / "work_mhc/N460/ref.fa")
MHC460_FLAT_K15 = str(V2 / "work_v2/u1_k15/MHC_N460_clmt_v2.idx")
MHC460_FLAT_K31 = str(V2 / "work_v2/u2_k31/MHC_N460/clmt_k31.idx")
MHC460_PF2_K15 = str(V2 / "work_mhc/N460/pf2_dense")
MHC460_MOVE_MOVE = str(V2 / "work_mhc/N460/move_move.idx")
MHC460_MOVE_RLZSA = str(V2 / "work_mhc/N460/move_rlzsa.idx")
MHC_50K_K15_Q = str(V2 / "work_mhc/mhc_holdout_50k.queries")
MHC_50K_K31_Q = str(V2 / "work_v2/u2_k31/MHC_N460/donor_50k_k31.q")
MHC_FQ = str(V2 / "work_mhc/mhc_holdout_2k.fq")

MHC50_REF = str(V2 / "work_mhc/N50/ref.fa")
MHC50_FLAT_K15 = str(V2 / "work_v2/u1_k15/MHC_N50_clmt_v2.idx")
MHC50_PF2_K15 = str(V2 / "work_mhc/N50/pf2_dense")

MHC100_REF = str(V2 / "work_mhc/N100/ref.fa")
MHC100_FLAT_K31 = str(V2 / "work_v2/u2_k31/MHC_N100/clmt_k31.idx")
MHC100_PF2_K31 = str(V2 / "work_v2/u2_k31/MHC_N100/pf2_dense_k31")

CHR21_REF = str(V2 / "work_v2/chr21_full/chr21_N100.fa")
CHR21_50K_K31_Q = str(V2 / "work_v2/chr21_full/chr21_holdout_50k_k31.q")

ABS_K15_Q = str(V2 / "work_v2/u1_k15/absent_1m_k15.q")
ABS_K31_Q = str(V2 / "work_v2/u2_k31/absent_1m_k31.q")

ALIST = "/tmp/pilot_t3/Allelelist.txt"
DONORS_DIR = Path("/tmp/pilot_t3/donors_15")
CORE_DIR = HOME / "native_provider_replication_dec13"
CORE_TRUTH = {
    "NA12812": {"region": "EUR", "pop": "CEU", "HLA-A": ["HLA-A*02:01", "HLA-A*02:01"], "HLA-B": ["HLA-B*44:02", "HLA-B*44:02"], "HLA-C": ["HLA-C*05:01", "HLA-C*05:01"]},
    "HG00096": {"region": "EUR", "pop": "GBR", "HLA-A": ["HLA-A*01:01", "HLA-A*29:02"], "HLA-B": ["HLA-B*08:01", "HLA-B*44:03"], "HLA-C": ["HLA-C*07:01", "HLA-C*16:01"]},
    "NA06984": {"region": "EUR", "pop": "CEU", "HLA-A": ["HLA-A*01:01", "HLA-A*02:01"], "HLA-B": ["HLA-B*08:01", "HLA-B*57:01"], "HLA-C": ["HLA-C*06:02", "HLA-C*07:01"]},
}

def load_state():
    if OUT_JSON.exists():
        return json.loads(OUT_JSON.read_text())
    return {"meta": {"script": "run_locked_2500mhz_postman.py", "started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}}

def save_state(st):
    tmp = OUT_JSON.with_suffix(".tmp")
    tmp.write_text(json.dumps(st, indent=2))
    tmp.replace(OUT_JSON)

def read_cpu_state():
    freqs = []
    govs = set()
    for p in sorted(glob.glob("/sys/devices/system/cpu/cpu[0-9]*/cpufreq/scaling_cur_freq")):
        freqs.append(int(Path(p).read_text().strip()) / 1e6)
    for p in sorted(glob.glob("/sys/devices/system/cpu/cpu[0-9]*/cpufreq/scaling_governor")):
        govs.add(Path(p).read_text().strip())
    nt = Path("/sys/devices/system/cpu/intel_pstate/no_turbo").read_text().strip()
    return {"min_ghz": round(min(freqs), 4), "max_ghz": round(max(freqs), 4), "governors": sorted(govs), "no_turbo": int(nt)}

def lock_cpu():
    sp.run(["sudo", "-n", "sh", "-c",
            "echo 1 > /sys/devices/system/cpu/intel_pstate/no_turbo; "
            "for c in /sys/devices/system/cpu/cpu[0-9]*; do "
            "echo performance > \"$c/cpufreq/scaling_governor\"; "
            "echo 2500000 > \"$c/cpufreq/scaling_max_freq\"; "
            "echo 2500000 > \"$c/cpufreq/scaling_min_freq\"; "
            "done"],
           check=True)
    # Brief busy spin on cpu0 to verify active clock is flat 2.50 GHz
    t_end = time.perf_counter() + 0.25
    while time.perf_counter() < t_end:
        pass
    cs = read_cpu_state()
    print(f"[CPU LOCKED] {cs}", flush=True)
    assert cs["no_turbo"] == 1 and cs["governors"] == ["performance"], f"CPU lock failed: {cs}"
    assert 2.40 <= cs["max_ghz"] <= 2.60, f"Unexpected locked max freq: {cs}"
    return cs

def unlock_cpu():
    try:
        sp.run(["sudo", "-n", "sh", "-c",
                "echo 0 > /sys/devices/system/cpu/intel_pstate/no_turbo; "
                "for c in /sys/devices/system/cpu/cpu[0-9]*; do "
                "cat \"$c/cpufreq/cpuinfo_min_freq\" > \"$c/cpufreq/scaling_min_freq\"; "
                "cat \"$c/cpufreq/cpuinfo_max_freq\" > \"$c/cpufreq/scaling_max_freq\"; "
                "echo powersave > \"$c/cpufreq/scaling_governor\"; "
                "done"],
               check=True)
        time.sleep(0.2)
        print(f"[CPU RESTORED] {read_cpu_state()}", flush=True)
    except Exception as e:
        print(f"[WARN] CPU restore failed: {e}", flush=True)

def run_cmd(cmd, pin_core=0, measure_rss=False, cwd=None):
    full = []
    if pin_core is not None:
        full += ["taskset", "-c", str(pin_core)]
    full += cmd
    f_before = read_cpu_state()
    t0 = time.perf_counter()
    # Use Popen + wait4 via temporary files so pipes never deadlock AND we get exact per-child ru_maxrss!
    out_f = ROOT / "_cmd_stdout.tmp"
    err_f = ROOT / "_cmd_stderr.tmp"
    with open(out_f, "wb") as fo, open(err_f, "wb") as fe:
        proc = sp.Popen(full, cwd=cwd, stdout=fo, stderr=fe)
        _, status, rusage = os.wait4(proc.pid, 0)
    dt = time.perf_counter() - t0
    f_after = read_cpu_state()
    rc = os.waitstatus_to_exitcode(status)
    stdout = out_f.read_text(errors="replace")
    stderr = err_f.read_text(errors="replace")
    if rc != 0:
        print(f"CMD FAILED ({rc}): {' '.join(full)}\nSTDOUT:\n{stdout[-1500:]}\nSTDERR:\n{stderr[-1500:]}", flush=True)
        raise RuntimeError(f"Command failed: {' '.join(cmd[:4])}")
    rss_mib = round(rusage.ru_maxrss / 1024.0, 3) if measure_rss else None
    return {"stdout": stdout, "stderr": stderr, "wall_s": round(dt, 4), "maxrss_mib": rss_mib,
            "freq_before": f_before, "freq_after": f_after}

def parse_kv_line(line):
    d = {}
    for tok in line.strip().split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            if k == "digest":
                d[k] = v
                continue
            try:
                d[k] = int(v)
            except ValueError:
                try:
                    d[k] = float(v)
                except ValueError:
                    d[k] = v
    return d

def parse_clade_build(stdout):
    for line in stdout.splitlines():
        if line.startswith("CLADE_BUILD"):
            return parse_kv_line(line)
    raise RuntimeError(f"No CLADE_BUILD line in:\n{stdout[-500:]}")

def parse_locate(stdout):
    res = {"verify": {}, "tasks": {}}
    for line in stdout.splitlines():
        if line.startswith("LOCATE_VERIFY"):
            res["verify"] = parse_kv_line(line)
        elif line.startswith("LOCATE_SUMMARY"):
            d = parse_kv_line(line)
            res["tasks"].setdefault(d["task"], {})[d["arm"]] = {
                "median_s": d["median_s"], "ns_per_q": d["ns_per_q"]
            }
    return res

def parse_mover(stdout):
    res = {"load": {}, "tasks": {}}
    for line in stdout.splitlines():
        if line.startswith("MOVER64_LOAD"):
            res["load"] = parse_kv_line(line)
        elif line.startswith("MOVER64_BUILD"):
            res["build"] = parse_kv_line(line)
        elif line.startswith("MOVER64_SUMMARY") or line.startswith("MOVER64_TASK"):
            d = parse_kv_line(line)
            res["tasks"][d["task"]] = {
                "median_s": d["median_s"], "ns_per_q": d["ns_per_q"], "hits": d.get("hits", 0)
            }
    return res

def parse_voting(stdout):
    res = {"verify": "", "cap_stats": {}, "aggs": {}}
    for line in stdout.splitlines():
        if line.startswith("ELEMENTWISE_VERIFY"):
            res["verify"] = line.strip()
        elif line.startswith("SEED_CAP_STATS"):
            res["cap_stats"] = parse_kv_line(line)
        elif line.startswith("VOTE_SUMMARY"):
            d = parse_kv_line(line)
            res["aggs"].setdefault(d["agg"], {})[d["arm"]] = d
    return res

def parse_mc(stdout):
    rows = []
    for line in stdout.splitlines():
        if line.startswith("MC_SUMMARY") or ("threads=" in line and "arm=" in line):
            rows.append(parse_kv_line(line))
    return rows

def widen_bounds_link(src_idx, dst_name):
    LINKS.mkdir(parents=True, exist_ok=True)
    dst_idx = LINKS / dst_name
    if not dst_idx.exists():
        os.symlink(src_idx, dst_idx)
    dst_b64 = Path(str(dst_idx) + ".bounds64")
    if not dst_b64.exists():
        b32 = Path(str(src_idx) + ".bounds").read_bytes()
        vals = struct.unpack(f"<{len(b32)//4}I", b32)
        dst_b64.write_bytes(struct.pack(f"<{len(vals)}Q", *vals))
    return str(dst_idx)

def revcomp(s):
    return s.translate(str.maketrans("ACGTacgtNn", "TGCAtgcaNn"))[::-1]

def prep_chr15q13():
    d = ROOT / "chr15q13_inv"
    nat = d / "native.fa"
    maj = d / "maj.fa"
    q15 = d / "holdout_50k_k15.q"
    q31 = d / "holdout_50k_k31.q"
    if not nat.exists():
        with gzip.open(d / "native.fa.gz", "rb") as fi, open(nat, "wb") as fo:
            shutil.copyfileobj(fi, fo)
    if not maj.exists() or not q15.exists() or not q31.exists():
        recs = []
        hdr, chunks = None, []
        with open(nat) as f:
            for line in f:
                line = line.strip()
                if not line: continue
                if line.startswith(">"):
                    if hdr is not None: recs.append((hdr, "".join(chunks).upper()))
                    hdr, chunks = line, []
                else:
                    chunks.append(line)
        if hdr is not None: recs.append((hdr, "".join(chunks).upper()))
        # Reference 15-mers from record 0 (subsampled every 25 bp)
        ref0 = recs[0][1]
        ref_set = set()
        for i in range(0, len(ref0) - 15, 25):
            km = ref0[i:i+15]
            if "N" not in km: ref_set.add(km)
        flipped = 0
        with open(maj, "w") as fm:
            for idx_r, (h, seq) in enumerate(recs):
                if idx_r == 0:
                    fm.write(f"{h}\n{seq}\n")
                    continue
                fwd_m = rev_m = 0
                step = max(25, len(seq) // 4000)
                for i in range(0, len(seq) - 15, step):
                    km = seq[i:i+15]
                    if "N" in km: continue
                    if km in ref_set: fwd_m += 1
                    if revcomp(km) in ref_set: rev_m += 1
                if rev_m > fwd_m:
                    seq = revcomp(seq)
                    flipped += 1
                fm.write(f"{h}\n{seq}\n")
        # Sample 50,000 k=15 and k=31 queries across haplotypes
        rng = random.Random(20261215)
        for klen, qpath in [(15, q15), (31, q31)]:
            qs = []
            while len(qs) < 50000:
                _, s = recs[rng.randrange(len(recs))]
                if len(s) <= klen: continue
                p = rng.randrange(len(s) - klen)
                km = s[p:p+klen]
                if set(km) <= {"A", "C", "G", "T"}:
                    qs.append(km)
            qpath.write_text("\n".join(qs) + "\n")
        (d / "prep_stats.json").write_text(json.dumps({
            "n_haplotypes": len(recs),
            "total_bp": sum(len(s) for _, s in recs),
            "maj_flipped_haps": flipped
        }, indent=2))
    return str(nat), str(maj), str(q15), str(q31), json.loads((d / "prep_stats.json").read_text())

def score_calls(calls_dict, truth_dict):
    tot = 0; cor = 0; details = {}
    for g in ["HLA-A", "HLA-B", "HLA-C"]:
        t = sorted(truth_dict[g])
        p = sorted(calls_dict.get(g, ["NONE", "NONE"]))
        # Match diploid pair (order-invariant)
        rem = list(t)
        hits = 0
        for a in p:
            if a in rem:
                rem.remove(a)
                hits += 1
        tot += 2; cor += hits
        details[g] = {"pred": p, "truth": t, "correct": hits}
    return cor, tot, details

def parse_geno_out(stdout):
    res = {}
    calls = {}
    for line in stdout.splitlines():
        if line.startswith("GENOTYPE_RESULT"):
            res = parse_kv_line(line)
        elif line.strip().startswith("CALL HLA-"):
            m = re.match(r"\s*CALL\s+(HLA-[ABC]):\s+(\S+)\s+(\S+)", line)
            if m:
                calls[m.group(1)] = [m.group(2), m.group(3)]
    res["calls"] = calls
    return res

def norm_2f(allele_str):
    # Pick first allele from comma-separated ambiguity list, normalize to 2 fields (HLA-X*AA:BB)
    tok = allele_str.split(",")[0].strip()
    if tok in (".", "", "NONE"):
        return None
    parts = tok.split(":")
    if len(parts) >= 2:
        return ":".join(parts[:2])
    return tok

def parse_t1k_tsv(tsv_path):
    calls = {}
    for line in Path(tsv_path).read_text().splitlines():
        cols = line.strip().split("\t")
        if len(cols) >= 7 and cols[0] in ("HLA-A", "HLA-B", "HLA-C"):
            g = cols[0]
            a1 = norm_2f(cols[2])
            a2 = norm_2f(cols[5]) if int(cols[1]) >= 2 and cols[5] != "." else a1
            calls[g] = [a1 or "NONE", a2 or a1 or "NONE"]
    return calls

def main():
    IDX.mkdir(parents=True, exist_ok=True)
    st = load_state()

    print("=== PREP (unlocked) ===", flush=True)
    hla_mm = widen_bounds_link(HLA_MOVE_MOVE, "hla_move_move.idx")
    hla_mr = widen_bounds_link(HLA_MOVE_RLZSA, "hla_move_rlzsa.idx")
    mhc_mm = widen_bounds_link(MHC460_MOVE_MOVE, "mhc460_move_move.idx")
    mhc_mr = widen_bounds_link(MHC460_MOVE_RLZSA, "mhc460_move_rlzsa.idx")
    c15_nat, c15_maj, c15_q15, c15_q31, c15_prep = prep_chr15q13()
    st["chr15q13_prep"] = c15_prep
    save_state(st)

    try:
        st["meta"]["cpu_lock_start"] = lock_cpu()
        save_state(st)

        # ==================== PART 0: SINGLE-BINARY BUILDS AT 2.50 GHZ ====================
        b = st.setdefault("part0_builds", {})
        tlv4_specs = [
            ("HLA_k15", "clmt", str(IDX / "hla_k15.tlv4"), HLA_REF, "15", "4", "23"),
            ("HLA_k31", "clmt", str(IDX / "hla_k31.tlv4"), HLA_REF, "31", "13", "23"),
            ("MHC_N50_k15", "clmt", str(IDX / "mhc_N50_k15.tlv4"), MHC50_REF, "15", "4", "23"),
            ("MHC_N100_k31", "clmt", str(IDX / "mhc_N100_k31.tlv4"), MHC100_REF, "31", "13", "23"),
            ("MHC_N460_k15", "clmt", str(IDX / "mhc_N460_k15.tlv4"), MHC460_REF, "15", "4", "23"),
            ("MHC_N460_k31", "clmt", str(IDX / "mhc_N460_k31.tlv4"), MHC460_REF, "31", "13", "23"),
            ("chr21_N100_k31", "clmt", str(IDX / "chr21_N100_k31.tlv4"), CHR21_REF, "31", "13", "23"),
        ]
        for name, mode, outp, refp, k, w, param in tlv4_specs:
            if name not in b or not Path(outp).exists():
                print(f"[BUILD] {name}...", flush=True)
                r = run_cmd([BENCH_CLADE, "build", mode, outp, refp, k, w, param, "4096", "1"], pin_core=0, measure_rss=True)
                d = parse_clade_build(r["stdout"])
                d["wall_s"] = r["wall_s"]; d["build_rss_mib"] = r["maxrss_mib"]
                d["freq"] = [r["freq_before"]["min_ghz"], r["freq_after"]["max_ghz"]]
                b[name] = d
                save_state(st)
                print(f"  -> {d['bytes_mib']} MiB in {d['total_build_s']}s (RSS {d['build_rss_mib']} MiB)", flush=True)

        # chr21 flat + Move-r (locate-move and locate-rlzsa)
        chr21_flat = str(IDX / "chr21_N100_k31.idx")
        if "chr21_N100_flat_k31" not in b or not Path(chr21_flat).exists():
            print("[BUILD] chr21_N100_flat_k31...", flush=True)
            r = run_cmd([BENCH_V2, "build", "clmt", chr21_flat, CHR21_REF, "31", "13", "23"], pin_core=0, measure_rss=True)
            b["chr21_N100_flat_k31"] = {"wall_s": r["wall_s"], "build_rss_mib": r["maxrss_mib"],
                                        "bytes": os.path.getsize(chr21_flat),
                                        "bytes_mib": round(os.path.getsize(chr21_flat) / 1048576.0, 4),
                                        "stdout": r["stdout"].strip()}
            save_state(st)
            print(f"  -> {b['chr21_N100_flat_k31']['bytes_mib']} MiB in {r['wall_s']}s", flush=True)

        chr21_mm = str(IDX / "chr21_move_move.idx")
        if "chr21_move_move" not in b or not Path(chr21_mm).exists():
            print("[BUILD] chr21_move_move...", flush=True)
            r = run_cmd([MOVER_MOVE, "build", chr21_mm, CHR21_REF], pin_core=0, measure_rss=True)
            d = parse_mover(r["stdout"])["build"]
            d["build_rss_mib"] = r["maxrss_mib"]; d["freq"] = [r["freq_before"]["min_ghz"], r["freq_after"]["max_ghz"]]
            b["chr21_move_move"] = d
            save_state(st)
            print(f"  -> {d['bytes_mib']} MiB in {d['build_s']}s", flush=True)

        chr21_mr = str(IDX / "chr21_move_rlzsa.idx")
        if "chr21_move_rlzsa" not in b or not Path(chr21_mr).exists():
            print("[BUILD] chr21_move_rlzsa...", flush=True)
            r = run_cmd([MOVER_RLZSA, "build", chr21_mr, CHR21_REF], pin_core=0, measure_rss=True)
            d = parse_mover(r["stdout"])["build"]
            d["build_rss_mib"] = r["maxrss_mib"]; d["freq"] = [r["freq_before"]["min_ghz"], r["freq_after"]["max_ghz"]]
            b["chr21_move_rlzsa"] = d
            save_state(st)
            print(f"  -> {d['bytes_mib']} MiB in {d['build_s']}s", flush=True)

        # ==================== PART 1: TABLE 2 & TABLE S4B CO-ROTATED LOCATE ====================
        p1 = st.setdefault("part1_table2_locate", {})
        loc_jobs = [
            ("HLA_k15_NA11995", str(IDX / "hla_k15.tlv4"), HLA_FLAT_K15, HLA_PF2_K15, "15", HLA_NA11995_Q, ABS_K15_Q, hla_mm, hla_mr),
            ("HLA_k15_50k",     str(IDX / "hla_k15.tlv4"), HLA_FLAT_K15, HLA_PF2_K15, "15", HLA_50K_K15_Q, ABS_K15_Q, hla_mm, hla_mr),
            ("HLA_k31_50k",     str(IDX / "hla_k31.tlv4"), HLA_FLAT_K31, HLA_PF2_K31, "31", HLA_50K_K31_Q, ABS_K31_Q, hla_mm, hla_mr),
            ("MHC_N460_k15_50k", str(IDX / "mhc_N460_k15.tlv4"), MHC460_FLAT_K15, MHC460_PF2_K15, "15", MHC_50K_K15_Q, ABS_K15_Q, mhc_mm, mhc_mr),
            ("MHC_N460_k31_50k", str(IDX / "mhc_N460_k31.tlv4"), MHC460_FLAT_K31, "none", "31", MHC_50K_K31_Q, ABS_K31_Q, mhc_mm, mhc_mr),
            ("chr21_N100_k31_50k", str(IDX / "chr21_N100_k31.tlv4"), chr21_flat, "none", "31", CHR21_50K_K31_Q, ABS_K31_Q, chr21_mm, chr21_mr),
        ]
        for name, cl_p, fl_p, pf_p, k, qp, absp, mm_p, mr_p in loc_jobs:
            if name not in p1:
                print(f"[PART 1 LOCATE] {name}...", flush=True)
                rc = run_cmd([BENCH_CLADE, "locate", cl_p, fl_p, pf_p, k, "3", qp, absp], pin_core=0)
                rm = run_cmd([MOVER_MOVE, "query", mm_p, qp, absp, "3"], pin_core=0, measure_rss=True)
                rr = run_cmd([MOVER_RLZSA, "query", mr_p, qp, absp, "3"], pin_core=0, measure_rss=True)
                cl_d = parse_locate(rc["stdout"])
                mm_d = parse_mover(rm["stdout"]); mm_d["peak_rss_mib"] = rm["maxrss_mib"]
                mr_d = parse_mover(rr["stdout"]); mr_d["peak_rss_mib"] = rr["maxrss_mib"]
                # Cross-check exact total hits across CLMT_clade, Move-r move, Move-r rlzsa!
                cl_hits = cl_d["verify"]["total_hits"]
                assert mm_d["tasks"]["locate_sorted"]["hits"] == cl_hits, f"Hit mismatch MM on {name}: {mm_d['tasks']['locate_sorted']['hits']} vs {cl_hits}"
                assert mr_d["tasks"]["locate_sorted"]["hits"] == cl_hits, f"Hit mismatch MR on {name}: {mr_d['tasks']['locate_sorted']['hits']} vs {cl_hits}"
                p1[name] = {"clade_flat_pf2": cl_d, "move_move": mm_d, "move_rlzsa": mr_d,
                            "freq": [rc["freq_before"]["min_ghz"], rr["freq_after"]["max_ghz"]]}
                save_state(st)
                print(f"  -> VERIFIED hits={cl_hits} CLMT={cl_d['tasks']['locate_sorted']['CLMT_clade']['median_s']}s "
                      f"MM={mm_d['tasks']['locate_sorted']['median_s']}s MR={mr_d['tasks']['locate_sorted']['median_s']}s", flush=True)

        # Standalone RSS checks (decoded & packed)
        rss_d = st.setdefault("part1_rss", {})
        rss_jobs = [
            ("HLA_k15_clade_dec", "clade", str(IDX / "hla_k15.tlv4"), "15", HLA_50K_K15_Q, []),
            ("HLA_k15_clade_pak", "clade", str(IDX / "hla_k15.tlv4"), "15", HLA_50K_K15_Q, ["--packed"]),
            ("MHC_N460_k15_clade_dec", "clade", str(IDX / "mhc_N460_k15.tlv4"), "15", MHC_50K_K15_Q, []),
            ("MHC_N460_k15_clade_pak", "clade", str(IDX / "mhc_N460_k15.tlv4"), "15", MHC_50K_K15_Q, ["--packed"]),
            ("chr21_k31_clade_dec", "clade", str(IDX / "chr21_N100_k31.tlv4"), "31", CHR21_50K_K31_Q, []),
            ("chr21_k31_clade_pak", "clade", str(IDX / "chr21_N100_k31.tlv4"), "31", CHR21_50K_K31_Q, ["--packed"]),
        ]
        for rname, arm, ip, k, qp, extra in rss_jobs:
            if rname not in rss_d:
                r = run_cmd([BENCH_CLADE, "rss", arm, ip, k, qp] + extra, pin_core=0, measure_rss=True)
                for line in r["stdout"].splitlines():
                    if line.startswith("RSS_RUN"):
                        d = parse_kv_line(line)
                        d["peak_rss_mib"] = r["maxrss_mib"]
                        rss_d[rname] = d
                save_state(st)

        # ==================== PART 2: TABLE 3 VOTING & 1/4/8-THREAD MHC LOCATE ====================
        p2 = st.setdefault("part2_voting", {})
        vote_jobs = [
            ("HLA_k15_s1_none",     str(IDX / "hla_k15.tlv4"),      HLA_FLAT_K15,    HLA_PF2_K15,    "15", "1",  "2000", HLA_FQ, None),
            ("HLA_k15_s4_none",     str(IDX / "hla_k15.tlv4"),      HLA_FLAT_K15,    HLA_PF2_K15,    "15", "4",  "2000", HLA_FQ, None),
            ("HLA_k15_s1_cap5000",  str(IDX / "hla_k15.tlv4"),      HLA_FLAT_K15,    HLA_PF2_K15,    "15", "1",  "2000", HLA_FQ, "5000"),
            ("HLA_k15_s1_cap1000",  str(IDX / "hla_k15.tlv4"),      HLA_FLAT_K15,    HLA_PF2_K15,    "15", "1",  "2000", HLA_FQ, "1000"),
            ("HLA_k31_s1_none",     str(IDX / "hla_k31.tlv4"),      HLA_FLAT_K31,    HLA_PF2_K31,    "31", "1",  "2000", HLA_FQ, None),
            ("HLA_k31_s1_cap5000",  str(IDX / "hla_k31.tlv4"),      HLA_FLAT_K31,    HLA_PF2_K31,    "31", "1",  "2000", HLA_FQ, "5000"),
            ("HLA_k31_s1_cap1000",  str(IDX / "hla_k31.tlv4"),      HLA_FLAT_K31,    HLA_PF2_K31,    "31", "1",  "2000", HLA_FQ, "1000"),
            ("MHC_N50_k15_s1_none", str(IDX / "mhc_N50_k15.tlv4"),  MHC50_FLAT_K15,  MHC50_PF2_K15,  "15", "1",  "2000", MHC_FQ, None),
            ("MHC_N50_k15_s1_2xN",  str(IDX / "mhc_N50_k15.tlv4"),  MHC50_FLAT_K15,  MHC50_PF2_K15,  "15", "1",  "2000", MHC_FQ, "100"),
            ("MHC_N100_k31_s1_none",str(IDX / "mhc_N100_k31.tlv4"), MHC100_FLAT_K31, MHC100_PF2_K31, "31", "1",  "2000", MHC_FQ, None),
            ("MHC_N100_k31_s1_2xN", str(IDX / "mhc_N100_k31.tlv4"), MHC100_FLAT_K31, MHC100_PF2_K31, "31", "1",  "2000", MHC_FQ, "200"),
            ("MHC_N460_k15_s1_none",str(IDX / "mhc_N460_k15.tlv4"), MHC460_FLAT_K15, MHC460_PF2_K15, "15", "1",  "2000", MHC_FQ, None),
            ("MHC_N460_k15_s1_2xN", str(IDX / "mhc_N460_k15.tlv4"), MHC460_FLAT_K15, MHC460_PF2_K15, "15", "1",  "2000", MHC_FQ, "920"),
        ]
        for vname, cl_p, fl_p, pf_p, k, step, mr, fq, cap in vote_jobs:
            if vname not in p2:
                print(f"[PART 2 VOTE] {vname}...", flush=True)
                cmd = [BENCH_CLADE, "voting", cl_p, fl_p, pf_p, k, step, mr, "3", fq]
                if cap is not None:
                    cmd += ["--seed-cap", cap]
                r = run_cmd(cmd, pin_core=0)
                vd = parse_voting(r["stdout"])
                vd["freq"] = [r["freq_before"]["min_ghz"], r["freq_after"]["max_ghz"]]
                # Compute best-aggregator speedup CLMT_clade vs PF2_unitig_chain
                best_cl = min(vd["aggs"][a]["CLMT_clade"]["median_s"] for a in vd["aggs"])
                best_pf = min(vd["aggs"][a]["PF2_unitig_chain"]["median_s"] for a in vd["aggs"])
                vd["best_clade_s"] = best_cl
                vd["best_pf2_s"] = best_pf
                vd["speedup_pf2_over_clade"] = round(best_pf / best_cl, 4)
                p2[vname] = vd
                save_state(st)
                print(f"  -> CLMT={best_cl:.4f}s vs PF2={best_pf:.4f}s ({vd['speedup_pf2_over_clade']:.2f}x)", flush=True)

        if "part2_multicore_mhc460_k15" not in st:
            print("[PART 2 MULTICORE] MHC N=460 k=15 (1/4/8 threads at locked 2.50 GHz)...", flush=True)
            r = run_cmd([BENCH_MC, str(IDX / "mhc_N460_k15.tlv4"), MHC460_FLAT_K15, MHC460_PF2_K15, "15", MHC_50K_K15_Q, ABS_K15_Q, "3"], pin_core=None)
            st["part2_multicore_mhc460_k15"] = {
                "raw": r["stdout"],
                "rows": parse_mc(r["stdout"]),
                "freq": [r["freq_before"]["min_ghz"], r["freq_after"]["max_ghz"]],
            }
            save_state(st)
            print("  -> Multicore done.", flush=True)

        # ==================== PART 3: INTERLEAVED 15-DONOR GENOTYPING + UPSTREAM T1K ====================
        p3 = st.setdefault("part3_hla_15donors", {})
        truth_all = dict(CORE_TRUTH)
        truth_all.update(json.loads((DONORS_DIR / "donors_15_truth.json").read_text()))
        donor_list = ["NA12812", "HG00096", "NA06984"] + sorted([k for k in truth_all if k not in CORE_TRUTH])

        rng = random.Random(20261215)
        for donor in donor_list:
            if donor in p3 and "done_tess_pf2" in p3[donor]:
                continue
            drec = p3.setdefault(donor, {"truth": truth_all[donor], "runs": {}})
            if donor in CORE_TRUTH:
                r1 = str(CORE_DIR / donor / "1.fq")
                r2 = str(CORE_DIR / donor / "2.fq")
            else:
                r1 = str(DONORS_DIR / donor / "1.fq")
                r2 = str(DONORS_DIR / donor / "2.fq")
            arms = [
                ("clade_k15", "clade", str(IDX / "hla_k15.tlv4"), "15", "4"),
                ("pf2_k15",   "pf2",   HLA_PF2_K15,               "15", "4"),
                ("clade_k31", "clade", str(IDX / "hla_k31.tlv4"), "31", "13"),
                ("pf2_k31",   "pf2",   HLA_PF2_K31,               "31", "13"),
            ]
            if donor in CORE_TRUTH:
                arms.append(("move_rlz_k15", "move_rlz", HLA_MOVE_RLZSA, "15", "4"))
            rng.shuffle(arms)
            drec["arm_order"] = [a[0] for a in arms]
            print(f"[PART 3 GENO] {donor} order={drec['arm_order']}...", flush=True)
            for aname, mode, ip, k, w in arms:
                r = run_cmd([HLA_GENO, mode, ip, HLA_REF, HLA_IDS, ALIST, r1, r2, k, w, "0"], pin_core=0)
                gd = parse_geno_out(r["stdout"])
                cor, tot, det = score_calls(gd["calls"], truth_all[donor])
                gd["correct"] = cor; gd["total"] = tot; gd["gene_details"] = det
                gd["freq"] = [r["freq_before"]["min_ghz"], r["freq_after"]["max_ghz"]]
                drec["runs"][aname] = gd
            # Verify exact assignment digest parity at k=15 and k=31!
            assert drec["runs"]["clade_k15"]["digest"] == drec["runs"]["pf2_k15"]["digest"], f"Digest mismatch k15 on {donor}"
            assert drec["runs"]["clade_k31"]["digest"] == drec["runs"]["pf2_k31"]["digest"], f"Digest mismatch k31 on {donor}"
            if "move_rlz_k15" in drec["runs"]:
                assert drec["runs"]["clade_k15"]["digest"] == drec["runs"]["move_rlz_k15"]["digest"], f"Digest mismatch move on {donor}"
            drec["done_tess_pf2"] = True
            save_state(st)
            print(f"  -> {donor}: k15 CLMT={drec['runs']['clade_k15']['total_s']}s PF2={drec['runs']['pf2_k15']['total_s']}s "
                  f"acc={drec['runs']['clade_k15']['correct']}/6", flush=True)

        # Upstream T1K anchor: -t 1 on 3 core donors (locked 2.50 GHz single-core runtime+RSS), -t 8 on all 15 donors (accuracy+8t runtime+RSS)
        t1k_d = st.setdefault("part3_t1k_upstream", {"t1_core3": {}, "t8_all15": {}})
        t1k_work = ROOT / "t1k_runs"
        t1k_work.mkdir(parents=True, exist_ok=True)
        for donor in ["NA12812", "HG00096", "NA06984"]:
            if donor not in t1k_d["t1_core3"]:
                r1 = str(CORE_DIR / donor / "1.fq")
                r2 = str(CORE_DIR / donor / "2.fq")
                pref = str(t1k_work / f"{donor}_t1")
                print(f"[PART 3 T1K -t 1] {donor}...", flush=True)
                r = run_cmd([T1K_BIN, "-t", "1", "-f", T1K_REF, "--relaxIntronAlign", "-1", r1, "-2", r2, "-o", pref],
                            pin_core=0, measure_rss=True)
                calls = parse_t1k_tsv(pref + "_genotype.tsv")
                cor, tot, det = score_calls(calls, truth_all[donor])
                t1k_d["t1_core3"][donor] = {
                    "wall_s": r["wall_s"], "peak_rss_mib": r["maxrss_mib"],
                    "calls": calls, "correct": cor, "total": tot, "gene_details": det,
                    "freq": [r["freq_before"]["min_ghz"], r["freq_after"]["max_ghz"]],
                }
                save_state(st)
                print(f"  -> T1K -t1 {donor}: {r['wall_s']}s, RSS={r['maxrss_mib']} MiB, acc={cor}/6", flush=True)

        for donor in donor_list:
            if donor not in t1k_d["t8_all15"]:
                r1 = str((CORE_DIR if donor in CORE_TRUTH else DONORS_DIR) / donor / "1.fq")
                r2 = str((CORE_DIR if donor in CORE_TRUTH else DONORS_DIR) / donor / "2.fq")
                pref = str(t1k_work / f"{donor}_t8")
                print(f"[PART 3 T1K -t 8] {donor}...", flush=True)
                r = run_cmd([T1K_BIN, "-t", "8", "-f", T1K_REF, "--relaxIntronAlign", "-1", r1, "-2", r2, "-o", pref],
                            pin_core=None, measure_rss=True)
                calls = parse_t1k_tsv(pref + "_genotype.tsv")
                cor, tot, det = score_calls(calls, truth_all[donor])
                t1k_d["t8_all15"][donor] = {
                    "wall_s": r["wall_s"], "peak_rss_mib": r["maxrss_mib"],
                    "calls": calls, "correct": cor, "total": tot, "gene_details": det,
                    "freq": [r["freq_before"]["min_ghz"], r["freq_after"]["max_ghz"]],
                }
                save_state(st)
                print(f"  -> T1K -t8 {donor}: {r['wall_s']}s, RSS={r['maxrss_mib']} MiB, acc={cor}/6", flush=True)

        # ==================== PART 4: HELD-OUT REAL INVERSION LOCUS chr15q13.3 ====================
        p4 = st.setdefault("part4_heldout_chr15q13_inv", {})
        inv_builds = [
            ("CLMT_clade_nat_k15", "clmt", str(IDX / "c15_clmt_nat_k15.tlv4"), c15_nat, "15", "4", "23"),
            ("CDC_clade_nat_k15",  "cdc",  str(IDX / "c15_cdc_nat_k15.tlv4"),  c15_nat, "15", "4", "32"),
            ("CDC_clade_maj_k15",  "cdc",  str(IDX / "c15_cdc_maj_k15.tlv4"),  c15_maj, "15", "4", "32"),
            ("CLMT_clade_nat_k31", "clmt", str(IDX / "c15_clmt_nat_k31.tlv4"), c15_nat, "31", "13", "23"),
            ("CDC_clade_nat_k31",  "cdc",  str(IDX / "c15_cdc_nat_k31.tlv4"),  c15_nat, "31", "13", "32"),
            ("CDC_clade_maj_k31",  "cdc",  str(IDX / "c15_cdc_maj_k31.tlv4"),  c15_maj, "31", "13", "32"),
        ]
        for name, mode, outp, refp, k, w, param in inv_builds:
            if name not in p4:
                print(f"[PART 4 INV BUILD] {name}...", flush=True)
                r = run_cmd([BENCH_CLADE, "build", mode, outp, refp, k, w, param, "4096", "1"], pin_core=0, measure_rss=True)
                d = parse_clade_build(r["stdout"])
                d["build_rss_mib"] = r["maxrss_mib"]
                p4[name] = d
                save_state(st)
                print(f"  -> {name}: {d['bytes_mib']} MiB (clusters={d['n_clusters']}, tiles={d['tiles']})", flush=True)

        # Flat builds for exact Locate verify + Move-r locate-move on chr15q13.3 native
        c15_fl15 = str(IDX / "c15_clmt_nat_k15.idx")
        c15_fl31 = str(IDX / "c15_clmt_nat_k31.idx")
        if "CLMT_flat_nat_k15" not in p4:
            r = run_cmd([BENCH_V2, "build", "clmt", c15_fl15, c15_nat, "15", "4", "23"], pin_core=0, measure_rss=True)
            p4["CLMT_flat_nat_k15"] = {"bytes": os.path.getsize(c15_fl15), "bytes_mib": round(os.path.getsize(c15_fl15)/1048576.0, 4), "wall_s": r["wall_s"]}
            save_state(st)
        if "CLMT_flat_nat_k31" not in p4:
            r = run_cmd([BENCH_V2, "build", "clmt", c15_fl31, c15_nat, "31", "13", "23"], pin_core=0, measure_rss=True)
            p4["CLMT_flat_nat_k31"] = {"bytes": os.path.getsize(c15_fl31), "bytes_mib": round(os.path.getsize(c15_fl31)/1048576.0, 4), "wall_s": r["wall_s"]}
            save_state(st)

        c15_mm = str(IDX / "c15_move_move.idx")
        if "Move_r_move" not in p4:
            print("[PART 4 INV] Move-r locate-move build...", flush=True)
            r = run_cmd([MOVER_MOVE, "build", c15_mm, c15_nat], pin_core=0, measure_rss=True)
            d = parse_mover(r["stdout"])["build"]; d["build_rss_mib"] = r["maxrss_mib"]
            p4["Move_r_move"] = d
            save_state(st)
            print(f"  -> Move-r: {d['bytes_mib']} MiB in {d['build_s']}s", flush=True)

        for k, cl_p, fl_p, qp in [("15", str(IDX / "c15_clmt_nat_k15.tlv4"), c15_fl15, c15_q15),
                                  ("31", str(IDX / "c15_clmt_nat_k31.tlv4"), c15_fl31, c15_q31)]:
            key = f"locate_verify_k{k}"
            if key not in p4:
                print(f"[PART 4 INV VERIFY] k={k}...", flush=True)
                rc = run_cmd([BENCH_CLADE, "locate", cl_p, fl_p, "none", k, "3", qp, "none"], pin_core=0)
                rm = run_cmd([MOVER_MOVE, "query", c15_mm, qp, "none", "3"], pin_core=0, measure_rss=True)
                cd = parse_locate(rc["stdout"]); md = parse_mover(rm["stdout"])
                assert cd["verify"]["total_hits"] == md["tasks"]["locate_sorted"]["hits"], f"Hit mismatch chr15 k={k}"
                p4[key] = {"clade_flat": cd, "move_move": md}
                save_state(st)
                print(f"  -> VERIFIED chr15q13.3 k={k}: hits={cd['verify']['total_hits']} "
                      f"CLMT={cd['tasks']['locate_sorted']['CLMT_clade']['median_s']}s MM={md['tasks']['locate_sorted']['median_s']}s", flush=True)

        st["meta"]["completed_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
        st["meta"]["cpu_lock_end"] = read_cpu_state()
        save_state(st)
        print("=== ALL PARTS COMPLETE ===", flush=True)
    finally:
        unlock_cpu()

if __name__ == "__main__":
    main()
