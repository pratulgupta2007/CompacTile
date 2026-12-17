#!/usr/bin/env python3
"""
Unified Locked-2.50-GHz Fair Benchmark Suite on bare-metal Postman (Tests 1 + 2 + 4).
- Hardware-locked flat 2.50 GHz (performance governor + intel_pstate/no_turbo=1), restored in finally:.
- Single audited codebase (/tmp/locked_2500mhz/bin_fair/*):
    * Audited clade_origins.hpp & index_v2.hpp (UB-free 64-bit zigzag/unsigned pos_rc, sorted anchor_mean, modal cluster)
    * Native Rocket Lake (-C target-cpu=native) 2-bit u64 Pufferfish2 FFI + live out_occ cap + direct streaming
    * Zero-bloat Move-r (locate-move & locate-rlzsa) with standalone 50k-only RSS + hit_digest
    * VLBT sr-index (valid areas, Diaz-Dominguez & Makinen 2026, b=4096, s=4 & s=16) with standalone 50k RSS + hit_digest
    * Persistent std::barrier pinned multicore pool (1/4/8t)
    * Pre-filtered identical absent query sets per panel
- Resumable JSON output: /tmp/locked_2500mhz/final_fair_2500mhz_suite.json
"""
import glob, gzip, json, os, random, re, shutil, struct, subprocess as sp, sys, time
from pathlib import Path

HOME = Path.home()
ROOT = Path("/tmp/locked_2500mhz")
BIN = ROOT / "bin_fair"
IDX = ROOT / "indexes_fair"
ABS_CLEAN = ROOT / "abs_clean_fair"
OUT_JSON = ROOT / "final_fair_2500mhz_suite.json"
V2 = HOME / "tesslocate_v2"

BENCH_CLADE = str(BIN / "bench_clade")
BENCH_MC = str(BIN / "bench_multicore_clade")
BENCH_V2 = str(BIN / "bench_v2")
HLA_GENO = str(BIN / "hla_vote_genotype")
MOVER_MOVE = str(BIN / "bench_mover_64")
MOVER_RLZSA = str(BIN / "bench_mover_64_rlzsa")
VLBT_BIN = str(BIN / "bench_vlbt")
PISCEM_BIN = str(V2 / "build/piscem")
PF2_CLI = str(HOME / "postman_unified_20261213/bin/pufferfish")

HLA_REF = str(HOME / "postman_unified_20261213/HLA_inputs/ref.fa")
HLA_IDS = str(HOME / "postman_unified_20261213/HLA_inputs/ids")
HLA_NA11995_Q = str(HOME / "postman_unified_20261213/HLA_inputs/NA11995.queries")
HLA_50K_K15_Q = str(V2 / "work_v2/u1_k15/hla_50k_k15.q")
HLA_50K_K31_Q = str(V2 / "work_v2/u2_k31/HLA/donor_50k_k31.q")
HLA_FQ = str(V2 / "data/hla_balanced/balanced_2000.fq")
HLA_PF2_K15 = str(V2 / "cache_hla/pf2_dense")
HLA_PF2_K31 = str(V2 / "work_v2/u2_k31/HLA/pf2_dense_k31")

MHC460_REF = str(V2 / "work_mhc/N460/ref.fa")
MHC460_PF2_K15 = str(V2 / "work_mhc/N460/pf2_dense")
MHC_50K_K15_Q = str(V2 / "work_mhc/mhc_holdout_50k.queries")
MHC_50K_K31_Q = str(V2 / "work_v2/u2_k31/MHC_N460/donor_50k_k31.q")
MHC_FQ = str(V2 / "work_mhc/mhc_holdout_2k.fq")

MHC50_REF = str(V2 / "work_mhc/N50/ref.fa")
MHC50_PF2_K15 = str(V2 / "work_mhc/N50/pf2_dense")
MHC100_REF = str(V2 / "work_mhc/N100/ref.fa")
MHC100_PF2_K31 = str(V2 / "work_v2/u2_k31/MHC_N100/pf2_dense_k31")

CHR21_REF = str(V2 / "work_v2/chr21_full/chr21_N100.fa")
CHR21_50K_K31_Q = str(V2 / "work_v2/chr21_full/chr21_holdout_50k_k31.q")

CHR8_NAT = str(V2 / "work_u3_inv/chr8p23_inv/native.fa")
CHR17_NAT = str(V2 / "work_u3_inv/chr17q21_MAPT/native.fa")
CHR15_NAT = str(ROOT / "chr15q13_inv/native.fa")
CHR15_MAJ = str(ROOT / "chr15q13_inv/maj.fa")
CHR15_Q15 = str(ROOT / "chr15q13_inv/holdout_50k_k15.q")
CHR15_Q31 = str(ROOT / "chr15q13_inv/holdout_50k_k31.q")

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
    return {"meta": {"script": "run_final_fair_2500mhz_postman.py", "started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}}

def save_state(st):
    tmp = OUT_JSON.with_suffix(".tmp")
    tmp.write_text(json.dumps(st, indent=2))
    tmp.replace(OUT_JSON)

def read_cpu_state():
    freqs = [int(Path(p).read_text().strip()) / 1e6 for p in sorted(glob.glob("/sys/devices/system/cpu/cpu[0-9]*/cpufreq/scaling_cur_freq"))]
    govs = sorted({Path(p).read_text().strip() for p in sorted(glob.glob("/sys/devices/system/cpu/cpu[0-9]*/cpufreq/scaling_governor"))})
    nt = int(Path("/sys/devices/system/cpu/intel_pstate/no_turbo").read_text().strip())
    return {"min_ghz": round(min(freqs), 4), "max_ghz": round(max(freqs), 4), "governors": govs, "no_turbo": nt}

def lock_cpu():
    sp.run(["sudo", "-n", "sh", "-c",
            "echo 1 > /sys/devices/system/cpu/intel_pstate/no_turbo; "
            "for c in /sys/devices/system/cpu/cpu[0-9]*; do "
            "echo performance > \"$c/cpufreq/scaling_governor\"; "
            "echo 2500000 > \"$c/cpufreq/scaling_max_freq\"; "
            "echo 2500000 > \"$c/cpufreq/scaling_min_freq\"; "
            "done"], check=True)
    t_end = time.perf_counter() + 0.25
    while time.perf_counter() < t_end:
        pass
    cs = read_cpu_state()
    print(f"[CPU LOCKED] {cs}", flush=True)
    assert cs["no_turbo"] == 1 and cs["governors"] == ["performance"] and 2.40 <= cs["max_ghz"] <= 2.60, f"Lock failed: {cs}"
    return cs

def unlock_cpu():
    try:
        sp.run(["sudo", "-n", "sh", "-c",
                "echo 0 > /sys/devices/system/cpu/intel_pstate/no_turbo; "
                "for c in /sys/devices/system/cpu/cpu[0-9]*; do "
                "cat \"$c/cpufreq/cpuinfo_min_freq\" > \"$c/cpufreq/scaling_min_freq\"; "
                "cat \"$c/cpufreq/cpuinfo_max_freq\" > \"$c/cpufreq/scaling_max_freq\"; "
                "echo powersave > \"$c/cpufreq/scaling_governor\"; "
                "done"], check=True)
        time.sleep(0.2)
        print(f"[CPU RESTORED] {read_cpu_state()}", flush=True)
    except Exception as e:
        print(f"[WARN] CPU restore failed: {e}", flush=True)

def run_cmd(cmd, pin_core=0, measure_rss=False, cwd=None):
    full = (["taskset", "-c", str(pin_core)] if pin_core is not None else []) + cmd
    f_before = read_cpu_state()
    assert f_before["no_turbo"] == 1 and f_before["max_ghz"] <= 2.60, f"Clock drift before cmd: {f_before}"
    t0 = time.perf_counter()
    out_f = ROOT / "_fair_stdout.tmp"
    err_f = ROOT / "_fair_stderr.tmp"
    with open(out_f, "wb") as fo, open(err_f, "wb") as fe:
        proc = sp.Popen(full, cwd=cwd, stdout=fo, stderr=fe)
        _, status, rusage = os.wait4(proc.pid, 0)
    dt = time.perf_counter() - t0
    f_after = read_cpu_state()
    assert f_after["no_turbo"] == 1 and f_after["max_ghz"] <= 2.60, f"Clock drift after cmd: {f_after}"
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
            if k in ("digest", "hit_digest"):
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
    raise RuntimeError(f"No CLADE_BUILD in:\n{stdout[-400:]}")

def parse_locate(stdout):
    res = {"verify": {}, "tasks": {}}
    for line in stdout.splitlines():
        if line.startswith("LOCATE_VERIFY"):
            res["verify"] = parse_kv_line(line)
        elif line.startswith("LOCATE_SUMMARY"):
            d = parse_kv_line(line)
            res["tasks"].setdefault(d["task"], {})[d["arm"]] = {"median_s": d["median_s"], "ns_per_q": d["ns_per_q"]}
    return res

def parse_bwt_engine(stdout, prefix):
    res = {"load": {}, "tasks": {}}
    for line in stdout.splitlines():
        if line.startswith(f"{prefix}_LOAD"):
            res["load"] = parse_kv_line(line)
        elif line.startswith(f"{prefix}_BUILD"):
            res["build"] = parse_kv_line(line)
        elif line.startswith(f"{prefix}_SUMMARY"):
            d = parse_kv_line(line)
            res["tasks"][d["task"]] = {"median_s": d["median_s"], "ns_per_q": d["ns_per_q"], "hits": d.get("hits", 0)}
    return res

def parse_rss_line(stdout):
    for line in stdout.splitlines():
        if line.startswith("RSS_RUN"):
            return parse_kv_line(line)
    raise RuntimeError(f"No RSS_RUN in:\n{stdout[-400:]}")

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
    return [parse_kv_line(l) for l in stdout.splitlines() if l.startswith("MC_SUMMARY")]

def score_calls(calls_dict, truth_dict):
    tot = 0; cor = 0; details = {}
    for g in ["HLA-A", "HLA-B", "HLA-C"]:
        t = sorted(truth_dict[g]); p = sorted(calls_dict.get(g, ["NONE", "NONE"]))
        rem = list(t); hits = 0
        for a in p:
            if a in rem:
                rem.remove(a); hits += 1
        tot += 2; cor += hits
        details[g] = {"pred": p, "truth": t, "correct": hits}
    return cor, tot, details

def parse_geno_out(stdout):
    res = {}; calls = {}
    for line in stdout.splitlines():
        if line.startswith("GENOTYPE_RESULT"):
            res = parse_kv_line(line)
        elif line.strip().startswith("CALL HLA-"):
            m = re.match(r"\s*CALL\s+(HLA-[ABC]):\s+(\S+)\s+(\S+)", line)
            if m: calls[m.group(1)] = [m.group(2), m.group(3)]
    res["calls"] = calls
    return res

def revcomp(s):
    return s.translate(str.maketrans("ACGTacgtNn", "TGCAtgcaNn"))[::-1]

def make_maj_fasta(nat_path, maj_path):
    if Path(maj_path).exists():
        return
    recs = []
    hdr, chunks = None, []
    with open(nat_path) as f:
        for line in f:
            line = line.strip()
            if not line: continue
            if line.startswith(">"):
                if hdr is not None: recs.append((hdr, "".join(chunks).upper()))
                hdr, chunks = line, []
            else: chunks.append(line)
    if hdr is not None: recs.append((hdr, "".join(chunks).upper()))
    ref0 = recs[0][1]
    ref_set = {ref0[i:i+15] for i in range(0, len(ref0) - 15, 25) if "N" not in ref0[i:i+15]}
    with open(maj_path, "w") as fm:
        for idx_r, (h, seq) in enumerate(recs):
            if idx_r > 0:
                fwd_m = rev_m = 0
                step = max(25, len(seq) // 4000)
                for i in range(0, len(seq) - 15, step):
                    km = seq[i:i+15]
                    if "N" in km: continue
                    if km in ref_set: fwd_m += 1
                    if revcomp(km) in ref_set: rev_m += 1
                if rev_m > fwd_m: seq = revcomp(seq)
            fm.write(f"{h}\n{seq}\n")

def main():
    IDX.mkdir(parents=True, exist_ok=True)
    ABS_CLEAN.mkdir(parents=True, exist_ok=True)
    st = load_state()

    # Copy already locked-2.50-GHz upstream T1K measurements from prior locked run if available
    prev_json = ROOT / "locked_2500mhz_suite.json"
    if prev_json.exists() and "part4_t1k_upstream" not in st:
        prev = json.loads(prev_json.read_text())
        if "part3_t1k_upstream" in prev:
            st["part4_t1k_upstream"] = prev["part3_t1k_upstream"]

    # Prepare majority-oriented FASTAs for chr8 & chr17 before locking CPU
    chr8_maj = str(IDX / "chr8p23_maj.fa")
    chr17_maj = str(IDX / "chr17q21_maj.fa")
    if Path(CHR8_NAT).exists(): make_maj_fasta(CHR8_NAT, chr8_maj)
    if Path(CHR17_NAT).exists(): make_maj_fasta(CHR17_NAT, chr17_maj)

    try:
        st["meta"]["cpu_lock_start"] = lock_cpu()
        save_state(st)

        # ==================== PART 0: ALL LOCKED-2.50-GHZ BUILDS (ZERO MIXED-CLOCK CAVEATS!) ====================
        b = st.setdefault("part0_builds", {})

        # 0A. Audited CLMT_clade & CDC_clade TLV4 builds
        tlv4_specs = [
            ("HLA_k15",         "clmt", str(IDX / "hla_k15.tlv4"),        HLA_REF,    "15", "4",  "23"),
            ("HLA_k31",         "clmt", str(IDX / "hla_k31.tlv4"),        HLA_REF,    "31", "13", "23"),
            ("MHC_N50_k15",     "clmt", str(IDX / "mhc_N50_k15.tlv4"),    MHC50_REF,  "15", "4",  "23"),
            ("MHC_N100_k31",    "clmt", str(IDX / "mhc_N100_k31.tlv4"),   MHC100_REF, "31", "13", "23"),
            ("MHC_N460_k15",    "clmt", str(IDX / "mhc_N460_k15.tlv4"),   MHC460_REF, "15", "4",  "23"),
            ("MHC_N460_k31",    "clmt", str(IDX / "mhc_N460_k31.tlv4"),   MHC460_REF, "31", "13", "23"),
            ("chr21_N100_k31",  "clmt", str(IDX / "chr21_N100_k31.tlv4"), CHR21_REF,  "31", "13", "23"),
            ("chr21_N100_cdc",  "cdc",  str(IDX / "chr21_N100_cdc.tlv4"), CHR21_REF,  "31", "13", "32"),
        ]
        for name, mode, outp, refp, k, w, param in tlv4_specs:
            if name not in b or not Path(outp).exists():
                print(f"[BUILD TLV4] {name}...", flush=True)
                r = run_cmd([BENCH_CLADE, "build", mode, outp, refp, k, w, param, "4096", "1"], pin_core=0, measure_rss=True)
                d = parse_clade_build(r["stdout"])
                d["wall_s"] = r["wall_s"]; d["build_rss_mib"] = r["maxrss_mib"]
                d["freq"] = [r["freq_before"]["min_ghz"], r["freq_after"]["max_ghz"]]
                b[name] = d; save_state(st)
                print(f"  -> {d['bytes_mib']} MiB in {d['total_build_s']:.2f}s (RSS {d['build_rss_mib']} MiB)", flush=True)

        # 0B. Audited CLMT_flat TLV3 builds (locked 2.50 GHz — eliminates all flat mixed-clock daggers!)
        flat_specs = [
            ("HLA_flat_k15",      str(IDX / "hla_flat_k15.idx"),      HLA_REF,    "15", "4"),
            ("HLA_flat_k31",      str(IDX / "hla_flat_k31.idx"),      HLA_REF,    "31", "13"),
            ("MHC_N50_flat_k15",  str(IDX / "mhc_N50_flat_k15.idx"),  MHC50_REF,  "15", "4"),
            ("MHC_N100_flat_k31", str(IDX / "mhc_N100_flat_k31.idx"), MHC100_REF, "31", "13"),
            ("MHC_N460_flat_k15", str(IDX / "mhc_N460_flat_k15.idx"), MHC460_REF, "15", "4"),
            ("MHC_N460_flat_k31", str(IDX / "mhc_N460_flat_k31.idx"), MHC460_REF, "31", "13"),
            ("chr21_flat_k31",    str(IDX / "chr21_flat_k31.idx"),    CHR21_REF,  "31", "13"),
        ]
        for name, outp, refp, k, w in flat_specs:
            if name not in b or not Path(outp).exists():
                print(f"[BUILD FLAT] {name}...", flush=True)
                r = run_cmd([BENCH_V2, "build", "clmt", outp, refp, k, w, "23"], pin_core=0, measure_rss=True)
                b[name] = {"wall_s": r["wall_s"], "build_rss_mib": r["maxrss_mib"],
                           "bytes": os.path.getsize(outp), "bytes_mib": round(os.path.getsize(outp) / 1048576.0, 4),
                           "freq": [r["freq_before"]["min_ghz"], r["freq_after"]["max_ghz"]],
                           "stdout": r["stdout"].strip()}
                save_state(st)
                print(f"  -> {b[name]['bytes_mib']} MiB in {r['wall_s']:.2f}s (RSS {r['maxrss_mib']} MiB)", flush=True)

        # 0C. Move-r (locate-move & locate-rlzsa) locked 2.50 GHz builds (HLA, MHC N=460, chr21 N=100)
        mover_specs = [
            ("HLA_move_move",     MOVER_MOVE,  str(IDX / "hla_move_move.idx"),     HLA_REF),
            ("HLA_move_rlzsa",    MOVER_RLZSA, str(IDX / "hla_move_rlzsa.idx"),    HLA_REF),
            ("MHC460_move_move",  MOVER_MOVE,  str(IDX / "mhc460_move_move.idx"),  MHC460_REF),
            ("MHC460_move_rlzsa", MOVER_RLZSA, str(IDX / "mhc460_move_rlzsa.idx"), MHC460_REF),
            ("chr21_move_move",   MOVER_MOVE,  str(IDX / "chr21_move_move.idx"),   CHR21_REF),
            ("chr21_move_rlzsa",  MOVER_RLZSA, str(IDX / "chr21_move_rlzsa.idx"),  CHR21_REF),
        ]
        for name, exe, outp, refp in mover_specs:
            if name not in b or not Path(outp).exists():
                print(f"[BUILD MOVER] {name}...", flush=True)
                r = run_cmd([exe, "build", outp, refp], pin_core=0, measure_rss=True)
                d = parse_bwt_engine(r["stdout"], "MOVER64")["build"]
                d["build_rss_mib"] = r["maxrss_mib"]
                d["freq"] = [r["freq_before"]["min_ghz"], r["freq_after"]["max_ghz"]]
                b[name] = d; save_state(st)
                print(f"  -> {d['bytes_mib']} MiB in {d['build_s']:.2f}s (RSS {d['build_rss_mib']} MiB)", flush=True)

        # 0D. TEST 1: VLBT sr-index (valid areas, b=4096, s=4 default & s=16 compact) locked 2.50 GHz builds!
        vlbt_specs = [
            ("HLA_vlbt_s4",     str(IDX / "hla_vlbt_s4.sri_vlt"),     HLA_REF,    "4"),
            ("HLA_vlbt_s16",    str(IDX / "hla_vlbt_s16.sri_vlt"),    HLA_REF,    "16"),
            ("MHC460_vlbt_s4",  str(IDX / "mhc460_vlbt_s4.sri_vlt"),  MHC460_REF, "4"),
            ("MHC460_vlbt_s16", str(IDX / "mhc460_vlbt_s16.sri_vlt"), MHC460_REF, "16"),
            ("chr21_vlbt_s4",   str(IDX / "chr21_vlbt_s4.sri_vlt"),   CHR21_REF,  "4"),
            ("chr21_vlbt_s16",  str(IDX / "chr21_vlbt_s16.sri_vlt"),  CHR21_REF,  "16"),
        ]
        vlbt_tmp = ROOT / "vlbt_tmp"
        vlbt_tmp.mkdir(parents=True, exist_ok=True)
        for name, outp, refp, samp in vlbt_specs:
            if name not in b or not Path(outp).exists():
                print(f"[BUILD VLBT] {name} (s={samp})...", flush=True)
                r = run_cmd([VLBT_BIN, "build", outp, refp, samp, str(vlbt_tmp)], pin_core=0, measure_rss=True)
                d = parse_bwt_engine(r["stdout"], "VLBT")["build"]
                d["build_rss_mib"] = r["maxrss_mib"]
                d["freq"] = [r["freq_before"]["min_ghz"], r["freq_after"]["max_ghz"]]
                b[name] = d; save_state(st)
                print(f"  -> {d['bytes_mib']} MiB in {d['build_s']:.2f}s (runs={d['bwt_runs']}, RSS {d['build_rss_mib']} MiB)", flush=True)

        # 0E. Locked-2.50-GHz piscem builds (single-thread -t 1, --dict sshash --no-ec-table matching Table 2!)
        piscem_specs = [
            ("HLA_piscem_k15",    HLA_REF,    "15", "11"),
            ("HLA_piscem_k31",    HLA_REF,    "31", "19"),
            ("MHC460_piscem_k15", MHC460_REF, "15", "11"),
            ("MHC460_piscem_k31", MHC460_REF, "31", "19"),
            ("chr21_piscem_k31",  CHR21_REF,  "31", "19"),
        ]
        for name, refp, k, m in piscem_specs:
            if name not in b:
                odir = HOME / f"piscem_tmp_fair_{name}"
                if odir.exists(): shutil.rmtree(odir)
                odir.mkdir(parents=True)
                print(f"[BUILD PISCEM] {name} (-t 1, --dict sshash --no-ec-table, k={k}, m={m})...", flush=True)
                r = run_cmd([PISCEM_BIN, "build", "-s", refp, "-k", k, "-m", m, "-t", "1",
                             "--dict", "sshash", "--no-ec-table", "-o", str(odir / "idx")],
                            pin_core=0, measure_rss=True)
                files = {f.name: f.stat().st_size for f in odir.iterdir() if f.is_file()}
                tot_b = sum(files.values())
                std_b = sum(sz for fn, sz in files.items() if not fn.endswith((".tct", ".tdct")))
                b[name] = {"wall_s": r["wall_s"], "build_rss_mib": r["maxrss_mib"],
                           "total_bytes": tot_b, "total_mib": round(tot_b / 1048576.0, 4),
                           "std_bytes": std_b, "std_mib": round(std_b / 1048576.0, 4),
                           "files": files, "freq": [r["freq_before"]["min_ghz"], r["freq_after"]["max_ghz"]]}
                shutil.rmtree(odir)
                save_state(st)
                print(f"  -> std={b[name]['std_mib']} MiB (tot={b[name]['total_mib']} MiB) in {r['wall_s']:.2f}s (RSS {r['maxrss_mib']} MiB)", flush=True)

        # ==================== PART 1: TABLE 2 CO-ROTATED LOCATE + VLBT + MOVE-R (EXACT HIT_DIGEST!) ====================
        p1 = st.setdefault("part1_table2_locate", {})
        loc_jobs = [
            ("HLA_k15_NA11995",    str(IDX/"hla_k15.tlv4"),        str(IDX/"hla_flat_k15.idx"),      HLA_PF2_K15,    "15", HLA_NA11995_Q,   ABS_K15_Q,
             str(IDX/"hla_move_move.idx"),    str(IDX/"hla_move_rlzsa.idx"),    str(IDX/"hla_vlbt_s4.sri_vlt"),    str(IDX/"hla_vlbt_s16.sri_vlt")),
            ("HLA_k15_50k",        str(IDX/"hla_k15.tlv4"),        str(IDX/"hla_flat_k15.idx"),      HLA_PF2_K15,    "15", HLA_50K_K15_Q,   ABS_K15_Q,
             str(IDX/"hla_move_move.idx"),    str(IDX/"hla_move_rlzsa.idx"),    str(IDX/"hla_vlbt_s4.sri_vlt"),    str(IDX/"hla_vlbt_s16.sri_vlt")),
            ("HLA_k31_50k",        str(IDX/"hla_k31.tlv4"),        str(IDX/"hla_flat_k31.idx"),      HLA_PF2_K31,    "31", HLA_50K_K31_Q,   ABS_K31_Q,
             str(IDX/"hla_move_move.idx"),    str(IDX/"hla_move_rlzsa.idx"),    str(IDX/"hla_vlbt_s4.sri_vlt"),    str(IDX/"hla_vlbt_s16.sri_vlt")),
            ("MHC_N460_k15_50k",   str(IDX/"mhc_N460_k15.tlv4"),   str(IDX/"mhc_N460_flat_k15.idx"), MHC460_PF2_K15, "15", MHC_50K_K15_Q,   ABS_K15_Q,
             str(IDX/"mhc460_move_move.idx"), str(IDX/"mhc460_move_rlzsa.idx"), str(IDX/"mhc460_vlbt_s4.sri_vlt"), str(IDX/"mhc460_vlbt_s16.sri_vlt")),
            ("MHC_N460_k31_50k",   str(IDX/"mhc_N460_k31.tlv4"),   str(IDX/"mhc_N460_flat_k31.idx"), "none",         "31", MHC_50K_K31_Q,   ABS_K31_Q,
             str(IDX/"mhc460_move_move.idx"), str(IDX/"mhc460_move_rlzsa.idx"), str(IDX/"mhc460_vlbt_s4.sri_vlt"), str(IDX/"mhc460_vlbt_s16.sri_vlt")),
            ("chr21_N100_k31_50k", str(IDX/"chr21_N100_k31.tlv4"), str(IDX/"chr21_flat_k31.idx"),    "none",         "31", CHR21_50K_K31_Q, ABS_K31_Q,
             str(IDX/"chr21_move_move.idx"),  str(IDX/"chr21_move_rlzsa.idx"),  str(IDX/"chr21_vlbt_s4.sri_vlt"),  str(IDX/"chr21_vlbt_s16.sri_vlt")),
        ]
        for name, cl_p, fl_p, pf_p, k, qp, absp, mm_p, mr_p, v4_p, v16_p in loc_jobs:
            if name not in p1:
                print(f"[PART 1 LOCATE] {name} (reps=3, warmup=1)...", flush=True)
                rc = run_cmd([BENCH_CLADE, "locate", cl_p, fl_p, pf_p, k, "3", qp, absp], pin_core=0)
                rm = run_cmd([MOVER_MOVE,  "query", mm_p, qp, absp, "3"], pin_core=0)
                rr = run_cmd([MOVER_RLZSA, "query", mr_p, qp, absp, "3"], pin_core=0)
                rv4_reps = "1" if name in ("HLA_k15_50k", "MHC_N460_k15_50k") else "3"
                rv16_reps = "1" if name in ("HLA_k15_50k", "HLA_k31_50k", "MHC_N460_k15_50k") else "3"
                rv4 = run_cmd([VLBT_BIN,   "query", v4_p, qp, absp, rv4_reps], pin_core=0)
                rv16 = run_cmd([VLBT_BIN,  "query", v16_p, qp, absp, rv16_reps], pin_core=0)
                cl_d = parse_locate(rc["stdout"])
                mm_d = parse_bwt_engine(rm["stdout"], "MOVER64")
                mr_d = parse_bwt_engine(rr["stdout"], "MOVER64")
                v4_d = parse_bwt_engine(rv4["stdout"], "VLBT")
                v16_d = parse_bwt_engine(rv16["stdout"], "VLBT")
                # Assert EXACT total_hits AND 64-bit sorted hit_digest across ALL 5 binaries (7 arms)!
                ref_hits = cl_d["verify"]["total_hits"]
                ref_dig = cl_d["verify"]["hit_digest"]
                ref_abs = cl_d["verify"]["abs_verified"]
                for tag, d in [("move_move", mm_d), ("move_rlzsa", mr_d), ("vlbt_s4", v4_d), ("vlbt_s16", v16_d)]:
                    assert d["load"]["total_hits"] == ref_hits, f"HIT MISMATCH {tag} on {name}: {d['load']['total_hits']} vs {ref_hits}"
                    assert d["load"]["hit_digest"] == ref_dig, f"DIGEST MISMATCH {tag} on {name}: {d['load']['hit_digest']} vs {ref_dig}"
                    assert d["load"]["abs_clean"] == ref_abs, f"ABSENT COUNT MISMATCH {tag} on {name}: {d['load']['abs_clean']} vs {ref_abs}"
                p1[name] = {
                    "clade_flat_pf2": cl_d, "move_move": mm_d, "move_rlzsa": mr_d,
                    "vlbt_s4": v4_d, "vlbt_s16": v16_d,
                    "hit_digest_verified_all": ref_dig, "abs_count_verified_all": ref_abs,
                    "freq": [rc["freq_before"]["min_ghz"], rv16["freq_after"]["max_ghz"]],
                }
                save_state(st)
                print(f"  -> 7-ARM DIGEST={ref_dig} hits={ref_hits} abs={ref_abs} | "
                      f"CLMT={cl_d['tasks']['locate_sorted']['CLMT_clade']['median_s']}s "
                      f"MM={mm_d['tasks']['locate_sorted']['median_s']}s "
                      f"MR={mr_d['tasks']['locate_sorted']['median_s']}s "
                      f"VLBT4={v4_d['tasks']['locate_sorted']['median_s']}s "
                      f"VLBT16={v16_d['tasks']['locate_sorted']['median_s']}s", flush=True)

        # ==================== PART 2: APPLES-TO-APPLES 50K-ONLY STANDALONE RSS FOR ALL TABLE 2 ARMS ====================
        rss_d = st.setdefault("part2_standalone_rss_50k", {})
        rss_jobs = [
            # HLA k=15 & k=31
            ("HLA_k15_clade_dec",  [BENCH_CLADE, "rss", "clade", str(IDX/"hla_k15.tlv4"), "15", HLA_50K_K15_Q]),
            ("HLA_k15_clade_pak",  [BENCH_CLADE, "rss", "clade", str(IDX/"hla_k15.tlv4"), "15", HLA_50K_K15_Q, "--packed"]),
            ("HLA_k31_clade_dec",  [BENCH_CLADE, "rss", "clade", str(IDX/"hla_k31.tlv4"), "31", HLA_50K_K31_Q]),
            ("HLA_k31_clade_pak",  [BENCH_CLADE, "rss", "clade", str(IDX/"hla_k31.tlv4"), "31", HLA_50K_K31_Q, "--packed"]),
            ("HLA_k15_flat_dec",   [BENCH_CLADE, "rss", "flat",  str(IDX/"hla_flat_k15.idx"), "15", HLA_50K_K15_Q]),
            ("HLA_k15_flat_pak",   [BENCH_CLADE, "rss", "flat",  str(IDX/"hla_flat_k15.idx"), "15", HLA_50K_K15_Q, "--packed"]),
            ("HLA_k31_flat_dec",   [BENCH_CLADE, "rss", "flat",  str(IDX/"hla_flat_k31.idx"), "31", HLA_50K_K31_Q]),
            ("HLA_k31_flat_pak",   [BENCH_CLADE, "rss", "flat",  str(IDX/"hla_flat_k31.idx"), "31", HLA_50K_K31_Q, "--packed"]),
            ("HLA_k15_pf2",        [BENCH_CLADE, "rss", "pf2",   HLA_PF2_K15, "15", HLA_50K_K15_Q]),
            ("HLA_k31_pf2",        [BENCH_CLADE, "rss", "pf2",   HLA_PF2_K31, "31", HLA_50K_K31_Q]),
            ("HLA_k15_move_move",  [MOVER_MOVE,  "rss", str(IDX/"hla_move_move.idx"), HLA_50K_K15_Q]),
            ("HLA_k31_move_move",  [MOVER_MOVE,  "rss", str(IDX/"hla_move_move.idx"), HLA_50K_K31_Q]),
            ("HLA_k15_move_rlzsa", [MOVER_RLZSA, "rss", str(IDX/"hla_move_rlzsa.idx"), HLA_50K_K15_Q]),
            ("HLA_k15_vlbt_s4",    [VLBT_BIN,    "rss", str(IDX/"hla_vlbt_s4.sri_vlt"), HLA_50K_K15_Q]),
            ("HLA_k15_vlbt_s16",   [VLBT_BIN,    "rss", str(IDX/"hla_vlbt_s16.sri_vlt"), HLA_50K_K15_Q]),
            # MHC N=460 k=15 & k=31
            ("MHC460_k15_clade_dec",  [BENCH_CLADE, "rss", "clade", str(IDX/"mhc_N460_k15.tlv4"), "15", MHC_50K_K15_Q]),
            ("MHC460_k15_clade_pak",  [BENCH_CLADE, "rss", "clade", str(IDX/"mhc_N460_k15.tlv4"), "15", MHC_50K_K15_Q, "--packed"]),
            ("MHC460_k31_clade_dec",  [BENCH_CLADE, "rss", "clade", str(IDX/"mhc_N460_k31.tlv4"), "31", MHC_50K_K31_Q]),
            ("MHC460_k31_clade_pak",  [BENCH_CLADE, "rss", "clade", str(IDX/"mhc_N460_k31.tlv4"), "31", MHC_50K_K31_Q, "--packed"]),
            ("MHC460_k15_flat_dec",   [BENCH_CLADE, "rss", "flat",  str(IDX/"mhc_N460_flat_k15.idx"), "15", MHC_50K_K15_Q]),
            ("MHC460_k15_flat_pak",   [BENCH_CLADE, "rss", "flat",  str(IDX/"mhc_N460_flat_k15.idx"), "15", MHC_50K_K15_Q, "--packed"]),
            ("MHC460_k15_pf2",        [BENCH_CLADE, "rss", "pf2",   MHC460_PF2_K15, "15", MHC_50K_K15_Q]),
            ("MHC460_k15_move_move",  [MOVER_MOVE,  "rss", str(IDX/"mhc460_move_move.idx"), MHC_50K_K15_Q]),
            ("MHC460_k31_move_move",  [MOVER_MOVE,  "rss", str(IDX/"mhc460_move_move.idx"), MHC_50K_K31_Q]),
            ("MHC460_k15_move_rlzsa", [MOVER_RLZSA, "rss", str(IDX/"mhc460_move_rlzsa.idx"), MHC_50K_K15_Q]),
            ("MHC460_k15_vlbt_s4",    [VLBT_BIN,    "rss", str(IDX/"mhc460_vlbt_s4.sri_vlt"), MHC_50K_K15_Q]),
            ("MHC460_k15_vlbt_s16",   [VLBT_BIN,    "rss", str(IDX/"mhc460_vlbt_s16.sri_vlt"), MHC_50K_K15_Q]),
            # chr21 N=100 k=31
            ("chr21_k31_clade_dec",   [BENCH_CLADE, "rss", "clade", str(IDX/"chr21_N100_k31.tlv4"), "31", CHR21_50K_K31_Q]),
            ("chr21_k31_clade_pak",   [BENCH_CLADE, "rss", "clade", str(IDX/"chr21_N100_k31.tlv4"), "31", CHR21_50K_K31_Q, "--packed"]),
            ("chr21_k31_flat_dec",    [BENCH_CLADE, "rss", "flat",  str(IDX/"chr21_flat_k31.idx"), "31", CHR21_50K_K31_Q]),
            ("chr21_k31_flat_pak",    [BENCH_CLADE, "rss", "flat",  str(IDX/"chr21_flat_k31.idx"), "31", CHR21_50K_K31_Q, "--packed"]),
            ("chr21_k31_move_move",   [MOVER_MOVE,  "rss", str(IDX/"chr21_move_move.idx"), CHR21_50K_K31_Q]),
            ("chr21_k31_move_rlzsa",  [MOVER_RLZSA, "rss", str(IDX/"chr21_move_rlzsa.idx"), CHR21_50K_K31_Q]),
            ("chr21_k31_vlbt_s4",     [VLBT_BIN,    "rss", str(IDX/"chr21_vlbt_s4.sri_vlt"), CHR21_50K_K31_Q]),
            ("chr21_k31_vlbt_s16",    [VLBT_BIN,    "rss", str(IDX/"chr21_vlbt_s16.sri_vlt"), CHR21_50K_K31_Q]),
        ]
        for rname, cmd in rss_jobs:
            if rname not in rss_d:
                print(f"[PART 2 RSS] {rname}...", flush=True)
                r = run_cmd(cmd, pin_core=0, measure_rss=True)
                d = parse_rss_line(r["stdout"])
                d["peak_rss_mib"] = r["maxrss_mib"]
                rss_d[rname] = d
                save_state(st)
                print(f"  -> load_rss={d['load_rss_mib']} MiB, peak_rss={d['peak_rss_mib']} MiB", flush=True)

        # ==================== PART 3: FAIR NATIVE U64 VOTING (ALL 13 WORKLOADS) + BARRIER MULTICORE ====================
        p3 = st.setdefault("part3_voting_fair_u64", {})
        vote_jobs = [
            ("HLA_k15_s1_none",      str(IDX/"hla_k15.tlv4"),      str(IDX/"hla_flat_k15.idx"),      HLA_PF2_K15,    "15", "1", "2000", HLA_FQ, None),
            ("HLA_k15_s4_none",      str(IDX/"hla_k15.tlv4"),      str(IDX/"hla_flat_k15.idx"),      HLA_PF2_K15,    "15", "4", "2000", HLA_FQ, None),
            ("HLA_k15_s1_cap5000",   str(IDX/"hla_k15.tlv4"),      str(IDX/"hla_flat_k15.idx"),      HLA_PF2_K15,    "15", "1", "2000", HLA_FQ, "5000"),
            ("HLA_k15_s1_cap1000",   str(IDX/"hla_k15.tlv4"),      str(IDX/"hla_flat_k15.idx"),      HLA_PF2_K15,    "15", "1", "2000", HLA_FQ, "1000"),
            ("HLA_k31_s1_none",      str(IDX/"hla_k31.tlv4"),      str(IDX/"hla_flat_k31.idx"),      HLA_PF2_K31,    "31", "1", "2000", HLA_FQ, None),
            ("HLA_k31_s1_cap5000",   str(IDX/"hla_k31.tlv4"),      str(IDX/"hla_flat_k31.idx"),      HLA_PF2_K31,    "31", "1", "2000", HLA_FQ, "5000"),
            ("HLA_k31_s1_cap1000",   str(IDX/"hla_k31.tlv4"),      str(IDX/"hla_flat_k31.idx"),      HLA_PF2_K31,    "31", "1", "2000", HLA_FQ, "1000"),
            ("MHC_N50_k15_s1_none",  str(IDX/"mhc_N50_k15.tlv4"),  str(IDX/"mhc_N50_flat_k15.idx"),  MHC50_PF2_K15,  "15", "1", "2000", MHC_FQ, None),
            ("MHC_N50_k15_s1_2xN",   str(IDX/"mhc_N50_k15.tlv4"),  str(IDX/"mhc_N50_flat_k15.idx"),  MHC50_PF2_K15,  "15", "1", "2000", MHC_FQ, "100"),
            ("MHC_N100_k31_s1_none", str(IDX/"mhc_N100_k31.tlv4"), str(IDX/"mhc_N100_flat_k31.idx"), MHC100_PF2_K31, "31", "1", "2000", MHC_FQ, None),
            ("MHC_N100_k31_s1_2xN",  str(IDX/"mhc_N100_k31.tlv4"), str(IDX/"mhc_N100_flat_k31.idx"), MHC100_PF2_K31, "31", "1", "2000", MHC_FQ, "200"),
            ("MHC_N460_k15_s1_none", str(IDX/"mhc_N460_k15.tlv4"), str(IDX/"mhc_N460_flat_k15.idx"), MHC460_PF2_K15, "15", "1", "2000", MHC_FQ, None),
            ("MHC_N460_k15_s1_2xN",  str(IDX/"mhc_N460_k15.tlv4"), str(IDX/"mhc_N460_flat_k15.idx"), MHC460_PF2_K15, "15", "1", "2000", MHC_FQ, "920"),
        ]
        for vname, cl_p, fl_p, pf_p, k, step, mr, fq, cap in vote_jobs:
            if vname not in p3:
                print(f"[PART 3 VOTE U64] {vname}...", flush=True)
                cmd = [BENCH_CLADE, "voting", cl_p, fl_p, pf_p, k, step, mr, "3", fq]
                if cap is not None: cmd += ["--seed-cap", cap]
                r = run_cmd(cmd, pin_core=0)
                vd = parse_voting(r["stdout"])
                vd["freq"] = [r["freq_before"]["min_ghz"], r["freq_after"]["max_ghz"]]
                best_cl = min(vd["aggs"][a]["CLMT_clade"]["median_s"] for a in vd["aggs"])
                best_pf = min(vd["aggs"][a]["PF2_unitig_chain"]["median_s"] for a in vd["aggs"])
                vd["best_clade_s"] = best_cl; vd["best_pf2_s"] = best_pf
                vd["speedup_pf2_over_clade"] = round(best_pf / best_cl, 4)
                p3[vname] = vd; save_state(st)
                print(f"  -> CLMT={best_cl:.4f}s vs PF2_u64={best_pf:.4f}s ({vd['speedup_pf2_over_clade']:.2f}x)", flush=True)

        if "part3_multicore_barrier_mhc460_k15" not in st:
            print("[PART 3 MULTICORE BARRIER] MHC N=460 k=15 (1/4/8 threads, native u64 PF2)...", flush=True)
            r = run_cmd([BENCH_MC, str(IDX/"mhc_N460_k15.tlv4"), str(IDX/"mhc_N460_flat_k15.idx"),
                         MHC460_PF2_K15, "15", MHC_50K_K15_Q, ABS_K15_Q, "3"], pin_core=None)
            st["part3_multicore_barrier_mhc460_k15"] = {
                "raw": r["stdout"], "rows": parse_mc(r["stdout"]),
                "freq": [r["freq_before"]["min_ghz"], r["freq_after"]["max_ghz"]],
            }
            save_state(st)
            print("  -> Barrier multicore done.", flush=True)

        # ==================== PART 4: RANDOMIZED 15-DONOR GENOTYPING (U64 STREAM PF2 + ZERO-ALLOC MOVER) ====================
        p4 = st.setdefault("part4_hla_15donors_fair", {})
        truth_all = dict(CORE_TRUTH)
        truth_all.update(json.loads((DONORS_DIR / "donors_15_truth.json").read_text()))
        donor_list = ["NA12812", "HG00096", "NA06984"] + sorted([k for k in truth_all if k not in CORE_TRUTH])

        rng = random.Random(20261216)
        for donor in donor_list:
            if donor in p4 and p4[donor].get("done"):
                continue
            drec = p4.setdefault(donor, {"truth": truth_all[donor], "runs": {}})
            base_dir = CORE_DIR if donor in CORE_TRUTH else DONORS_DIR
            r1, r2 = str(base_dir / donor / "1.fq"), str(base_dir / donor / "2.fq")
            arms = [
                ("clade_k15", "clade", str(IDX/"hla_k15.tlv4"), "15", "4"),
                ("pf2_k15",   "pf2",   HLA_PF2_K15,             "15", "4"),
                ("clade_k31", "clade", str(IDX/"hla_k31.tlv4"), "31", "13"),
                ("pf2_k31",   "pf2",   HLA_PF2_K31,             "31", "13"),
            ]
            if donor in CORE_TRUTH:
                arms.append(("move_rlz_k15", "move_rlz", str(V2/"cache_hla/move_rlzsa.idx"), "15", "4"))
            rng.shuffle(arms)
            drec["arm_order"] = [a[0] for a in arms]
            print(f"[PART 4 GENO FAIR] {donor} order={drec['arm_order']}...", flush=True)
            for aname, mode, ip, k, w in arms:
                r = run_cmd([HLA_GENO, mode, ip, HLA_REF, HLA_IDS, ALIST, r1, r2, k, w, "0"], pin_core=0, measure_rss=True)
                gd = parse_geno_out(r["stdout"])
                cor, tot, det = score_calls(gd["calls"], truth_all[donor])
                gd["correct"] = cor; gd["total"] = tot; gd["gene_details"] = det
                gd["outer_wall_s"] = r["wall_s"]; gd["outer_rss_mib"] = r["maxrss_mib"]
                gd["freq"] = [r["freq_before"]["min_ghz"], r["freq_after"]["max_ghz"]]
                drec["runs"][aname] = gd
            assert drec["runs"]["clade_k15"]["digest"] == drec["runs"]["pf2_k15"]["digest"], f"Digest mismatch k15 {donor}"
            assert drec["runs"]["clade_k31"]["digest"] == drec["runs"]["pf2_k31"]["digest"], f"Digest mismatch k31 {donor}"
            if "move_rlz_k15" in drec["runs"]:
                assert drec["runs"]["clade_k15"]["digest"] == drec["runs"]["move_rlz_k15"]["digest"], f"Digest mismatch move {donor}"
            drec["done"] = True; save_state(st)
            print(f"  -> {donor}: k15 CLMT={drec['runs']['clade_k15']['total_s']}s PF2_u64={drec['runs']['pf2_k15']['total_s']}s "
                  f"acc={drec['runs']['clade_k15']['correct']}/6", flush=True)

        # ==================== PART 5: AUDITED CLADE_ORIGINS ON ALL 3 REAL INVERSION LOCI ====================
        p5 = st.setdefault("part5_inversions_audited", {})
        inv_loci = [
            ("chr17q21", CHR17_NAT, chr17_maj),
            ("chr15q13", CHR15_NAT, CHR15_MAJ),
            ("chr8p23",  CHR8_NAT,  chr8_maj),
        ]
        for lname, nat_p, maj_p in inv_loci:
            if not Path(nat_p).exists(): continue
            for k, w in [("15", "4"), ("31", "13")]:
                for arm, mode, refp, param in [
                    ("CLMT_nat", "clmt", nat_p, "23"),
                    ("CDC_nat",  "cdc",  nat_p, "32"),
                    ("CDC_maj",  "cdc",  maj_p, "32"),
                ]:
                    key = f"{lname}_{arm}_k{k}"
                    outp = str(IDX / f"inv_{key}.tlv4")
                    if key not in p5:
                        print(f"[PART 5 INV] {key}...", flush=True)
                        r = run_cmd([BENCH_CLADE, "build", mode, outp, refp, k, w, param, "4096", "1"], pin_core=0, measure_rss=True)
                        d = parse_clade_build(r["stdout"]); d["build_rss_mib"] = r["maxrss_mib"]
                        p5[key] = d; save_state(st)
                        print(f"  -> {key}: {d['bytes_mib']} MiB (clusters={d['n_clusters']}, tiles={d['tiles']})", flush=True)

        st["meta"]["completed_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
        st["meta"]["cpu_lock_end"] = read_cpu_state()
        save_state(st)
        print("=== FINAL FAIR 2500MHZ SUITE COMPLETE ===", flush=True)
    finally:
        unlock_cpu()

if __name__ == "__main__":
    main()
