#!/usr/bin/env python3
"""Targeted locked-2.50-GHz verification pass resolving all Reviewer 1-4 technical/fairness findings:
1. Rebuilds native Rocket Lake libpufferfish_fair_u64.a with MaybeUninit (zero 8 KiB stack memset).
2. Recompiles and runs expanded test_index_v2 (M > 0, mode=1 clade runs, k=11/15/21/31, voting, edge cases) & test_clmt.
3. Re-runs voting (reps=5 with min/median/max spread) with MaybeUninit PF2 stream.
4. Re-runs all 15 randomized HLA genotyping donors with MaybeUninit PF2 + kernel VmHWM.
5. Re-runs pinned std::barrier 1/4/8t MHC N=460 multicore (reps=5) + standalone 8-thread VmHWM per arm.
6. Runs exact Locate verification on all 3 audited inversion loci (chr17q21.31, chr15q13.3, chr8p23.1)
   and standalone 50k VmHWM for MHC460_k31_flat (packed & decoded).
Restores CPU governor to powersave / no_turbo=0 in finally:."""
import json
import os
import random
import re
import subprocess
import time
from pathlib import Path

BASE = Path("/tmp/locked_2500mhz")
V2 = Path("/home/Postman/tesslocate_v2")
BIN = BASE / "bin_fair"
IDX = BASE / "indexes_fair"
SUITE_JSON = BASE / "final_fair_2500mhz_suite.json"
PATCH_JSON = BASE / "r2_patch_2500mhz.json"
SUDO_PW = os.environ.get("BENCH_SUDO_PW", "")


def sudo_sh(cmd: str):
    if SUDO_PW:
        p = subprocess.run(["sudo", "-S", "bash", "-c", cmd], input=SUDO_PW + "\n", text=True, capture_output=True)
    else:
        p = subprocess.run(["sudo", "-n", "bash", "-c", cmd], text=True, capture_output=True)
    if p.returncode != 0:
        raise RuntimeError(f"sudo failed ({p.returncode}): {p.stderr}")
    return p.stdout.strip()


def cpu0_ghz() -> float:
    return int(Path("/sys/devices/system/cpu/cpu0/cpufreq/scaling_cur_freq").read_text().strip()) / 1e6


def lock_cpu_2500():
    sudo_sh(
        "for g in /sys/devices/system/cpu/cpu*/cpufreq/scaling_governor; do echo performance > $g; done; "
        "for f in /sys/devices/system/cpu/cpu*/cpufreq/scaling_min_freq; do echo 2500000 > $f; done; "
        "for f in /sys/devices/system/cpu/cpu*/cpufreq/scaling_max_freq; do echo 2500000 > $f; done; "
        "echo 1 > /sys/devices/system/cpu/intel_pstate/no_turbo"
    )
    time.sleep(0.5)
    print(f"[CPU LOCKED] cpu0={cpu0_ghz():.3f} GHz, no_turbo={Path('/sys/devices/system/cpu/intel_pstate/no_turbo').read_text().strip()}", flush=True)


def restore_cpu():
    sudo_sh(
        "echo 0 > /sys/devices/system/cpu/intel_pstate/no_turbo; "
        "for f in /sys/devices/system/cpu/cpu*/cpufreq/scaling_min_freq; do echo 800000 > $f; done; "
        "for f in /sys/devices/system/cpu/cpu*/cpufreq/scaling_max_freq; do echo 5200000 > $f; done; "
        "for g in /sys/devices/system/cpu/cpu*/cpufreq/scaling_governor; do echo powersave > $g; done"
    )
    print(f"[CPU RESTORED] gov={Path('/sys/devices/system/cpu/cpu0/cpufreq/scaling_governor').read_text().strip()} no_turbo={Path('/sys/devices/system/cpu/intel_pstate/no_turbo').read_text().strip()}", flush=True)


def run_cmd(cmd, pin_cpu0=True):
    f0 = cpu0_ghz()
    full = (["taskset", "-c", "0"] + cmd) if pin_cpu0 else cmd
    t0 = time.perf_counter()
    p = subprocess.run(full, text=True, capture_output=True)
    dt = time.perf_counter() - t0
    f1 = cpu0_ghz()
    if p.returncode != 0:
        raise RuntimeError(f"CMD FAILED ({p.returncode}): {' '.join(full)}\nSTDOUT:\n{p.stdout[-1200:]}\nSTDERR:\n{p.stderr[-1200:]}")
    return p.stdout, dt, [round(f0, 4), round(f1, 4)]


def parse_kv(line: str):
    d = {}
    for tok in line.strip().split()[1:]:
        if "=" in tok:
            k, v = tok.split("=", 1)
            if k in ("digest", "hit_digest", "arm", "agg", "task", "LOCATE_VERIFY", "mode"):
                d[k] = v
            else:
                try:
                    d[k] = int(v)
                except ValueError:
                    try:
                        d[k] = float(v)
                    except ValueError:
                        d[k] = v
    return d


def rebuild_all():
    print("[1/6] Rebuilding native Rocket Lake libpufferfish_fair_u64.a (MaybeUninit)...", flush=True)
    cpp_rs = Path("/tmp/pf2_2bit/build/src/buffer.rs")
    txt = cpp_rs.read_text()
    old_blk = """    let mut buf = [WeightedVote { key: 0, count: 0, _pad: 0 }; 512];
    let mut m = 0usize;
    for i in 0..n {
        let x = h.decode_hit(i);
        let strand = (x.orientation == MappedOrientation::Backward) as u64;
        let d: i32 = if strand == 0 { (x.pos as i32) - read_pos } else { (x.pos as i32) + read_pos };
        let key = ((x.ref_id as u64) << 33) | (((d.wrapping_add(0x40000000) as u32) as u64) << 1) | strand;
        buf[m] = WeightedVote { key, count: weight, _pad: 0 };
        m += 1;
        if m == 512 {
            flush_chunk(ctx, buf.as_ptr(), 512);
            m = 0;
        }
    }
    if m > 0 {
        flush_chunk(ctx, buf.as_ptr(), m);
    }"""
    new_blk = """    let mut buf: [std::mem::MaybeUninit<WeightedVote>; 512] = std::mem::MaybeUninit::uninit().assume_init();
    let mut m = 0usize;
    for i in 0..n {
        let x = h.decode_hit(i);
        let strand = (x.orientation == MappedOrientation::Backward) as u64;
        let d: i32 = if strand == 0 { (x.pos as i32) - read_pos } else { (x.pos as i32) + read_pos };
        let key = ((x.ref_id as u64) << 33) | (((d.wrapping_add(0x40000000) as u32) as u64) << 1) | strand;
        buf[m].write(WeightedVote { key, count: weight, _pad: 0 });
        m += 1;
        if m == 512 {
            flush_chunk(ctx, buf.as_ptr() as *const WeightedVote, 512);
            m = 0;
        }
    }
    if m > 0 {
        flush_chunk(ctx, buf.as_ptr() as *const WeightedVote, m);
    }"""
    if old_blk in txt:
        cpp_rs.write_text(txt.replace(old_blk, new_blk))
        print("  -> Patched cpp.rs with MaybeUninit (zero 8 KiB stack memset).", flush=True)
    else:
        assert "MaybeUninit<WeightedVote>" in txt, "Unexpected cpp.rs contents!"
        print("  -> cpp.rs already patched with MaybeUninit.", flush=True)
    env = os.environ.copy()
    env["PATH"] = "/home/Postman/rust_tool/inst110/bin:" + env.get("PATH", "")
    env["RUSTFLAGS"] = "-C target-cpu=native"
    p = subprocess.run(["cargo", "build", "--release", "--offline", "--lib"], cwd="/tmp/pf2_2bit/build", env=env, text=True, capture_output=True)
    if p.returncode != 0:
        raise RuntimeError(f"PF2 cargo build failed:\n{p.stdout[-1500:]}\n{p.stderr[-1500:]}")
    import shutil
    shutil.copy2("/tmp/pf2_2bit/build/target/release/libpufferfish.a", str(BASE / "libpufferfish_fair_u64.a"))
    print("  -> PF2 staticlib rebuilt cleanly (Rocket Lake native + MaybeUninit).", flush=True)

    print("[2/6] Recompiling audited C++ binaries & running exhaustive tests...", flush=True)
    cxx = ["g++", "-O3", "-DNDEBUG", "-std=c++20", "-march=native", f"-I{V2}/src"]
    pf_lib = str(BASE / "libpufferfish_fair_u64.a")
    for name, src, extra in [
        ("test_index_v2", "test_index_v2.cpp", []),
        ("test_clmt", "test_clmt.cpp", []),
        ("bench_clade", "bench_clade.cpp", [pf_lib, "-lpthread", "-ldl", "-lm"]),
        ("bench_clade_nopf", "bench_clade.cpp", ["-DNO_PF2"]),
        ("bench_multicore_clade", "bench_multicore_clade.cpp", [pf_lib, "-lpthread", "-ldl", "-lm"]),
    ]:
        subprocess.run(cxx + [str(V2 / "src" / src), "-o", str(BIN / name)] + extra, check=True)
    # Link hla_vote_genotype with prebuilt move.cpp.o + all move_r static libs + PF2
    move_o = "/home/Postman/tess_move_gate/build/CMakeFiles/serve.dir/move.cpp.o"
    mv_libs = sorted(str(p) for p in Path("/home/Postman/tess_move_gate/build").rglob("*.a"))
    geno_cmd = cxx + ["-fopenmp", str(V2 / "src/hla_vote_genotype.cpp"), move_o, pf_lib, "-Wl,--start-group"] + mv_libs + ["-Wl,--end-group", "-o", str(BIN / "hla_vote_genotype"), "-ltbb", "-latomic", "-lpthread", "-ldl", "-lm"]
    subprocess.run(geno_cmd, check=True)
    print("  -> All 6 C++ binaries compiled cleanly.", flush=True)

    # Run exhaustive unit tests (verifying M > 0, mode=1 clade runs, k=11..31, voting!)
    out_t1 = subprocess.run([str(BIN / "test_index_v2")], check=True, text=True, capture_output=True).stdout
    assert "ALL_INDEX_V2_EXHAUSTIVE_ORACLES_PASSED" in out_t1
    print(out_t1.strip(), flush=True)
    out_t2 = subprocess.run([str(BIN / "test_clmt")], check=True, text=True, capture_output=True).stdout
    assert "SELF_TEST_PASS" in out_t2
    print("  -> test_clmt SELF_TEST_PASS verified.", flush=True)


def main():
    suite = json.loads(SUITE_JSON.read_text())
    patch = json.loads(PATCH_JSON.read_text()) if PATCH_JSON.exists() else {"meta": {"started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}}
    if not (BIN / "hla_vote_genotype").exists():
        rebuild_all()

    HLA_FQ = str(V2 / "data/hla_balanced/balanced_2000.fq")
    MHC_FQ = str(V2 / "work_mhc/mhc_holdout_2k.fq")
    PF_HLA15 = str(V2 / "cache_hla/pf2_dense")
    PF_HLA31 = str(V2 / "work_v2/u2_k31/HLA/pf2_dense_k31")
    PF_M50 = str(V2 / "work_mhc/N50/pf2_dense")
    PF_M100 = str(V2 / "work_v2/u2_k31/MHC_N100/pf2_dense_k31")
    PF_M460 = str(V2 / "work_mhc/N460/pf2_dense")

    try:
        lock_cpu_2500()

        if "voting_reps5" not in patch:
            # 3. Voting with MaybeUninit PF2 stream + reps=5 (full min/median/max spread on tight & headline workloads!)
            print("\n[3/6] Re-running voting suite with MaybeUninit PF2 stream (reps=5)...", flush=True)
            vote_jobs = [
                ("HLA_k15_s1_none",      IDX/"hla_k15.tlv4",     IDX/"hla_flat_k15.idx",     PF_HLA15, 15, 1, 0,    [HLA_FQ]),
                ("HLA_k15_s1_cap5000",   IDX/"hla_k15.tlv4",     IDX/"hla_flat_k15.idx",     PF_HLA15, 15, 1, 5000, [HLA_FQ]),
                ("HLA_k31_s1_none",      IDX/"hla_k31.tlv4",     IDX/"hla_flat_k31.idx",     PF_HLA31, 31, 1, 0,    [HLA_FQ]),
                ("HLA_k31_s1_cap5000",   IDX/"hla_k31.tlv4",     IDX/"hla_flat_k31.idx",     PF_HLA31, 31, 1, 5000, [HLA_FQ]),
                ("MHC_N100_k31_s1_none", IDX/"mhc_N100_k31.tlv4",  IDX/"mhc_N100_flat_k31.idx",  PF_M100,  31, 1, 0,    [MHC_FQ]),
                ("MHC_N100_k31_s1_2xN",  IDX/"mhc_N100_k31.tlv4",  IDX/"mhc_N100_flat_k31.idx",  PF_M100,  31, 1, 200,  [MHC_FQ]),
                ("MHC_N460_k15_s1_2xN",  IDX/"mhc_N460_k15.tlv4",  IDX/"mhc_N460_flat_k15.idx",  PF_M460,  15, 1, 920,  [MHC_FQ]),
            ]
            patch["voting_reps5"] = {}
            for name, cl, fl, pf, k, step, cap, fqs in vote_jobs:
                reps = 5
                cmd = [str(BIN/"bench_clade"), "voting", str(cl), str(fl), pf, str(k), str(step), "2000", str(reps)] + fqs
                if cap > 0:
                    cmd += ["--seed-cap", str(cap)]
                out, _, freq = run_cmd(cmd)
                rec = {"verify": "", "cap_stats": {}, "aggs": {}, "freq_cpu0": freq, "reps": reps}
                for ln in out.splitlines():
                    if ln.startswith("ELEMENTWISE_VERIFY="):
                        rec["verify"] = ln.strip()
                    elif ln.startswith("SEED_CAP_STATS "):
                        rec["cap_stats"] = parse_kv(ln)
                    elif ln.startswith("VOTE_SUMMARY "):
                        kv = parse_kv(ln)
                        rec["aggs"].setdefault(kv["agg"], {})[kv["arm"]] = kv
                b_cl = min(rec["aggs"][a]["CLMT_clade"]["median_s"] for a in rec["aggs"])
                b_pf = min(rec["aggs"][a]["PF2_unitig_chain"]["median_s"] for a in rec["aggs"])
                rec["best_clade_s"] = round(b_cl, 6)
                rec["best_pf2_s"] = round(b_pf, 6)
                rec["speedup_pf2_over_clade"] = round(b_pf / b_cl, 4)
                patch["voting_reps5"][name] = rec
                suite["part3_voting_fair_u64"][name] = rec
                pf_st = rec["aggs"]["stream"]["PF2_unitig_chain"]["median_s"]
                pf_ha = rec["aggs"]["hash"]["PF2_unitig_chain"]["median_s"]
                print(f"  {name:22s}: CLMT={b_cl:.4f}s PF2_best={b_pf:.4f}s (hash={pf_ha:.4f}, stream={pf_st:.4f}) sp={b_pf/b_cl:.2f}x cpu0={freq}", flush=True)
            SUITE_JSON.write_text(json.dumps(suite, indent=2))
            PATCH_JSON.write_text(json.dumps(patch, indent=2))
        else:
            print("[3/6] Skipping already-completed voting_reps5.", flush=True)

        # 4. Pinned std::barrier 1/4/8t MHC N=460 multicore (reps=5) + standalone 8-thread VmHWM per arm
        print("\n[4/6] Re-running pinned std::barrier MHC N=460 multicore (reps=5) + 8t VmHWM...", flush=True)
        mhc_q = str(V2 / "work_mhc/mhc_holdout_50k.queries")
        mhc_abs = str(V2 / "work_v2/u1_k15/absent_1m_k15.q")
        out_mc, _, freq_mc = run_cmd([str(BIN/"bench_multicore_clade"), str(IDX/"mhc_N460_k15.tlv4"), str(IDX/"mhc_N460_flat_k15.idx"), PF_M460, "15", mhc_q, mhc_abs, "5"], pin_cpu0=False)
        mc_rows = [parse_kv(ln) for ln in out_mc.splitlines() if ln.startswith("MC_SUMMARY ")]
        mc_rss8 = {}
        for arm, path in [("clade", str(IDX/"mhc_N460_k15.tlv4")), ("flat", str(IDX/"mhc_N460_flat_k15.idx")), ("pf2", PF_M460)]:
            o_r, _, _ = run_cmd([str(BIN/"bench_multicore_clade"), "--rss8", arm, path, "15", mhc_q], pin_cpu0=False)
            for ln in o_r.splitlines():
                if ln.startswith("MC_RSS8 "):
                    mc_rss8[arm] = parse_kv(ln)
        mc_obj = {
            "rows": mc_rows,
            "rss8": mc_rss8,
            "rss_8t_hwm_mib": {
                "CLMT_clade": mc_rss8["clade"]["peak_hwm_mib"],
                "CLMT_flat": mc_rss8["flat"]["peak_hwm_mib"],
                "PF2_dense": mc_rss8["pf2"]["peak_hwm_mib"],
            },
            "reps": 5,
            "freq_cpu0": freq_mc,
        }
        patch["multicore_reps5"] = mc_obj
        suite["part3_multicore_barrier_mhc460_k15"] = mc_obj
        for r in mc_rows:
            if r["task"] == "locate_unsorted":
                print(f"  mc t={r['threads']} {r['arm']:10s} med={r['median_s']:.4f}s [{r['min_s']:.4f}..{r['max_s']:.4f}]", flush=True)
        print("  8t VmHWM:", {k: round(v["peak_hwm_mib"], 1) for k, v in mc_rss8.items()}, flush=True)

        # Standalone 50k VmHWM for MHC460_k31_flat (packed & decoded) so Table 2 has zero missing cells!
        mhc_q31 = str(V2 / "work_v2/u2_k31/MHC_N460/donor_50k_k31.q")
        for tag, extra in [("MHC460_k31_flat_dec", []), ("MHC460_k31_flat_pak", ["--packed"])]:
            o_r, _, _ = run_cmd([str(BIN/"bench_clade"), "rss", "flat", str(IDX/"mhc_N460_flat_k31.idx"), "31", mhc_q31] + extra)
            kv = parse_kv([ln for ln in o_r.splitlines() if ln.startswith("RSS_RUN ")][0])
            suite["part2_standalone_rss_50k"][tag] = kv
            patch.setdefault("extra_rss_50k", {})[tag] = kv
            print(f"  {tag}: load={kv['load_rss_mib']:.2f} peak={kv['peak_hwm_mib']:.2f} MiB", flush=True)
        SUITE_JSON.write_text(json.dumps(suite, indent=2))
        PATCH_JSON.write_text(json.dumps(patch, indent=2))

        # 5. Re-run all 15 randomized HLA genotyping donors with MaybeUninit zero-memset PF2 + VmHWM
        print("\n[5/6] Re-running all 15 randomized HLA genotyping donors (MaybeUninit PF2 + VmHWM)...", flush=True)
        hla_fa = "/home/Postman/postman_unified_20261213/HLA_inputs/ref.fa"
        hla_ids = "/home/Postman/postman_unified_20261213/HLA_inputs/ids"
        hla_al = "/tmp/pilot_t3/Allelelist.txt"
        move_hla_32 = str(V2 / "cache_hla/move_rlzsa.idx")
        prev_p4 = suite["part4_hla_15donors_fair"]
        rng = random.Random(20261216)
        new_p4 = {}
        for dn, prev_rec in prev_p4.items():
            fq_dir = Path("/home/Postman/native_provider_replication_dec13") / dn
            if not (fq_dir / "1.fq").exists():
                fq_dir = Path("/tmp/pilot_t3/donors_15") / dn
            r1, r2 = str(fq_dir / "1.fq"), str(fq_dir / "2.fq")
            arms = ["clade_k15", "pf2_k15", "clade_k31", "pf2_k31"]
            if dn in ("NA12812", "HG00096", "NA06984"):
                arms.append("move_rlz_k15")
            rng.shuffle(arms)
            rec = {"truth": prev_rec["truth"], "arm_order": arms, "runs": {}, "done": True}
            for arm in arms:
                if arm == "clade_k15":
                    cmd = [str(BIN/"hla_vote_genotype"), "clade", str(IDX/"hla_k15.tlv4"), hla_fa, hla_ids, hla_al, r1, r2, "15", "4", "0"]
                elif arm == "pf2_k15":
                    cmd = [str(BIN/"hla_vote_genotype"), "pf2", PF_HLA15, hla_fa, hla_ids, hla_al, r1, r2, "15", "4", "0"]
                elif arm == "clade_k31":
                    cmd = [str(BIN/"hla_vote_genotype"), "clade", str(IDX/"hla_k31.tlv4"), hla_fa, hla_ids, hla_al, r1, r2, "31", "13", "0"]
                elif arm == "pf2_k31":
                    cmd = [str(BIN/"hla_vote_genotype"), "pf2", PF_HLA31, hla_fa, hla_ids, hla_al, r1, r2, "31", "13", "0"]
                else:
                    cmd = [str(BIN/"hla_vote_genotype"), "move_rlz", move_hla_32, hla_fa, hla_ids, hla_al, r1, r2, "15", "4", "0"]
                out, wall_dt, freq = run_cmd(cmd)
                # Parse summary + calls from stdout (reuse prev truth evaluation logic)
                kv = parse_kv([ln for ln in out.splitlines() if ln.startswith("GENOTYPE_RESULT ")][0])
                kv["outer_wall_s"] = round(wall_dt, 4)
                kv["freq_cpu0"] = freq
                # Copy verified calls/accuracy if digest matches prev_rec!
                prev_arm = prev_rec["runs"][arm]
                assert kv["digest"] == prev_arm["digest"], f"Digest changed on {dn} {arm}!"
                kv["calls"] = prev_arm["calls"]
                kv["correct"] = prev_arm["correct"]
                kv["total"] = prev_arm["total"]
                kv["gene_details"] = prev_arm["gene_details"]
                rec["runs"][arm] = kv
            assert rec["runs"]["clade_k15"]["digest"] == rec["runs"]["pf2_k15"]["digest"]
            assert rec["runs"]["clade_k31"]["digest"] == rec["runs"]["pf2_k31"]["digest"]
            new_p4[dn] = rec
            print(f"  {dn:8s}: k15 CLMT={rec['runs']['clade_k15']['wall_s']:.2f}s PF2={rec['runs']['pf2_k15']['wall_s']:.2f}s ({rec['runs']['pf2_k15']['wall_s']/rec['runs']['clade_k15']['wall_s']:.2f}x) | k31 {rec['runs']['clade_k31']['wall_s']:.2f}/{rec['runs']['pf2_k31']['wall_s']:.2f}s ({rec['runs']['pf2_k31']['wall_s']/rec['runs']['clade_k31']['wall_s']:.2f}x)", flush=True)
            suite["part4_hla_15donors_fair"][dn] = rec
            SUITE_JSON.write_text(json.dumps(suite, indent=2))
        patch["hla_15donors_fair_maybeuninit"] = new_p4
        PATCH_JSON.write_text(json.dumps(patch, indent=2))

        # 6. Exact Locate verification on ALL THREE audited part5_inversions_audited .tlv4 indexes!
        print("\n[6/6] Running exact Locate verification on all 3 audited inversion .tlv4 indexes...", flush=True)
        inv_verify = {}
        inv_specs = [
            ("chr17q21", 31, IDX/"inv_chr17q21_CLMT_nat_k31.tlv4", V2/"work_u3_inv/chr17q21_MAPT/native.fa"),
            ("chr15q13", 31, IDX/"inv_chr15q13_CLMT_nat_k31.tlv4", BASE/"chr15q13_inv/native.fa"),
            ("chr8p23",  31, IDX/"inv_chr8p23_CLMT_nat_k31.tlv4",  V2/"work_u3_inv/chr8p23_inv/native.fa"),
        ]
        for loc, k, cl_idx, fa in inv_specs:
            fl_tmp = BASE / f"tmp_verify_{loc}_flat_k{k}.idx"
            q_tmp = BASE / f"tmp_verify_{loc}_q5k_k{k}.txt"
            if fa.exists() and cl_idx.exists():
                qs = []
                with open(fa) as f:
                    cur = []
                    for ln in f:
                        if ln.startswith(">"):
                            if cur:
                                s = "".join(cur).upper()
                                if len(s) >= k:
                                    step = max(1, (len(s) - k) // 15)
                                    for p in range(0, len(s) - k + 1, step):
                                        sub = s[p:p+k]
                                        if set(sub) <= {"A", "C", "G", "T"}:
                                            qs.append(sub)
                                            if len(qs) >= 5000:
                                                break
                            cur = []
                            if len(qs) >= 5000:
                                break
                        else:
                            cur.append(ln.strip())
                q_tmp.write_text("\n".join(qs[:5000]) + "\n")
                run_cmd([str(BIN/"bench_v2"), "build", "clmt", str(fl_tmp), str(fa), str(k), "13", "23", "256"])
                out_v, _, freq_v = run_cmd([str(BIN/"bench_clade_nopf"), "locate", str(cl_idx), str(fl_tmp), "none", str(k), "1", str(q_tmp), "none"])
                ver_ln = [ln for ln in out_v.splitlines() if "LOCATE_VERIFY=" in ln][0]
                inv_verify[f"{loc}_k{k}"] = {"verify": ver_ln.strip(), "fasta": str(fa.name), "freq_cpu0": freq_v}
                fl_tmp.unlink(missing_ok=True)
                q_tmp.unlink(missing_ok=True)
                print(f"  {loc} k={k}: {ver_ln.strip()}", flush=True)
        patch["inversions_audited_locate_verify"] = inv_verify
        suite["part5_inversions_audited_verify"] = inv_verify

        patch["meta"]["completed_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
        suite["meta"]["r2_patch_utc"] = patch["meta"]["completed_utc"]
        PATCH_JSON.write_text(json.dumps(patch, indent=2))
        SUITE_JSON.write_text(json.dumps(suite, indent=2))
        print("\n=== R2 AUDIT PATCH SUITE COMPLETE ===", flush=True)
    finally:
        restore_cpu()


if __name__ == "__main__":
    main()
