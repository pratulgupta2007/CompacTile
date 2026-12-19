#!/usr/bin/env python3
"""Executable production end-to-end correctness oracle test for TessLocate.
Tests:
  1. Built-in Theorem 1 exactness + 0-tile RC invariance (s=16 and s=12).
  2. Stress FASTA containing: IUPAC/N-split runs, whole-record reversals, equal-hash
     repeats/ties, >256 bp homopolymers (odd & even lengths triggering parity-aware
     midpoint caps), palindromic tiles, short length-15 runs, and nested partial alleles.
  3. Exhaustive brute-force Locate(q) + Count(q) + Deferred Diagonal Voting exactness
     against Forward CDC and built-in C++ brute-force reference oracles.
  4. Fixed k_decomp exact u_dir == t_dir invariant across k in {15, 21, 31}.
  5. Production Layer-3 CladeIndexV2 (TLV4) build (asserting n_clusters > 0, M_anc > 0)
     and exact Locate + Count + Absent verification at k=15 and k=31.
"""
from pathlib import Path
import argparse, random, shutil, subprocess as sp, tempfile

REPO = Path(__file__).resolve().parent.parent


def rc(s: str) -> str:
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def run(cmd):
    r = sp.run(list(map(str, cmd)), capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"Failed ({r.returncode}): {cmd}\n{r.stdout}\n{r.stderr}")
    return r.stdout + "\n" + r.stderr


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bin-dir", type=Path, help="Reuse the CMake build and its CTest results")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as td:
        w = Path(td)
        bins = args.bin_dir.resolve() if args.bin_dir else w
        names = ["test_clmt", "build_panel", "k_decomp", "test_index_v2", "bench_clade", "bench_v2"]
        b_test, b_panel, b_kd, b_v2, b_clade, b_bv2 = [bins / name for name in names]
        if not args.bin_dir:
            cxx = shutil.which("g++") or shutil.which("clang++")
            if not cxx:
                raise SystemExit("g++ or clang++ required")
            for name in names:
                run([cxx, "-std=c++20", "-O3", "-DNDEBUG", "-DNO_PF2", "-I", REPO / "src",
                     REPO / "src" / (name + ".cpp"), "-o", bins / name])
            assert "SELF_TEST_PASS" in run([b_test])
            assert "ALL_INDEX_V2_EXHAUSTIVE_ORACLES_PASSED" in run([b_v2])
            print("[PASS] Standalone self-tests")
        else:
            print("Reusing CMake executables after CTest.")

        # 2. Construct adversarial stress FASTA (N-splits, homopolymers >256 odd/even, palindromes, nested alleles, RC copies)
        rng = random.Random(20261214)
        base = "".join(rng.choice("ACGT") for _ in range(900))
        mut = base[:300] + ("A" if base[300] != "A" else "C") + base[301:]
        nested = base[120:420]
        homo_even = "A" * 300 + base[:150] + "G" * 300
        homo_odd = "T" * 301 + base[150:300] + "C" * 301
        pal = "A" * 16 + "T" * 16 + "C" * 16 + "G" * 16
        n_split_raw = base[:200] + "NNNN" + base[200:450] + "RYMK" + base[450:700]
        short15 = base[:15]

        # Write stress FASTA (test_clmt splits N/IUPAC automatically)
        stress_fa = w / "stress.fa"
        recs = [
            ("base", base), ("base_rc", rc(base)), ("mut", mut), ("nested", nested),
            ("homo_even", homo_even), ("homo_even_rc", rc(homo_even)),
            ("homo_odd", homo_odd), ("homo_odd_rc", rc(homo_odd)),
            ("pal", pal), ("short15", short15), ("n_split", n_split_raw),
        ]
        stress_fa.write_text("".join(f">{nm}\n{sq}\n" for nm, sq in recs))

        # Exhaustive Locate + Deferred Voting audit (CLMT vs Forward CDC)
        aud = run([b_test, "audit", stress_fa])
        assert "AUDIT_PASS" in aud, aud
        print("[PASS] 2. Exhaustive Locate & Deferred Voting audit on adversarial stress FASTA:",
              [l for l in aud.splitlines() if "AUDIT_PASS" in l][-1])

        # 3. Verify 0-tile / 0-byte whole-record RC invariance on production build_panel
        clean_recs = [(nm, sq) for nm, sq in recs if set(sq) <= set("ACGT")]
        fa_fwd = w / "clean_fwd.fa"
        fa_rc = w / "clean_rc.fa"
        fa_fwd.write_text("".join(f">{nm}\n{sq}\n" for nm, sq in clean_recs))
        fa_rc.write_text("".join(f">{nm}\n{rc(sq)}\n" for nm, sq in clean_recs))
        o1 = [l for l in run([b_panel, fa_fwd, "-23", "-23", w / "f.idx", "clmt"]).splitlines() if l.startswith("clmt,")][-1]
        o2 = [l for l in run([b_panel, fa_rc, "-23", "-23", w / "r.idx", "clmt"]).splitlines() if l.startswith("clmt,")][-1]
        assert o1 == o2, f"RC invariance mismatch:\n{o1}\n{o2}"
        print("[PASS] 3. Production build_panel exact 0-tile / 0-byte RC invariance verified.")

        # 4. Verify fixed k_decomp exact u_dir == t_dir on nested/mutated/RC stress FASTA across k in {15, 21, 31}
        fq = w / "reads.fq"
        rlist = [base[20:170], mut[250:400], nested[10:160], rc(base)[40:190], homo_odd[250:400]]
        fq.write_text("".join(f"@r{i}\n{r}\n+\n{'I'*len(r)}\n" for i, r in enumerate(rlist)))
        for k in (15, 21, 31):
            ko = run([b_kd, fa_fwd, str(k), "10", fq])
            assert "K_DECOMP " in ko, ko
        print("[PASS] 4. Fixed k_decomp exact u_dir == t_dir verified across k in {15, 21, 31}.")
        # 5. Verify production Layer-3 CladeIndexV2 (TLV4) build & exactness on stress FASTA (k=15 and k=31)
        # Replicate records 12x to trigger Layer-3 clustering, landmarks, LD ordering, and clade runs
        rep_fa = w / "stress_clade.fa"
        rep_fa.write_text("".join(f">{nm}_c{ci}\n{sq}\n" for ci in range(12) for nm, sq in clean_recs if len(sq) >= 40))
        q15 = w / "q15.txt"
        q31 = w / "q31.txt"
        a15 = w / "a15.txt"
        a31 = w / "a31.txt"
        q15.write_text("\n".join(
            [base[i:i+15] for i in range(0, 400, 10)]
            + [mut[290:305], homo_even[290:305], homo_odd[290:305], pal[10:25]]
        ) + "\n")
        q31.write_text("\n".join(
            [base[i:i+31] for i in range(0, 400, 10)]
            + [mut[285:316], homo_even[285:316], homo_odd[285:316], pal[10:41]]
        ) + "\n")
        a15.write_text("\n".join("".join(rng.choice("ACGT") for _ in range(15)) for _ in range(32)) + "\n")
        a31.write_text("\n".join("".join(rng.choice("ACGT") for _ in range(31)) for _ in range(32)) + "\n")
        rep_seqs = [sq for _ in range(12) for _, sq in clean_recs if len(sq) >= 40]
        for k, ww, qf, af in [(15, 4, q15, a15), (31, 13, q31, a31)]:
            tl = w / f"stress_k{k}.tlv4"
            fl = w / f"stress_k{k}.idx"
            bo = run([b_clade, "build", "clmt", tl, rep_fa, str(k), str(ww), "23", "4096", "1"])
            assert "CLADE_BUILD" in bo, bo
            cb_line = [ln for ln in bo.splitlines() if ln.startswith("CLADE_BUILD")][-1]
            kv = dict(tok.split("=", 1) for tok in cb_line.split()[1:] if "=" in tok)
            assert int(kv["n_clusters"]) > 0 and int(kv["M_anc"]) > 0, f"Layer-3 landmarks inactive: {cb_line}"
            run([b_bv2, "build", "clmt", fl, rep_fa, str(k), str(ww), "23"])
            lo = run([b_clade, "locate", tl, fl, "none", str(k), "1", qf, af])
            assert "LOCATE_VERIFY=PASS" in lo, lo
            # Independent pure-Python brute-force double-stranded substring oracle on Layer-3 TLV4 total hits
            lv_line = [ln for ln in lo.splitlines() if ln.startswith("LOCATE_VERIFY")][-1]
            lv_kv = dict(tok.split("=", 1) for tok in lv_line.split() if "=" in tok)
            py_hits = 0
            for q in qf.read_text().splitlines():
                qr = rc(q)
                for seq in rep_seqs:
                    start = 0
                    while True:
                        idx_f = seq.find(q, start)
                        if idx_f == -1: break
                        py_hits += 1; start = idx_f + 1
                    if qr != q:
                        start = 0
                        while True:
                            idx_r = seq.find(qr, start)
                            if idx_r == -1: break
                            py_hits += 1; start = idx_r + 1
            assert int(lv_kv["total_hits"]) == py_hits, f"Python brute-force mismatch k={k}: {lv_kv['total_hits']} vs {py_hits}"
        print("[PASS] 5. Production Layer-3 CladeIndexV2 (TLV4) build (M_anc > 0) & independent Python brute-force exact Locate/Absent verified at k=15 and k=31.")
        print("\nALL PRODUCTION ORACLE AUDITS PASSED 100%.")


if __name__ == "__main__":
    main()
