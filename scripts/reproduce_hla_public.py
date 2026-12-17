#!/usr/bin/env python3
"""Relocatable, zero-hardcoded-path public IPD-IMGT/HLA reproducibility script.
Compiles TessLocate core binaries (build_panel, test_clmt, bench_clade, bench_v2) from src/,
optionally downloads public IPD-IMGT/HLA hla_gen.fasta (or accepts --fasta PATH),
normalizes into maximal ACGT runs, builds CLMT (r=23) / Forward CDC / REG20 / REG47
and Layer-3 CladeIndexV2 (TLV4, k=15 and k=31), runs the built-in self-test,
and verifies exact Locate & Count parity across Layer 3 vs flat Layer 1-2.
"""
from pathlib import Path
import argparse, json, random, shutil, subprocess as sp, sys, tempfile, urllib.request, zipfile

REPO = Path(__file__).resolve().parent.parent
HLA_PUBLIC_URL = "https://raw.githubusercontent.com/ANHIG/IMGTHLA/3660/fasta/hla_gen.fasta.zip"


def run(cmd, cwd=None):
    print("+", " ".join(map(str, cmd)), flush=True)
    r = sp.run(list(map(str, cmd)), cwd=cwd, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"Command failed ({r.returncode}):\n{r.stdout[-1000:]}\n{r.stderr[-2000:]}")
    return r.stdout + "\n" + r.stderr


def normalize_acgt_runs(in_fa: Path, out_fa: Path, min_len: int = 15):
    runs = []
    name, buf = None, []

    def flush():
        if name is None:
            return
        seq = "".join(buf).upper()
        cur = []
        sub_i = 0
        for ch in seq:
            if ch in "ACGT":
                cur.append(ch)
            else:
                if len(cur) >= min_len:
                    runs.append((f"{name}_r{sub_i}", "".join(cur)))
                    sub_i += 1
                cur = []
        if len(cur) >= min_len:
            runs.append((f"{name}_r{sub_i}", "".join(cur)))

    with in_fa.open("r", encoding="utf-8", errors="ignore") as f:
        for ln in f:
            ln = ln.strip()
            if not ln:
                continue
            if ln.startswith(">"):
                flush()
                name = ln[1:].split()[0]
                buf = []
            else:
                buf.append(ln)
    flush()
    with out_fa.open("w", encoding="utf-8") as f:
        for nm, sq in runs:
            f.write(f">{nm}\n{sq}\n")
    return len(runs), sum(len(sq) for _, sq in runs)


def main():
    ap = argparse.ArgumentParser(description="Reproduce TessLocate HLA build and exactness audit from public FASTA.")
    ap.add_argument("--fasta", type=Path, default=None, help="Path to local HLA FASTA (if omitted, downloads public IMGTHLA hla_gen.fasta)")
    ap.add_argument("--workdir", type=Path, default=None, help="Working directory (default: temporary directory)")
    ap.add_argument("--max-alleles", type=int, default=0, help="Optional cap on normalized runs for quick smoke test (0 = all)")
    ap.add_argument("--audit-subset", type=int, default=200, help="Number of runs for exhaustive Locate + voting audit")
    ap.add_argument("--out-json", type=Path, default=None, help="Optional path to persist JSON summary (kept even when --workdir is omitted)")
    args = ap.parse_args()

    tmp_ctx = tempfile.TemporaryDirectory() if args.workdir is None else None
    w = Path(tmp_ctx.name) if tmp_ctx else args.workdir.resolve()
    w.mkdir(parents=True, exist_ok=True)
    bdir = w / "bin"
    bdir.mkdir(exist_ok=True)

    # 1. Compile core zero-dependency C++20 binaries
    cxx = shutil.which("g++") or shutil.which("clang++")
    if not cxx:
        raise SystemExit("ERROR: C++20 compiler (g++ or clang++) not found on PATH.")
    for src, out in [
        ("src/test_clmt.cpp", bdir / "test_clmt"),
        ("src/build_panel.cpp", bdir / "build_panel"),
    ]:
        run([cxx, "-std=c++20", "-O3", "-DNDEBUG", "-I", REPO / "src", REPO / src, "-o", out])
    for src, out in [
        ("src/bench_clade.cpp", bdir / "bench_clade"),
        ("src/bench_v2.cpp", bdir / "bench_v2"),
    ]:
        run([cxx, "-std=c++20", "-O3", "-DNDEBUG", "-DNO_PF2", "-I", REPO / "src", REPO / src, "-o", out])

    # 2. Run built-in zero-arg Theorem 1 self-test
    st_out = run([bdir / "test_clmt"])
    assert "SELF_TEST_PASS" in st_out, st_out
    print("[PASS] Built-in Theorem 1 self-test passed.")

    # 3. Obtain & normalize HLA FASTA (pinned IPD-IMGT/HLA release 3.66.0 zip)
    raw_fa = args.fasta.resolve() if args.fasta else (w / "hla_gen.fasta")
    if not raw_fa.exists():
        zip_p = w / "hla_gen.fasta.zip"
        print(f"Downloading pinned IPD-IMGT/HLA v3.66.0 FASTA zip from {HLA_PUBLIC_URL} ...", flush=True)
        urllib.request.urlretrieve(HLA_PUBLIC_URL, zip_p)
        with zipfile.ZipFile(zip_p, "r") as zf:
            members = [m for m in zf.namelist() if m.endswith(".fasta") or m.endswith(".fa")]
            assert members, f"No FASTA found in {zip_p}"
            raw_fa.write_bytes(zf.read(members[0]))
    norm_fa = w / "hla_norm.fa"
    n_runs, tot_bp = normalize_acgt_runs(raw_fa, norm_fa)
    if args.max_alleles > 0 and n_runs > args.max_alleles:
        lines = norm_fa.read_text().splitlines()[: args.max_alleles * 2]
        norm_fa.write_text("\n".join(lines) + "\n")
        n_runs = args.max_alleles
        tot_bp = sum(len(ln) for ln in lines[1::2])
    print(f"Normalized HLA FASTA: {n_runs:,} ACGT runs, {tot_bp:,} bp.", flush=True)

    # 4. Build CLMT (r=23), Forward CDC (min=32), REG20, REG47 on identical codec
    summary = {}
    for label, w1, w2 in [("clmt_r23", "-23", "-23"), ("cdc_m32", "0", "0"), ("reg20", "20", "20"), ("reg47", "47", "47")]:
        out = run([bdir / "build_panel", norm_fa, w1, w2, w / f"{label}.idx", label])
        ln = [l for l in out.splitlines() if l.startswith(label + ",")][-1]
        p = ln.split(",")
        summary[label] = {
            "distinct_tiles": int(p[2]), "heavy_anchors": int(p[3]),
            "deployed_bytes": int(p[7]), "deployed_mib": round(int(p[7]) / 1048576.0, 2),
        }
        print(f"  [{label}] tiles={p[2]} heavy={p[3]} size={int(p[7])/1048576:.2f} MiB", flush=True)

    # 4B. Build & verify production Layer-3 CladeIndexV2 (TLV4) vs flat IndexV2 at k=15 (w=4) and k=31 (w=13)
    rng = random.Random(20261215)
    norm_seqs = [ln for ln in norm_fa.read_text().splitlines() if ln and not ln.startswith(">")]
    for k, ww in [(15, 4), (31, 13)]:
        tlv4_p = w / f"hla_k{k}.tlv4"
        flat_p = w / f"hla_k{k}.idx"
        out = run([bdir / "bench_clade", "build", "clmt", tlv4_p, norm_fa, str(k), str(ww), "23", "4096", "1"])
        ln = [l for l in out.splitlines() if l.startswith("CLADE_BUILD")][-1]
        kv = dict(tok.split("=", 1) for tok in ln.split() if "=" in tok)
        run([bdir / "bench_v2", "build", "clmt", flat_p, norm_fa, str(k), str(ww), "23"])
        # Sample 1,000 k-mers across runs and verify exact Layer-3 vs Flat Locate & Count parity
        q_p = w / f"hla_verify_k{k}.q"
        qs = []
        long_seqs = [s for s in norm_seqs if len(s) >= k]
        for _ in range(1000):
            s = long_seqs[rng.randrange(len(long_seqs))]
            p0 = rng.randrange(len(s) - k + 1)
            qs.append(s[p0 : p0 + k])
        q_p.write_text("\n".join(qs) + "\n")
        vout = run([bdir / "bench_clade", "locate", tlv4_p, flat_p, "none", str(k), "1", q_p, "none"])
        assert "LOCATE_VERIFY=PASS" in vout, vout
        vln = [l for l in vout.splitlines() if l.startswith("LOCATE_VERIFY=PASS")][-1]
        summary[f"clmt_clade_k{k}"] = {
            "distinct_tiles": int(kv["tiles"]),
            "bytes": int(kv["bytes"]),
            "disk_mib": float(kv["bytes_mib"]),
            "build_s": float(kv["total_build_s"]),
            "locate_verify": vln,
        }
        print(f"  [clmt_clade_k{k}] tiles={kv['tiles']} size={kv['bytes_mib']} MiB build={kv['total_build_s']} s ({vln})", flush=True)

    # 5. Exhaustive Locate + Deferred Voting audit on subset
    sub_fa = w / "hla_audit_sub.fa"
    lines = norm_fa.read_text().splitlines()
    sub_fa.write_text("\n".join(lines[: args.audit_subset * 2]) + "\n")
    aud = run([bdir / "test_clmt", "audit", sub_fa])
    assert "AUDIT_PASS" in aud, aud
    print("[PASS] Exhaustive Locate + Deferred Voting audit:", [l for l in aud.splitlines() if "AUDIT_PASS" in l][-1])

    payload = json.dumps({"n_runs": n_runs, "total_bp": tot_bp, "builds": summary}, indent=2) + "\n"
    out_json = args.out_json.resolve() if args.out_json else (w / "reproduce_hla_summary.json")
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(payload)
    print(f"Wrote {out_json}")
    if tmp_ctx:
        tmp_ctx.cleanup()


if __name__ == "__main__":
    main()
