#!/usr/bin/env python3
"""Fixed-L, Fixed-N Population-Fragmentation Scaling Experiment (Proposition 2B verification).
Varies private SNP count B in {0, 4, 8, 16, 32, 64, 128, 180} on N=200 sequences of FIXED length L=3,000 bp
(both aligned and phase-shifted by 0..47 bp flanking indels), measuring exact logical occurrences and
serialized bytes for Pufferfish2 dense, Pufferfish2 strided-bv s=4, TessLocate CDC, and TessLocate REG48."""
from pathlib import Path
import json, os, random, re, shutil, subprocess as sp

REPO = Path(__file__).resolve().parent.parent
OUT_DIR = Path(os.environ.get("TESSLOCATE_RESULTS_DIR", REPO / "results"))
WORK = Path(os.environ.get("TESSLOCATE_WORK_DIR", REPO / "build/pop_frag_work"))
PF_BIN = Path(os.environ.get("PF2_BIN", "pufferfish"))
SP_BIN = Path(os.environ.get("PF2_SPARSIFY_BIN", "sparsify_ctg_table"))
BP_BIN = Path(os.environ.get("BUILD_PANEL_BIN", REPO / "build/build_panel"))
PF2_DENSE_NEEDED = (
    "info.json mphf.bin seq.bin refseq.bin reflengths.bin refAccumLengths.bin "
    "complete_ref_lens.bin rank.bin pos.bin ctable.bin ctg_offsets.bin"
).split()

def run(cmd, cwd=None):
    r = sp.run(list(map(str, cmd)), cwd=cwd, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError((cmd, r.returncode, r.stdout[-1000:], r.stderr[-2000:]))
    return r.stdout + "\n" + r.stderr

def make_panel(rng_seed, N, L, B, shift_phases):
    rng = random.Random(rng_seed)
    bases = "ACGT"
    # Generate a fixed-length L=3000 non-repetitive random backbone
    backbone = [rng.choice(bases) for _ in range(L)]
    # Pick B interior sites spaced >= k+1 = 16 bp apart inside [60, L - 60] so adjacent bubbles never merge
    usable = list(range(60, L - 60, 16))
    assert B <= len(usable), (B, len(usable))
    sites = sorted(rng.sample(usable, B)) if B > 0 else []
    records = []
    for i in range(N):
        seq = list(backbone)
        if i < B:
            pos = sites[i]
            orig = seq[pos]
            seq[pos] = bases[(bases.index(orig) + 1) % 4]
        s = "".join(seq)
        if shift_phases:
            # Add 48 bp of private flanking sequence split (left = i % 48, right = 48 - left) so total length is fixed L + 48
            flank = "".join(rng.choice(bases) for _ in range(48))
            lf = i % 48
            s = flank[:lf] + s + flank[lf:]
        records.append((f"seq_{i:03d}", s))
    return records

def measure_case(case_name, records, B, N, L, shifted):
    d = WORK / case_name
    if d.exists():
        shutil.rmtree(d)
    d.mkdir(parents=True)
    fa = d / "ref.fa"
    fa.write_text("".join(f">{n}\n{s}\n" for n, s in records))
    # Build CDC (0) and REG48 (48)
    cdc_out = run([BP_BIN, fa, "0", "0", d / "cdc.idx", case_name], cwd=d).strip().splitlines()[-1].split(",")
    reg_out = run([BP_BIN, fa, "48", "48", d / "reg48.idx", case_name], cwd=d).strip().splitlines()[-1].split(",")
    # Build PF2 dense & sbv4
    pf_log = run([PF_BIN, "index", "-r", fa, "-o", d / "dense_raw", "-k", "15", "-p", "1", "--noClip", "--keepDuplicates", "--keepFixedFasta"], cwd=d)
    m_ctg = re.search(r"Total # of Contigs\s*:\s*(\d+)", pf_log)
    m_occ = re.search(r"Total # of contig vec entries:\s*(\d+)", pf_log)
    dense_bytes = sum((d / "dense_raw" / f).stat().st_size for f in PF2_DENSE_NEEDED if (d / "dense_raw" / f).exists())
    run([SP_BIN, "-i", d / "dense_raw", "-o", d / "sbv4", "strided-bv", "--stride", "4"], cwd=d)
    sbv4_bytes = sum(f.stat().st_size for f in (d / "sbv4").rglob("*") if f.is_file() and not f.is_symlink())
    # Exact logical origins for CDC & REG48 via tiny binary inspect or Python struct? Wait: build_panel prints:
    # panel,width,tiles,heavy,prom_bytes,light_bytes,other_bytes,total_bytes
    # Let's also read exact total_origins from index header via quick C++ or struct! Actually let's check index.inc load format:
    # Even simpler: count origins directly by running our existing exp3/serve or parsing build_panel! Wait: serve_packed stats prints tiles origins heavy!
    shutil.rmtree(d / "dense_raw")
    shutil.rmtree(d / "sbv4")
    return {
        "case": case_name, "N": N, "L": L, "B": B, "shifted": shifted,
        "cdc_tiles": int(cdc_out[2]), "cdc_heavy": int(cdc_out[3]), "cdc_bytes": int(cdc_out[7]),
        "reg48_tiles": int(reg_out[2]), "reg48_heavy": int(reg_out[3]), "reg48_bytes": int(reg_out[7]),
        "pf2_unitigs": int(m_ctg.group(1)), "pf2_occs": int(m_occ.group(1)),
        "pf2_dense_bytes": dense_bytes, "pf2_sbv4_bytes": sbv4_bytes,
    }

def main():
    if WORK.exists():
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True)
    # Build a tiny 10-line origin-counter binary using index.inc
    inc = str(REPO / "src/index.inc")
    (WORK / "stat_idx.cpp").write_text(f'#include "{inc}"\nint main(int c,char**v){{Index x;x.load(v[1]);cout<<x.valid_starts.size()<<" "<<(x.origins_begin.empty()?0:x.origins_begin.back())<<" "<<x.heavy.size()<<"\\n";}}\n')
    run(["g++", "-std=c++20", "-O2", "-DADDRESSES=0", "-DORIGINS=0", WORK / "stat_idx.cpp", "-o", WORK / "stat_idx"])

    N, L = 200, 3000
    Bs = [0, 4, 8, 16, 32, 64, 128, 160]
    rows = []
    for shifted in [False, True]:
        for B in Bs:
            tag = f"{'shift' if shifted else 'align'}_B{B}"
            recs = make_panel(20261214, N, L, B, shifted)
            r = measure_case(tag, recs, B, N, L, shifted)
            c_st = run([WORK / "stat_idx", WORK / tag / "cdc.idx"]).strip().split()
            r_st = run([WORK / "stat_idx", WORK / tag / "reg48.idx"]).strip().split()
            r["cdc_origins"] = int(c_st[1])
            r["reg48_origins"] = int(r_st[1])
            rows.append(r)
            print(
                f"{tag:12s} | PF2_occs={r['pf2_occs']:6d} (N*(2B+1)={N*(2*B+1):6d}) | CDC_orig={r['cdc_origins']:6d} | "
                f"PF2_dense={r['pf2_dense_bytes']/1024:6.1f}K | PF2_sbv4={r['pf2_sbv4_bytes']/1024:6.1f}K | "
                f"CDC={r['cdc_bytes']/1024:5.1f}K | REG48={r['reg48_bytes']/1024:5.1f}K",
                flush=True,
            )
            shutil.rmtree(WORK / tag)
    (OUT_DIR / "pop_frag_results.json").write_text(json.dumps(rows, indent=2))
    print("SAVED pop_frag_results.json")

if __name__ == "__main__":
    main()
