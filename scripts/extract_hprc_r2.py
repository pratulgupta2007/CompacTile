#!/usr/bin/env python3
"""Extract intact HPRC Release 2 chr19 (N=442, 27.08 Gbp), chr21 (N=458, 18.38 Gbp),
and 10 intact whole-human haplotypes (WG10, 30.08 Gbp) directly from HPRC_r2_assemblies_0.6.1.agc
using agc getctg / agc getset, plus nested N-ladders and SHA-256 manifests."""
import csv, hashlib, os, shutil, subprocess as sp, sys
from pathlib import Path

ROOT = Path(os.environ.get("COMPACTILE_HPRC_DIR", Path.home() / "compactile_data/hprc_r2"))
AGC_BIN = os.environ.get("AGC_BIN", shutil.which("agc") or "agc")
AGC_FILE = str(ROOT / "HPRC_r2_assemblies_0.6.1.agc")

# Map assembly_name -> AGC sample name (exact or prefix match!)
agc_samples = [ln.strip() for ln in sp.check_output([AGC_BIN, "listset", AGC_FILE], text=True).splitlines() if ln.strip()]
print(f"AGC archive contains {len(agc_samples)} samples. First 5: {agc_samples[:5]}", flush=True)
sample_set = set(agc_samples)

def resolve_agc_sample(sid: str, hap: str, asm: str) -> str:
    if asm in sample_set:
        return asm
    # Try matching by sample_id + pat/mat/hap1/hap2
    cands = [s for s in agc_samples if s.startswith(sid + "_") or s.startswith(sid + ".") or s == sid]
    if len(cands) == 1:
        return cands[0]
    for s in cands:
        if hap == "1" and ("pat" in s or "hap1" in s or "_1" in s):
            return s
        if hap == "2" and ("mat" in s or "hap2" in s or "_2" in s):
            return s
    # Fallback: match by prefix up to _hprc
    pref = asm.split("_hprc")[0]
    for s in cands:
        if s.startswith(pref):
            return s
    return ""

def extract_chrom(manifest_tsv: Path, out_fa: Path, ladder_ns):
    rows = list(csv.DictReader(open(manifest_tsv), delimiter="\t"))
    # Build contig query specs: "contig@sample" for agc getctg!
    # First check one sample's contig naming in AGC
    first_samp = resolve_agc_sample(rows[0]["sample_id"], rows[0]["haplotype"], rows[0]["assembly_name"])
    assert first_samp, f"Cannot resolve AGC sample for {rows[0]}"
    sample_ctgs = sp.check_output([AGC_BIN, "listctg", AGC_FILE, first_samp], text=True).splitlines()
    print(f"Sample {first_samp} has {len(sample_ctgs)} contigs in AGC; first 3: {sample_ctgs[:3]}", flush=True)

    # Check if AGC contig names match manifest contig_id verbatim or strip sample#hap# prefix
    cid0 = rows[0]["contig_id"]
    strip_prefix = False
    if cid0 not in sample_ctgs and cid0.split("#")[-1] in sample_ctgs:
        strip_prefix = True
        print("  Note: AGC stores bare contig IDs (stripping sample#hap# prefix)", flush=True)

    specs = []
    resolved_rows = []
    skipped = 0
    for r in rows:
        samp = resolve_agc_sample(r["sample_id"], r["haplotype"], r["assembly_name"])
        if not samp:
            skipped += 1
            continue
        cid = r["contig_id"].split("#")[-1] if strip_prefix else r["contig_id"]
        specs.append(f"{cid}@{samp}")
        resolved_rows.append((r, samp, cid))
    print(f"Extracting {len(specs)} contigs (skipped={skipped}) -> {out_fa} ...", flush=True)

    # Stream in chunks of 32 contigs via agc getctg so CLI argv stays short and memory stays tiny
    # Also write nested N-ladder prefixes on the fly!
    ladder_files = {}
    for n in ladder_ns:
        if n < len(specs):
            p = out_fa.parent / f"{out_fa.stem}_N{n}.fa"
            ladder_files[n] = open(p, "wb")
    hasher = hashlib.sha256()
    got = 0
    with open(out_fa, "wb") as fout:
        for i in range(0, len(specs), 32):
            chunk = specs[i:i+32]
            proc = sp.Popen([AGC_BIN, "getctg", "-t", "8", AGC_FILE] + chunk, stdout=sp.PIPE)
            cur_rec = bytearray()
            for line in proc.stdout:
                if line.startswith(b">"):
                    if cur_rec:
                        fout.write(cur_rec)
                        hasher.update(cur_rec)
                        for n, lf in ladder_files.items():
                            if got < n:
                                lf.write(cur_rec)
                        got += 1
                        cur_rec.clear()
                    # Ensure unique unambiguous header including sample name
                    cur_rec.extend(line)
                else:
                    cur_rec.extend(line)
            if cur_rec:
                fout.write(cur_rec)
                hasher.update(cur_rec)
                for n, lf in ladder_files.items():
                    if got < n:
                        lf.write(cur_rec)
                got += 1
            rc = proc.wait()
            if rc != 0:
                raise RuntimeError(f"agc getctg failed at chunk {i} with rc={rc}")
            if (i // 32) % 3 == 0 or i + 32 >= len(specs):
                print(f"  progress: {got}/{len(specs)} contigs written ({out_fa.stat().st_size/1e9:.2f} GB)", flush=True)
    for lf in ladder_files.values():
        lf.close()
    print(f"DONE {out_fa.name}: {got} records, {out_fa.stat().st_size/1e9:.2f} GB, sha256={hasher.hexdigest()}", flush=True)
    with open(ROOT / "datasets.sha256", "a") as sf:
        sf.write(f"{hasher.hexdigest()}  {out_fa.name}\n")

def extract_wg10(manifest_tsv: Path, out_fa: Path):
    rows = list(csv.DictReader(open(manifest_tsv), delimiter="\t"))
    samps = []
    for r in rows:
        samp = resolve_agc_sample(r["sample_id"], r["haplotype"], r["assembly_name"])
        assert samp, f"Cannot resolve WG10 sample {r}"
        samps.append(samp)
    print(f"Extracting WG10 ({len(samps)} intact whole-human haplotypes) -> {out_fa} ...", flush=True)
    hasher = hashlib.sha256()
    n_rec = 0
    with open(out_fa, "wb") as fout:
        for idx, samp in enumerate(samps):
            proc = sp.Popen([AGC_BIN, "getset", "-t", "8", AGC_FILE, samp], stdout=sp.PIPE)
            for line in proc.stdout:
                if line.startswith(b">"):
                    n_rec += 1
                    line = b">" + samp.encode() + b"|" + line[1:]
                fout.write(line)
                hasher.update(line)
            if proc.wait() != 0:
                raise RuntimeError(f"agc getset failed on {samp}")
            print(f"  WG10 haplotype {idx+1}/{len(samps)} ({samp}) done, total={out_fa.stat().st_size/1e9:.2f} GB", flush=True)
    print(f"DONE {out_fa.name}: {n_rec} contigs, {out_fa.stat().st_size/1e9:.2f} GB, sha256={hasher.hexdigest()}", flush=True)
    with open(ROOT / "datasets.sha256", "a") as sf:
        sf.write(f"{hasher.hexdigest()}  {out_fa.name}\n")

which = sys.argv[1] if len(sys.argv) > 1 else "all"
if which in ("all", "chr19"):
    extract_chrom(ROOT / "chr19_manifest.tsv", ROOT / "intact_chr19_N442.fa", [10, 25, 50, 100, 233])
if which in ("all", "chr21"):
    extract_chrom(ROOT / "chr21_manifest.tsv", ROOT / "intact_chr21_N458.fa", [10, 25, 50, 100, 233])
if which in ("all", "wg10"):
    extract_wg10(ROOT / "wg10_manifest.tsv", ROOT / "intact_wg10.fa")
