#!/usr/bin/env python3
"""Download tiny HPRC R2 chromAlias, t2t_chromosomes, and .fai tables (parallel)
and build exact contig extraction manifests for intact chr19, intact chr21 (>=25 Mbp), and 10-WG."""
import concurrent.futures as cf
import csv, os, sys, time, urllib.request
from pathlib import Path

ROOT = Path(os.environ.get("COMPACTILE_HPRC_DIR", Path.home() / "compactile_data/hprc_r2"))
ANNO = ROOT / "annotations"
ANNO.mkdir(parents=True, exist_ok=True)

def s3_to_https(u: str) -> str:
    u = u.strip()
    if u.startswith("s3://human-pangenomics/"):
        return "https://s3-us-west-2.amazonaws.com/human-pangenomics/" + u[len("s3://human-pangenomics/"):]
    return u

def fetch_one(task):
    url, dst = task
    if dst.exists() and dst.stat().st_size > 0:
        return (dst.name, True, "cached")
    for attempt in range(5):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "CompacTile/1.0"})
            with urllib.request.urlopen(req, timeout=20) as r:
                data = r.read()
            dst.write_bytes(data)
            return (dst.name, True, f"{len(data)}B")
        except Exception as e:
            time.sleep(1.0 + attempt)
    return (dst.name, False, "FAIL")

tasks = []
asm_rows = []
with open(ROOT / "assemblies_release2_v1.0.index.csv") as f:
    for r in csv.DictReader(f):
        asm = r["assembly_name"].strip()
        fai = s3_to_https(r["assembly_fai"])
        asm_rows.append((r["sample_id"].strip(), r["haplotype"].strip(), asm))
        tasks.append((fai, ANNO / f"{asm}.fai"))

with open(ROOT / "chrom_alias_hprc_r2_v1.0.index.csv") as f:
    for r in csv.DictReader(f):
        asm = r["assembly_name"].strip()
        loc = s3_to_https(r["location"])
        tasks.append((loc, ANNO / f"{asm}.chromAlias.txt"))

with open(ROOT / "t2t_sequences_hprc_r2_v1.0.index.csv") as f:
    for r in csv.DictReader(f):
        asm = r["assembly_name"].strip()
        loc = s3_to_https(r["location"])
        tasks.append((loc, ANNO / f"{asm}.t2t.tsv"))

print(f"Total assemblies in R2 index: {len(asm_rows)}, annotation files to fetch: {len(tasks)}", flush=True)
ok = fail = 0
with cf.ThreadPoolExecutor(max_workers=16) as ex:
    for name, success, msg in ex.map(fetch_one, tasks):
        if success: ok += 1
        else:
            fail += 1
            print(f"  FAIL: {name}", flush=True)
print(f"Fetched annotations: ok={ok}, fail={fail}", flush=True)

# Inspect one sample of each file format
sample_asm = asm_rows[0][2]
for suf in [".chromAlias.txt", ".t2t.tsv", ".fai"]:
    p = ANNO / f"{sample_asm}{suf}"
    if p.exists():
        print(f"=== SAMPLE {p.name} ===")
        print("\n".join(p.read_text().splitlines()[:8]))
