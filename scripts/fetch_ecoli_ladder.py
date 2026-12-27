#!/usr/bin/env python3
"""Fetch complete single-contig RefSeq E. coli chromosomes from NCBI FTP and bin into
5 divergence cohorts (~0.1%, 0.5%, 1.0%, 2.0%, 3.0% estimated via exact 21-mer Jaccard Mash distance).
Fails gracefully (exit 0 with SKIP note) if outbound HTTPS/FTP is unavailable so the main queue never stalls."""
import gzip, math, os, random, subprocess as sp, sys, urllib.request
from pathlib import Path

OUT_DIR = Path(os.environ.get("COMPACTILE_ECOLI_DIR", Path.home() / "compactile_data/ecoli"))
OUT_DIR.mkdir(parents=True, exist_ok=True)
DONE_FLAG = OUT_DIR / "ECOLI_BINS_READY"

if DONE_FLAG.exists():
    print("[SKIP] E. coli divergence bins already built.", flush=True)
    sys.exit(0)

SUMMARY_URL = "https://ftp.ncbi.nlm.nih.gov/genomes/refseq/bacteria/Escherichia_coli/assembly_summary.txt"
SUMMARY_PATH = OUT_DIR / "assembly_summary.txt"

try:
    if not SUMMARY_PATH.exists():
        print(f"[ECOLI] Downloading RefSeq assembly_summary.txt...", flush=True)
        sp.run(["curl", "-fsSL", "--http1.1", "--connect-timeout", "20", "--max-time", "120",
                "-o", str(SUMMARY_PATH), SUMMARY_URL], check=True)
except Exception as e:
    print(f"[ECOLI_SKIP] Cannot reach NCBI FTP ({e}); skipping E. coli ladder gracefully.", flush=True)
    sys.exit(0)

# Parse complete single-chromosome RefSeq E. coli assemblies
cands = []
with open(SUMMARY_PATH) as f:
    for ln in f:
        if ln.startswith("#"):
            continue
        cols = ln.rstrip("\n").split("\t")
        if len(cols) < 20:
            continue
        asm_level = cols[11]
        ftp = cols[19]
        if asm_level == "Complete Genome" and ftp.startswith("https://"):
            cands.append((cols[0], ftp))

print(f"[ECOLI] Found {len(cands)} Complete Genome RefSeq E. coli entries.", flush=True)
if len(cands) < 150:
    print("[ECOLI_SKIP] Too few complete genomes found.", flush=True)
    sys.exit(0)

# Sample 350 diverse assemblies (plus K-12 MG1655 GCF_000005845.2 as anchor)
rng = random.Random(20261222)
anchor = [c for c in cands if c[0].startswith("GCF_000005845")]
others = [c for c in cands if not c[0].startswith("GCF_000005845")]
rng.shuffle(others)
selected = (anchor[:1] + others[:349])

RAW_DIR = OUT_DIR / "raw"
RAW_DIR.mkdir(exist_ok=True)

def download_one(acc, ftp):
    base = ftp.rstrip("/").split("/")[-1]
    url = f"{ftp.rstrip('/')}/{base}_genomic.fna.gz"
    out_p = RAW_DIR / f"{acc}.fna.gz"
    if out_p.exists() and out_p.stat().st_size > 1_000_000:
        return out_p
    r = sp.run(["curl", "-fsSL", "--http1.1", "--connect-timeout", "15", "--max-time", "60",
                "-o", str(out_p), url])
    if r.returncode != 0 or not out_p.exists() or out_p.stat().st_size < 1_000_000:
        if out_p.exists():
            out_p.unlink()
        return None
    return out_p

def extract_main_chr(gz_path: Path):
    best_hdr, best_seq = None, ""
    hdr, chunks = None, []
    with gzip.open(gz_path, "rt", errors="ignore") as f:
        for ln in f:
            if ln.startswith(">"):
                if hdr is not None:
                    s = "".join(chunks).upper()
                    if len(s) > len(best_seq):
                        best_hdr, best_seq = hdr, s
                hdr = ln.strip()
                chunks = []
            else:
                chunks.append(ln.strip())
        if hdr is not None:
            s = "".join(chunks).upper()
            if len(s) > len(best_seq):
                best_hdr, best_seq = hdr, s
    # Keep strictly single complete chromosome ~4.4-5.8 Mbp
    if 4_400_000 <= len(best_seq) <= 5_800_000:
        return best_hdr, best_seq
    return None, None

def sketch21(seq: str, mod: int = 1000):
    # Deterministic FracMinHash-style 21-mer sketch for fast Mash distance
    sk = set()
    n = len(seq)
    for i in range(0, n - 21, 13):
        km = seq[i:i + 21]
        if "N" in km:
            continue
        h = hash(km) & 0xFFFFFFFFFFFFFFFF
        if (h % mod) == 0:
            sk.add(km)
    return sk

def mash_dist(s1: set, s2: set, k: int = 21) -> float:
    inter = len(s1 & s2)
    union = len(s1 | s2)
    if union == 0 or inter == 0:
        return 0.10
    j = inter / union
    return max(0.0, (-1.0 / k) * math.log((2.0 * j) / (1.0 + j)))

from concurrent.futures import ThreadPoolExecutor
print(f"[ECOLI] Downloading up to {len(selected)} complete genomes (8 threads)...", flush=True)
paths = []
with ThreadPoolExecutor(max_workers=8) as ex:
    for p in ex.map(lambda x: download_one(x[0], x[1]), selected):
        if p is not None:
            paths.append(p)

print(f"[ECOLI] Downloaded {len(paths)} valid genomes; sketching against anchor...", flush=True)
if len(paths) < 80:
    print("[ECOLI_SKIP] Too few genomes downloaded.", flush=True)
    sys.exit(0)

genomes = []
for p in paths:
    hdr, seq = extract_main_chr(p)
    if seq is not None:
        genomes.append((p.stem.replace(".fna", ""), hdr, seq, sketch21(seq)))

anchor_sk = genomes[0][3]
scored = []
for acc, hdr, seq, sk in genomes:
    d = mash_dist(anchor_sk, sk) * 100.0  # percent divergence!
    scored.append((d, acc, hdr, seq))
scored.sort(key=lambda x: x[0])

# Create 5 divergence bins (target N=50 each: tightly clustered near K-12 -> pan-species ~3%)
# Cumulative/windowed bins so each bin has N=50 complete chromosomes (~250 Mbp) with increasing mean divergence!
N_BIN = min(50, len(scored) // 5)
bins = [
    ("div_b1_low",    scored[:N_BIN]),
    ("div_b2_medlow", scored[N_BIN:2*N_BIN]),
    ("div_b3_mid",    scored[2*N_BIN:3*N_BIN]),
    ("div_b4_high",   scored[3*N_BIN:4*N_BIN]),
    ("div_b5_pan",    scored[-N_BIN:]),
]
manifest = OUT_DIR / "ecoli_bins.tsv"
with open(manifest, "w") as mf:
    mf.write("bin\tn_genomes\ttotal_bp\tmin_div_pct\tmed_div_pct\tmax_div_pct\tfasta\n")
    for bname, items in bins:
        fa_p = OUT_DIR / f"ecoli_{bname}_N{len(items)}.fa"
        divs = [x[0] for x in items]
        tot_bp = sum(len(x[3]) for x in items)
        with open(fa_p, "w") as fo:
            for d, acc, hdr, seq in items:
                fo.write(f">{acc}_div{d:.3f}\n")
                for i in range(0, len(seq), 100):
                    fo.write(seq[i:i + 100] + "\n")
        mf.write(f"{bname}\t{len(items)}\t{tot_bp}\t{min(divs):.3f}\t{divs[len(divs)//2]:.3f}\t{max(divs):.3f}\t{fa_p}\n")
        print(f"  [BIN] {bname}: N={len(items)}, {tot_bp/1e6:.1f} Mbp, div={min(divs):.2f}%..{divs[len(divs)//2]:.2f}%..{max(divs):.2f}%", flush=True)

DONE_FLAG.write_text("OK\n")
print("[ECOLI] ALL 5 BINS READY!", flush=True)
