#!/usr/bin/env python3
"""Canonical (strand-invariant) 21-mer FracMinHash Mash distances over all downloaded RefSeq E. coli
complete chromosomes, then build 5 cohorts (N=50) targeting pairwise divergence ~0.1/0.5/1/2/3 %.
Cohort divergence = median pairwise Mash distance INSIDE the cohort (what matters for index redundancy)."""
import gzip, math, os, random, sys
from pathlib import Path
import numpy as np

RAW = Path(os.environ.get("COMPACTILE_ECOLI_RAW_DIR", Path.home() / "compactile_data/ecoli/raw"))
OUT = Path(os.environ.get("COMPACTILE_ECOLI_OUT_DIR", Path.home() / "compactile_data/ecoli_canon"))
OUT.mkdir(parents=True, exist_ok=True)
K = 21
MOD = 100
N_BIN = 50
TARGETS = [0.1, 0.5, 1.0, 2.0, 3.0]
LUT = np.full(256, 255, dtype=np.uint8)
for i, c in enumerate(b"ACGT"):
    LUT[c] = i
    LUT[c + 32] = i
MASK = np.uint64((1 << (2 * K)) - 1)

def main_chromosome(path):
    best_h, best_s = None, ""
    hdr, chunks = None, []
    with gzip.open(path, "rt", errors="ignore") as f:
        for ln in f:
            if ln.startswith(">"):
                if hdr is not None:
                    s = "".join(chunks).upper()
                    if len(s) > len(best_s):
                        best_h, best_s = hdr, s
                hdr, chunks = ln.strip(), []
            else:
                chunks.append(ln.strip())
    if hdr is not None:
        s = "".join(chunks).upper()
        if len(s) > len(best_s):
            best_h, best_s = hdr, s
    return best_h, best_s

def sketch(seq):
    codes = LUT[np.frombuffer(seq.encode("ascii"), dtype=np.uint8)]
    n = len(codes)
    if n < K:
        return np.zeros(0, dtype=np.uint64)
    c = codes.astype(np.uint64)
    m = n - K + 1
    fwd = np.zeros(m, dtype=np.uint64)
    rev = np.zeros(m, dtype=np.uint64)
    bad = np.zeros(m, dtype=bool)
    for j in range(K):
        seg = c[j:j + m]
        fwd = (fwd << np.uint64(2)) | (seg & np.uint64(3))
        rev |= ((np.uint64(3) - (seg & np.uint64(3))) << np.uint64(2 * j))
        bad |= (seg > np.uint64(3))
    can = np.minimum(fwd, rev)
    can = can[~bad]
    h = (can * np.uint64(0x9E3779B97F4A7C15)) ^ (can >> np.uint64(29))
    h = h * np.uint64(0xBF58476D1CE4E5B9)
    h ^= h >> np.uint64(32)
    keep = np.unique(h[(h % np.uint64(MOD)) == 0])
    return keep

files = sorted(RAW.glob("*.fna.gz"))
print(f"[REBIN] {len(files)} raw assemblies", flush=True)
recs = []
for p in files:
    try:
        hdr, seq = main_chromosome(p)
    except Exception as e:
        print("  skip", p.name, e, flush=True)
        continue
    if 4_400_000 <= len(seq) <= 5_800_000:
        recs.append((p.name.replace(".fna.gz", ""), hdr, seq, sketch(seq)))
print(f"[REBIN] {len(recs)} single-chromosome assemblies sketched", flush=True)
if len(recs) < 100:
    print("[REBIN_FAIL] too few genomes", flush=True)
    sys.exit(3)

universe = np.unique(np.concatenate([r[3] for r in recs]))
print(f"[REBIN] universe={len(universe)}", flush=True)
M = np.zeros((len(recs), len(universe)), dtype=np.float32)
for i, r in enumerate(recs):
    M[i, np.searchsorted(universe, r[3])] = 1.0
inter = M @ M.T
sz = np.diag(inter).copy()
union = sz[:, None] + sz[None, :] - inter
J = np.divide(inter, union, out=np.zeros_like(inter), where=union > 0)
with np.errstate(divide="ignore", invalid="ignore"):
    D = np.where(J > 0, -np.log(2.0 * J / (1.0 + J)) / K, 1.0) * 100.0
np.fill_diagonal(D, 0.0)
del M
iu = np.triu_indices(len(recs), 1)
print(f"[REBIN] pairwise Mash %: min={D[iu].min():.3f} med={np.median(D[iu]):.3f} max={D[iu].max():.3f}", flush=True)

def cohort_median(idx):
    sub = D[np.ix_(idx, idx)]
    t = np.triu_indices(len(idx), 1)
    return float(np.median(sub[t]))

rng = random.Random(20261223)
n = len(recs)
chosen = []
used_sets = []
for tgt in TARGETS:
    best = None
    for seed in range(n):
        order = np.argsort(D[seed])
        # deterministic nearest-N cohort (tightest possible around this seed)
        near = [int(j) for j in order[:N_BIN]]
        cand = [near]
        for R in (0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0):
            ball = [int(j) for j in order if D[seed, j] <= R]
            if len(ball) < N_BIN:
                continue
            for rep in range(2):
                cand.append(rng.sample(ball, N_BIN) if len(ball) > N_BIN else ball[:N_BIN])
        for pick in cand:
            key = tuple(sorted(pick))
            if key in used_sets:
                continue
            med = cohort_median(pick)
            err = abs(med - tgt)
            if best is None or err < best[0]:
                best = (err, med, seed, 0.0, list(pick))
    used_sets.append(tuple(sorted(best[4])))
    chosen.append((tgt, best))
    print(f"  target={tgt}% -> median pairwise={best[1]:.3f}% (seed={best[2]})", flush=True)

manifest = OUT / "ecoli_canon_bins.tsv"
with open(manifest, "w") as mf:
    mf.write("bin\ttarget_pct\tn_genomes\ttotal_bp\tmedian_pairwise_pct\tmax_pairwise_pct\tfasta\n")
    for bi, (tgt, (err, med, seed, R, pick)) in enumerate(chosen, 1):
        name = f"canon_b{bi}_t{str(tgt).replace('.', 'p')}"
        fa = OUT / f"ecoli_{name}_N{N_BIN}.fa"
        tot = 0
        with open(fa, "w") as fo:
            for j in pick:
                acc, hdr, seq, _ = recs[j]
                fo.write(f">{acc}\n")
                for i in range(0, len(seq), 100):
                    fo.write(seq[i:i + 100] + "\n")
                tot += len(seq)
        sub = D[np.ix_(pick, pick)]
        mx = float(sub[np.triu_indices(len(pick), 1)].max())
        mf.write(f"{name}\t{tgt}\t{len(pick)}\t{tot}\t{med:.4f}\t{mx:.4f}\t{fa}\n")
(OUT / "ECOLI_CANON_READY").write_text("OK\n")
print("[REBIN] DONE", flush=True)
