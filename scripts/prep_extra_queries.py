#!/usr/bin/env python3
"""Prepare all auxiliary query/read/ablation inputs:
1. Intact chr21 p-arm (<13 Mbp) vs q-arm (>=15 Mbp) 10k k=31 query sets (50% RC)
2. Variable-length (VarLen) l in {31,32,50,62,100,150,1000} present (10k) + probe-boundary chimeric absent (10k)
   on both HLA v3.66 and intact_chr19_N442
3. flip50 FASTAs (50% records reverse-complemented) for HLA v3.66 and intact_chr19_N100
4. 100k 150-bp Illumina-profile reads (0.5% substitution error, 50% RC) for intact_chr19_N442 voting
"""
import os, random, sys
from pathlib import Path

RC_TRANS = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
BASES = "ACGT"

def rc(s: str) -> str:
    return s.translate(RC_TRANS)[::-1]

def read_fasta_records(path: Path, max_records: int = 0):
    recs = []
    hdr = None
    chunks = []
    with open(path, "r") as f:
        for ln in f:
            ln = ln.strip()
            if not ln:
                continue
            if ln.startswith(">"):
                if hdr is not None:
                    recs.append((hdr, "".join(chunks).upper()))
                    if max_records > 0 and len(recs) >= max_records:
                        return recs
                hdr = ln
                chunks = []
            else:
                chunks.append(ln)
    if hdr is not None:
        recs.append((hdr, "".join(chunks).upper()))
    return recs

def gen_chr21_pq(chr21_fa: Path, out_dir: Path, n_q: int = 10000, k: int = 31, seed: int = 20261222):
    p_out = out_dir / "intact_chr21_N458_parm_10k.q"
    q_out = out_dir / "intact_chr21_N458_qarm_10k.q"
    if p_out.exists() and q_out.exists():
        print("[SKIP] chr21 p/q queries already exist", flush=True)
        return
    print(f"[PREP] Reading {chr21_fa} (first 60 records for fast p/q sampling)...", flush=True)
    # Sample uniformly across ALL records using a streaming reservoir of offsets? Even simpler:
    # chr21 has 458 records (~18.38 Gbp). Reading 60 records (~2.4 Gbp) is instant (<5s) and covers 60 haplotypes,
    # OR streaming 25 queries per record across ALL 458 records uses <60 MB RAM! Let's stream ALL 458 records!
    rng = random.Random(seed)
    p_qs, q_qs = [], []
    # Count records first (fast header scan)
    n_recs = sum(1 for ln in open(chr21_fa) if ln.startswith(">"))
    per_rec = max(1, (n_q + n_recs - 1) // n_recs + 4)
    hdr, chunks = None, []
    def process_rec(seq: str):
        L = len(seq)
        # p-arm: [0, min(13_000_000, L - k)]
        p_hi = min(13_000_000, L - k)
        got = 0
        tries = 0
        while got < per_rec and tries < per_rec * 40 and p_hi > 1000:
            tries += 1
            pos = rng.randrange(0, p_hi)
            sub = seq[pos:pos + k]
            if "N" in sub or len(sub) != k:
                continue
            p_qs.append(rc(sub) if (rng.getrandbits(1)) else sub)
            got += 1
        # q-arm: [15_000_000, L - k]
        q_lo = 15_000_000
        q_hi = L - k
        got = 0
        tries = 0
        while got < per_rec and tries < per_rec * 40 and q_hi > q_lo + 1000:
            tries += 1
            pos = rng.randrange(q_lo, q_hi)
            sub = seq[pos:pos + k]
            if "N" in sub or len(sub) != k:
                continue
            q_qs.append(rc(sub) if (rng.getrandbits(1)) else sub)
            got += 1

    with open(chr21_fa) as f:
        for ln in f:
            if ln.startswith(">"):
                if chunks:
                    process_rec("".join(chunks).upper())
                chunks = []
            else:
                chunks.append(ln.strip())
        if chunks:
            process_rec("".join(chunks).upper())

    rng.shuffle(p_qs)
    rng.shuffle(q_qs)
    p_out.write_text("\n".join(p_qs[:n_q]) + "\n")
    q_out.write_text("\n".join(q_qs[:n_q]) + "\n")
    print(f"[PREP] Wrote {len(p_qs[:n_q])} p-arm and {len(q_qs[:n_q])} q-arm queries.", flush=True)

def gen_varlen(fa: Path, out_dir: Path, tag: str, lengths=(31, 32, 50, 62, 100, 150, 1000), n_q: int = 10000, seed: int = 20261223):
    out_dir.mkdir(parents=True, exist_ok=True)
    # Check if all exist
    if all((out_dir / f"{tag}_vl_l{L}_pos.q").exists() and (out_dir / f"{tag}_vl_l{L}_chim.q").exists() for L in lengths):
        print(f"[SKIP] VarLen queries for {tag} already exist", flush=True)
        return
    print(f"[PREP] Generating VarLen queries for {tag} from {fa}...", flush=True)
    rng = random.Random(seed)
    # Stream-sample up to 200 records (or all if small) into bounded memory (~200 MB cap)
    seqs = []
    tot_bp = 0
    max_bp = 250_000_000
    chunks = []
    with open(fa) as f:
        for ln in f:
            if ln.startswith(">"):
                if chunks:
                    s = "".join(chunks).upper()
                    if len(s) >= 1200:
                        seqs.append(s)
                        tot_bp += len(s)
                        if tot_bp >= max_bp and len(seqs) >= 4:
                            chunks = []
                            break
                chunks = []
            else:
                chunks.append(ln.strip())
        if chunks and (tot_bp < max_bp or len(seqs) < 4):
            s = "".join(chunks).upper()
            if len(s) >= 1200:
                seqs.append(s)

    if not seqs:
        # fallback for shorter sequences (e.g. HLA alleles ~2-4kb)
        recs = read_fasta_records(fa)
        seqs = [s for _, s in recs if len(s) >= 1000]
    print(f"  Loaded {len(seqs)} reference sequences ({sum(len(s) for s in seqs)/1e6:.1f} Mbp) for {tag} VarLen", flush=True)

    for L in lengths:
        pos_p = out_dir / f"{tag}_vl_l{L}_pos.q"
        chi_p = out_dir / f"{tag}_vl_l{L}_chim.q"
        pos_list, chi_list = [], []
        tries = 0
        while len(pos_list) < n_q and tries < n_q * 30:
            tries += 1
            s = seqs[rng.randrange(len(seqs))]
            if len(s) < L:
                continue
            p = rng.randrange(0, len(s) - L + 1)
            sub = s[p:p + L]
            if "N" in sub:
                continue
            pos_list.append(rc(sub) if rng.getrandbits(1) else sub)
        # Chimeric absent: splice valid prefix (L//2) from one site + valid suffix (L - L//2) from distant site + 1bp midpoint flip if L<=32
        tries = 0
        half = L // 2
        while len(chi_list) < n_q and tries < n_q * 30:
            tries += 1
            s1 = seqs[rng.randrange(len(seqs))]
            s2 = seqs[rng.randrange(len(seqs))]
            if len(s1) < L or len(s2) < L:
                continue
            p1 = rng.randrange(0, len(s1) - half + 1)
            p2 = rng.randrange(0, len(s2) - (L - half) + 1)
            a = s1[p1:p1 + half]
            b = s2[p2:p2 + (L - half)]
            if "N" in a or "N" in b:
                continue
            chim = a + b
            # Mutate exact midpoint base so it is guaranteed absent even for short repeats
            mid = half
            orig = chim[mid]
            alt = BASES[(BASES.index(orig) + 1) & 3] if orig in BASES else "A"
            chim = chim[:mid] + alt + chim[mid + 1:]
            chi_list.append(chim)
        pos_p.write_text("\n".join(pos_list) + "\n")
        chi_p.write_text("\n".join(chi_list) + "\n")
    print(f"[PREP] Done VarLen for {tag}.", flush=True)

def gen_flip50(in_fa: Path, out_fa: Path, seed: int = 20261224):
    if out_fa.exists():
        print(f"[SKIP] flip50 {out_fa.name} already exists", flush=True)
        return
    print(f"[PREP] Generating flip50 FASTA {out_fa}...", flush=True)
    rng = random.Random(seed)
    hdr = None
    chunks = []
    n_tot = 0
    n_flip = 0
    with open(in_fa) as fi, open(out_fa, "w") as fo:
        def flush_rec():
            nonlocal n_tot, n_flip
            if hdr is None:
                return
            seq = "".join(chunks)
            n_tot += 1
            if rng.getrandbits(1):
                seq = rc(seq)
                n_flip += 1
            fo.write(hdr + "\n")
            for i in range(0, len(seq), 80):
                fo.write(seq[i:i + 80] + "\n")
        for ln in fi:
            ln = ln.strip()
            if not ln:
                continue
            if ln.startswith(">"):
                flush_rec()
                hdr = ln
                chunks = []
            else:
                chunks.append(ln)
        flush_rec()
    print(f"[PREP] Wrote {out_fa.name}: flipped {n_flip}/{n_tot} records.", flush=True)

def gen_chr19_reads(chr19_fa: Path, out_fq: Path, n_reads: int = 100000, rlen: int = 150, err_rate: float = 0.005, seed: int = 20261225):
    if out_fq.exists():
        print(f"[SKIP] chr19 voting FASTQ already exists", flush=True)
        return
    print(f"[PREP] Generating {n_reads} 150-bp Illumina-profile reads (0.5% error) from {chr19_fa}...", flush=True)
    rng = random.Random(seed)
    # Use last 4 haplotypes in chr19_fa? Or first 4 (fast read: 240 Mbp in 1.5s)
    recs = read_fasta_records(chr19_fa, max_records=4)
    qual = "I" * rlen
    written = 0
    with open(out_fq, "w") as fo:
        while written < n_reads:
            _, seq = recs[rng.randrange(len(recs))]
            p = rng.randrange(0, len(seq) - rlen)
            sub = seq[p:p + rlen]
            if "N" in sub:
                continue
            if rng.getrandbits(1):
                sub = rc(sub)
            arr = list(sub)
            for i in range(rlen):
                if rng.random() < err_rate:
                    arr[i] = BASES[(BASES.index(arr[i]) + rng.randint(1, 3)) & 3]
            fo.write(f"@chr19_sim_{written}\n{''.join(arr)}\n+\n{qual}\n")
            written += 1
    print(f"[PREP] Wrote {written} reads to {out_fq}.", flush=True)

def main():
    root = Path(os.environ.get("COMPACTILE_DATA_DIR", str(Path.cwd() / "data")))
    hprc = root / "hprc_r2"
    aux = root / "aux"
    aux.mkdir(parents=True, exist_ok=True)
    hla_fa = Path(os.environ.get("COMPACTILE_HLA_FA", str(root / "HLA/ref.fa")))
    c19_fa = hprc / "intact_chr19_N442.fa"
    c19_100 = hprc / "intact_chr19_N442_N100.fa"
    c21_fa = hprc / "intact_chr21_N458.fa"

    if c21_fa.exists():
        gen_chr21_pq(c21_fa, aux)
    if hla_fa.exists():
        gen_varlen(hla_fa, aux / "varlen", "HLA")
        gen_flip50(hla_fa, aux / "HLA_flip50.fa")
    if c19_fa.exists():
        gen_varlen(c19_fa, aux / "varlen", "chr19_N442")
        gen_chr19_reads(c19_fa, aux / "chr19_100k_150bp.fq")
    if c19_100.exists():
        gen_flip50(c19_100, aux / "chr19_N100_flip50.fa")

if __name__ == "__main__":
    main()
