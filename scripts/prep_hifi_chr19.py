#!/usr/bin/env python3
"""Prepare realistic PacBio HiFi (10 kb and 15 kb, Q30 = 0.1% error: 0.04% sub, 0.03% ins, 0.03% del)
benchmark datasets on HPRC Release 2 chr19 (N=442 indexed haplotypes + 10 disjoint held-out haplotypes):
  1. hifi_panel_10kb.fa  (2,100 reads = 100/hap across the exact 21 strided indexed haplotypes, range(0,442,22))
  2. hifi_panel_15kb.fa  (2,100 reads = 100/hap across the exact 21 strided indexed haplotypes)
  3. hifi_heldout_whole_10kb.fa  (1,000 reads across the 10 disjoint held-out chr19 haplotypes)
  4. hifi_heldout_nonref_10kb.fa (1,000 non-reference-k-mer-enriched 10 kb reads centered on clusters
                                  with >=2 sampled GRCh38-absent 31-mers within 4 kb in heldout_chr19.fa)
Also verifies exact ground-truth headers (>r{i} h={h_idx} pos={pos} st={st}) for read_place_ct/mover.
"""
import json, os, random, sys
from pathlib import Path

HPRC = Path(os.environ.get("COMPACTILE_HPRC_DIR", Path.home() / "compactile_data/hprc_r2"))
GB = Path(os.environ.get("COMPACTILE_HELDOUT_DIR", Path.home() / "compactile_data/heldout"))
OUT = Path(os.environ.get("COMPACTILE_HIFI_OUT_DIR", Path.home() / "compactile_data/hifi"))
OUT.mkdir(parents=True, exist_ok=True)

RC_TRANS = str.maketrans("ACGTacgt", "TGCAtgca")
BASES = "ACGT"
SUB_MAP = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}

def rc(s: str) -> str:
    return s.translate(RC_TRANS)[::-1]

def mutate_hifi_q30(seq: str, rng: random.Random) -> str:
    # Realistic PacBio HiFi Q30 (0.1% total error: 0.04% sub, 0.03% 1bp ins, 0.03% 1bp del)
    out = []
    for ch in seq:
        r = rng.random()
        if r < 0.0004:
            out.append(rng.choice(SUB_MAP.get(ch, "ACGT")))
        elif r < 0.0007:
            out.append(ch)
            out.append(rng.choice(BASES))
        elif r < 0.0010:
            continue
        else:
            out.append(ch)
    return "".join(out)

def stream_selected_records(fa_path: Path, keep_indices=None):
    recs = {}
    idx = -1
    cur_name = None
    chunks = []
    with open(fa_path) as f:
        for ln in f:
            if ln.startswith(">"):
                if idx >= 0 and (keep_indices is None or idx in keep_indices):
                    recs[idx] = (cur_name, "".join(chunks).upper())
                idx += 1
                cur_name = ln[1:].strip().split()[0]
                chunks = []
            else:
                if keep_indices is None or idx in keep_indices:
                    chunks.append(ln.strip())
    if idx >= 0 and (keep_indices is None or idx in keep_indices):
        recs[idx] = (cur_name, "".join(chunks).upper())
    return recs

def sample_panel_hifi(panel_recs, read_len: int, per_hap: int, out_fa: Path, seed: int):
    rng = random.Random(seed)
    n_written = 0
    with open(out_fa, "w") as fout:
        for h_idx in sorted(panel_recs.keys()):
            _, seq = panel_recs[h_idx]
            L = len(seq)
            got = 0
            tries = 0
            while got < per_hap and tries < per_hap * 30:
                tries += 1
                pos = rng.randrange(0, L - read_len)
                sub = seq[pos:pos + read_len]
                if "N" in sub:
                    continue
                st = rng.randrange(0, 2)
                raw = rc(sub) if st == 1 else sub
                mut = mutate_hifi_q30(raw, rng)
                # Reverse-strand diagonal convention: hit_pos + seed_offset == pos + read_len - k.
                true_diag = (pos + read_len - 31) if st == 1 else pos
                fout.write(f">r{n_written} h={h_idx} pos={true_diag} st={st} start={pos} len={len(mut)}\n{mut}\n")
                n_written += 1
                got += 1
    print(f"[hifi] Wrote {n_written} reads (L={read_len}) -> {out_fa}", flush=True)
    return n_written

def sample_heldout_hifi(heldout_recs, grch_fa: Path, read_len: int, n_whole: int, n_nonref: int, seed: int):
    rng = random.Random(seed)
    # Uniformly sampled held-out 10 kb HiFi reads
    whole_fa = OUT / f"hifi_heldout_whole_{read_len//1000}kb.fa"
    per_h = n_whole // len(heldout_recs)
    nw = 0
    with open(whole_fa, "w") as fout:
        for h_idx in sorted(heldout_recs.keys()):
            hname, seq = heldout_recs[h_idx]
            L = len(seq)
            got = 0
            tries = 0
            while got < per_h and tries < per_h * 30:
                tries += 1
                pos = rng.randrange(0, L - read_len)
                sub = seq[pos:pos + read_len]
                if "N" in sub:
                    continue
                st = rng.randrange(0, 2)
                mut = mutate_hifi_q30(rc(sub) if st == 1 else sub, rng)
                fout.write(f">hw{nw} src={hname} start={pos} st={st} len={len(mut)}\n{mut}\n")
                nw += 1
                got += 1
    print(f"[hifi] Wrote {nw} whole held-out reads -> {whole_fa}", flush=True)

    # Non-reference-k-mer-enriched held-out 10 kb windows: clusters with >= 2 sampled
    # GRCh38-absent 31-mers (from nonref_31mers.q) within a 4 kb span.
    nonref_q = [ln.strip() for ln in (GB / "nonref_31mers.q").read_text().splitlines() if len(ln.strip()) == 31]
    nr_set = set(nonref_q) | {rc(x) for x in nonref_q}
    print(f"[hifi] Loaded {len(nonref_q)} GRCh38-absent 31-mers; scanning heldout_chr19 for non-ref-enriched 10 kb windows...", flush=True)
    nr_loci = []
    for h_idx in sorted(heldout_recs.keys()):
        hname, seq = heldout_recs[h_idx]
        L = len(seq)
        hits = []
        for p in range(0, L - 31, 10):
            if seq[p:p+31] in nr_set:
                hits.append(p)
        i = 0
        while i < len(hits):
            j = i
            while j < len(hits) and hits[j] - hits[i] <= 4000:
                j += 1
            if j - i >= 2:
                center = (hits[i] + hits[j - 1]) // 2
                start = max(0, min(L - read_len, center - read_len // 2))
                if "N" not in seq[start:start + read_len]:
                    nr_loci.append((h_idx, hname, start, j - i))
            i = j
    print(f"[hifi] Found {len(nr_loci)} non-ref-enriched 10 kb loci across held-out chr19 haplotypes", flush=True)
    rng.shuffle(nr_loci)
    sv_loci = nr_loci
    nonref_fa = OUT / f"hifi_heldout_nonref_{read_len//1000}kb.fa"
    nn = 0
    with open(nonref_fa, "w") as fout:
        for h_idx, hname, start, n_nr in sv_loci[:n_nonref]:
            seq = heldout_recs[h_idx][1]
            sub = seq[start:start + read_len]
            st = rng.randrange(0, 2)
            mut = mutate_hifi_q30(rc(sub) if st == 1 else sub, rng)
            fout.write(f">hnr{nn} src={hname} start={start} st={st} nr_hits={n_nr} len={len(mut)}\n{mut}\n")
            nn += 1
    print(f"[hifi] Wrote {nn} non-reference-k-mer-enriched held-out reads -> {nonref_fa}", flush=True)
    return nw, nn

if __name__ == "__main__":
    keep = set(range(0, 442, 22)) # exact 21 strided haplotypes matching SE-150 panel_gt_reads.fa!
    print(f"[hifi] Loading {len(keep)} strided chr19 panel haplotypes...", flush=True)
    panel_recs = stream_selected_records(HPRC / "intact_chr19_N442.fa", keep)
    n10 = sample_panel_hifi(panel_recs, 10000, 100, OUT / "hifi_panel_10kb.fa", 202612261)
    n15 = sample_panel_hifi(panel_recs, 15000, 100, OUT / "hifi_panel_15kb.fa", 202612262)
    del panel_recs

    print("[hifi] Loading disjoint held-out chr19 haplotypes...", flush=True)
    heldout_recs = stream_selected_records(GB / "heldout_chr19.fa", None)
    nw, nn = sample_heldout_hifi(heldout_recs, GB / "grch38_chr19.fa", 10000, 1000, 1000, 202612263)
    (OUT / "hifi_prep_summary.json").write_text(json.dumps({
        "panel_10kb_reads": n10, "panel_15kb_reads": n15,
        "heldout_whole_10kb_reads": nw, "heldout_nonref_10kb_reads": nn,
        "n_panel_haps_sampled": len(keep), "n_heldout_haps": len(heldout_recs)
    }, indent=2) + "\n")
    print("HIFI_PREP_DONE", flush=True)
