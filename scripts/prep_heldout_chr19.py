#!/usr/bin/env python3
"""Prepare held-out chromosome-scale chr19 validation datasets from HPRC release 2 AGC
(strictly disjoint from intact_chr19_N442.fa):
1. Extract GRCh38 chr19 + 10 disjoint held-out chr19 haplotypes (CHM13 T2T + 9 HPRC2 assemblies absent from chr19_manifest.tsv).
2. Sample 20,000 distinct canonical 31-mers from the held-out haplotypes that are absent from GRCh38 chr19.
3. Simulate 10,000 whole-chr19 150-bp reads (0.5% substitution/indel error) and 10,000 non-ref-overlapping 150-bp reads.
4. Simulate 10,500 ground-truth panel chr19 150-bp reads (0.5% error, exact (h, pos, st)) for F_max sensitivity.
"""
import argparse, csv, random, subprocess
from pathlib import Path

def rc(s):
    return s.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]

def read_fa_records(path):
    recs, name, chunks = [], None, []
    with open(path) as f:
        for ln in f:
            ln = ln.strip()
            if not ln: continue
            if ln.startswith(">"):
                if name is not None:
                    recs.append((name, "".join(chunks).upper()))
                name = ln[1:].split()[0]
                chunks = []
            else:
                chunks.append(ln)
    if name is not None:
        recs.append((name, "".join(chunks).upper()))
    return recs

def get_agc_ctg(agc_bin, agc, samp, ctg_token):
    raw = subprocess.check_output([str(agc_bin), "getctg", str(agc), f"{ctg_token}@{samp}"], text=True)
    lines = [l.strip() for l in raw.splitlines() if l.strip()]
    return "".join(lines[1:]).upper() if lines and lines[0].startswith(">") else ""

def list_agc_ctgs(agc_bin, agc, samp):
    lines = subprocess.check_output([str(agc_bin), "listctg", str(agc), samp], text=True).splitlines()
    return [l.strip().split()[0] for l in lines if l.strip()]

def parse_fai(p: Path):
    d = {}
    if not p.exists(): return d
    for ln in p.read_text().splitlines():
        if ln.strip():
            parts = ln.split("\t")
            d[parts[0]] = int(parts[1])
    return d

def parse_alias(p: Path):
    d = {}
    if not p.exists(): return d
    for ln in p.read_text().splitlines():
        if ln.strip() and not ln.startswith("#"):
            parts = ln.split("\t")
            if len(parts) >= 2:
                d.setdefault(parts[1].split("_")[0], []).append(parts[0])
    return d

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--hprc-dir", type=Path, required=True)
    ap.add_argument("--agc-bin", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--seed", type=int, default=20261226)
    args = ap.parse_args()

    HPRC = args.hprc_dir
    ANNO = HPRC / "annotations"
    AGC = HPRC / "HPRC_r2_assemblies_0.6.1.agc"
    MANIFEST = HPRC / "chr19_manifest.tsv"
    PANEL_FA = HPRC / "intact_chr19_N442.fa"
    OUT = args.out_dir
    OUT.mkdir(parents=True, exist_ok=True)

    in_panel_asm, in_panel_samples = set(), set()
    with open(MANIFEST) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            in_panel_asm.add(r["assembly_name"].strip())
            in_panel_samples.add(r["sample_id"].strip())

    all_agc_sets = [l.strip() for l in subprocess.check_output([str(args.agc_bin), "listset", str(AGC)], text=True).splitlines() if l.strip()]
    agc_set = set(all_agc_sets)

    grch38_asm = "GCA_000001405.15_GRCh38_no_alt_analysis_set.PanSN"
    grch38_fa = OUT / "grch38_chr19.fa"
    if not grch38_fa.exists():
        ctgs = list_agc_ctgs(args.agc_bin, AGC, grch38_asm)
        chr19_ctg = [c for c in ctgs if c.endswith("#chr19") or c == "chr19"][0]
        seq = get_agc_ctg(args.agc_bin, AGC, grch38_asm, chr19_ctg)
        grch38_fa.write_text(f">{chr19_ctg}\n{seq}\n")
    grch_seq = read_fa_records(grch38_fa)[0][1]

    heldout_fa = OUT / "heldout_chr19.fa"
    if not heldout_fa.exists():
        picked = []
        chm_asm = "chm13v2.0_maskedY_rCRS.fa.PanSN"
        if chm_asm in agc_set:
            ctgs = list_agc_ctgs(args.agc_bin, AGC, chm_asm)
            c19 = [c for c in ctgs if c.endswith("#chr19") or c == "chr19"][0]
            sq = get_agc_ctg(args.agc_bin, AGC, chm_asm, c19)
            if len(sq) >= 50_000_000:
                picked.append((f"CHM13__{c19}", sq))
        with open(HPRC / "assemblies_release2_v1.0.index.csv") as f:
            asms = [(r["sample_id"].strip(), r["haplotype"].strip(), r["assembly_name"].strip()) for r in csv.DictReader(f)]
        for sid, hap, asm in asms:
            if asm in in_panel_asm:
                continue
            samp = asm if asm in agc_set else next((s for s in all_agc_sets if s.startswith(asm.split("_hprc")[0])), "")
            if not samp:
                continue
            fai = parse_fai(ANNO / f"{asm}.fai")
            ali = parse_alias(ANNO / f"{asm}.chromAlias.txt")
            c19_ids = sorted([(fai[c], c) for c in ali.get("chr19", []) if c in fai], reverse=True)
            if not c19_ids or c19_ids[0][0] < 10_000_000:
                continue
            best_cid = c19_ids[0][1]
            samp_ctgs = set(list_agc_ctgs(args.agc_bin, AGC, samp))
            cid_use = best_cid if best_cid in samp_ctgs else best_cid.split("#")[-1]
            if cid_use not in samp_ctgs:
                continue
            sq = get_agc_ctg(args.agc_bin, AGC, samp, cid_use)
            if len(sq) >= 10_000_000:
                picked.append((f"{asm}__{cid_use}", sq))
                if len(picked) >= 10:
                    break
        with open(heldout_fa, "w") as out:
            for nm, sq in picked:
                out.write(f">{nm}\n{sq}\n")

    held_recs = read_fa_records(heldout_fa)
    B2 = {"A": 0, "C": 1, "G": 2, "T": 3}
    MASK62 = (1 << 62) - 1
    grch_kmers = set()
    fw = rv = run = 0
    for ch in grch_seq:
        b = B2.get(ch, -1)
        if b < 0: fw = rv = run = 0; continue
        fw = ((fw << 2) | b) & MASK62
        rv = (rv >> 2) | ((3 ^ b) << 60)
        run += 1
        if run >= 31:
            grch_kmers.add(fw if fw < rv else rv)

    rng = random.Random(args.seed)
    ACGT = "ACGT"
    def mutate_read(seq, err_rate=0.005):
        out, i = [], 0
        while i < len(seq) and len(out) < 150:
            r = rng.random()
            if r < err_rate * 0.85: out.append(ACGT[(B2[seq[i]] + 1 + rng.randrange(3)) & 3]); i += 1
            elif r < err_rate * 0.925: i += 1
            elif r < err_rate: out.append(ACGT[rng.randrange(4)])
            else: out.append(seq[i]); i += 1
        return "".join(out[:150])

    def encode_canon_31(s):
        f = r = 0
        for ch in s:
            b = B2.get(ch, -1)
            if b < 0: return -1
            f = (f << 2) | b
            r = (r >> 2) | ((3 ^ b) << 60)
        return f if f < r else r

    whole_reads, nonref_kmers, nonref_reads, nonref_seen = [], [], [], set()
    while len(whole_reads) < 10000:
        nm, sq = held_recs[rng.randrange(len(held_recs))]
        p = rng.randrange(0, len(sq) - 160)
        sub = sq[p:p + 155]
        if "N" in sub: continue
        rd = mutate_read(sub, 0.005)
        if len(rd) == 150:
            if rng.random() < 0.5: rd = rc(rd)
            whole_reads.append((f"whole_{len(whole_reads)}_{nm}_{p}", rd))

    tries = 0
    while (len(nonref_kmers) < 20000 or len(nonref_reads) < 10000) and tries < 8_000_000:
        tries += 1
        nm, sq = held_recs[rng.randrange(len(held_recs))]
        p = rng.randrange(100, len(sq) - 200)
        k31 = sq[p:p + 31]
        ck = encode_canon_31(k31)
        if ck < 0 or ck in grch_kmers: continue
        if len(nonref_kmers) < 20000 and ck not in nonref_seen:
            nonref_seen.add(ck)
            nonref_kmers.append(k31 if rng.random() < 0.5 else rc(k31))
        if len(nonref_reads) < 10000:
            off = rng.randrange(0, 120)
            sub = sq[p - off : p - off + 155]
            if len(sub) == 155 and "N" not in sub:
                rd = mutate_read(sub, 0.005)
                if len(rd) == 150:
                    if rng.random() < 0.5: rd = rc(rd)
                    nonref_reads.append((f"nonref_{len(nonref_reads)}_{nm}_{p - off}", rd))

    (OUT / "nonref_31mers.q").write_text("\n".join(nonref_kmers) + "\n")
    with open(OUT / "heldout_reads_whole.fa", "w") as f:
        for h, s in whole_reads: f.write(f">{h}\n{s}\n")
    with open(OUT / "heldout_reads_nonref.fa", "w") as f:
        for h, s in nonref_reads: f.write(f">{h}\n{s}\n")

    gt_reads, target_hs = [], set(range(0, 442, 22))
    with open(PANEL_FA) as f:
        rec_idx, cur = -1, []
        def flush_gt(hidx, seq_str):
            if hidx not in target_hs or len(seq_str) < 200: return
            got = 0
            while got < 500:
                p = rng.randrange(0, len(seq_str) - 160)
                sub = seq_str[p:p + 155]
                if "N" in sub: continue
                rd = mutate_read(sub, 0.005)
                if len(rd) != 150: continue
                st = rng.randrange(2)
                if st == 1: rd, tpos = rc(rd), p + 150 - 31
                else: tpos = p
                gt_reads.append((f"gt_{len(gt_reads)} h={hidx} pos={tpos} st={st}", rd))
                got += 1
        for ln in f:
            ln = ln.strip()
            if not ln: continue
            if ln.startswith(">"):
                if rec_idx >= 0 and cur: flush_gt(rec_idx, "".join(cur).upper())
                rec_idx += 1; cur = []
            elif rec_idx in target_hs: cur.append(ln)
        if rec_idx >= 0 and cur: flush_gt(rec_idx, "".join(cur).upper())
    with open(OUT / "panel_gt_reads.fa", "w") as f:
        for h, s in gt_reads: f.write(f">{h}\n{s}\n")

if __name__ == "__main__":
    main()
