#!/usr/bin/env python3
"""Parse all 466 HPRC R2 chromAlias + t2t + fai annotations to build exact extraction
manifests for intact chr19, intact chr21 (>=25 Mbp), and 10 intact whole-human haplotypes (~30 Gbp)."""
import csv, json, os
from pathlib import Path

ROOT = Path(os.environ.get("COMPACTILE_HPRC_DIR", Path.home() / "compactile_data/hprc_r2"))
ANNO = ROOT / "annotations"

asms = []
with open(ROOT / "assemblies_release2_v1.0.index.csv") as f:
    for r in csv.DictReader(f):
        asms.append((r["sample_id"].strip(), r["haplotype"].strip(), r["assembly_name"].strip()))

print(f"Total R2 assemblies: {len(asms)}")
# Verify corrected haplotype assignments for HG01978, HG02257, HG03516
for sid in ["HG01978", "HG02257", "HG03516"]:
    hits = [x for x in asms if x[0] == sid]
    print(f"  Check {sid}: {hits}")

def parse_fai(p: Path):
    d = {}
    if not p.exists(): return d
    for ln in p.read_text().splitlines():
        if not ln.strip(): continue
        parts = ln.split("\t")
        d[parts[0]] = int(parts[1])
    return d

def parse_alias(p: Path):
    # maps base ucsc chr (e.g. chr19 or chr21, including chr21_*_random) -> list of contig ids
    d = {}
    if not p.exists(): return d
    for ln in p.read_text().splitlines():
        if not ln.strip() or ln.startswith("#"): continue
        parts = ln.split("\t")
        if len(parts) >= 2:
            base_chr = parts[1].split("_")[0]
            d.setdefault(base_chr, []).append(parts[0])
    return d

def parse_t2t(p: Path):
    # maps seq_id -> (chr_name, level, length, num_gaps, total_gap_len)
    d = {}
    if not p.exists(): return d
    for ln in p.read_text().splitlines()[1:]:
        if not ln.strip(): continue
        parts = ln.split("\t")
        if len(parts) >= 6:
            d[parts[0]] = (parts[1], parts[2], int(parts[3]), int(parts[4]), int(parts[5]))
    return d

for chrom, min_len, out_name in [("chr19", 45_000_000, "chr19_manifest.tsv"),
                                  ("chr21", 25_000_000, "chr21_manifest.tsv")]:
    rows = []
    n_t2t_ctg = n_t2t_scf = n_non_t2t = n_missing = 0
    total_bp = 0
    for sid, hap, asm in asms:
        fai = parse_fai(ANNO / f"{asm}.fai")
        ali = parse_alias(ANNO / f"{asm}.chromAlias.txt")
        t2t = parse_t2t(ANNO / f"{asm}.t2t.tsv")
        cands = []
        # Prefer chromAlias matches; also include any t2t.tsv match for this chrom
        seen = set()
        for cid in ali.get(chrom, []):
            if cid in fai and cid not in seen:
                seen.add(cid)
                cands.append((fai[cid], cid))
        for cid, info in t2t.items():
            if info[0] == chrom and cid in fai and cid not in seen:
                seen.add(cid)
                cands.append((fai[cid], cid))
        cands.sort(reverse=True)
        if not cands or cands[0][0] < min_len:
            n_missing += 1
            continue
        best_len, best_cid = cands[0]
        tinfo = t2t.get(best_cid)
        if tinfo:
            status = f"T2T_{tinfo[1]}"
            gaps = tinfo[3]
            if tinfo[1] == "contig": n_t2t_ctg += 1
            else: n_t2t_scf += 1
        else:
            status = "non_T2T"
            gaps = -1
            n_non_t2t += 1
        rows.append((sid, hap, asm, best_cid, best_len, status, gaps))
        total_bp += best_len
    with open(ROOT / out_name, "w") as out:
        out.write("sample_id\thaplotype\tassembly_name\tcontig_id\tlength\tt2t_status\tnum_gaps\n")
        for r in rows:
            out.write("\t".join(map(str, r)) + "\n")
    lens = [r[4] for r in rows]
    print(f"{chrom}: N={len(rows)} (missing<{min_len/1e6:.0f}M={n_missing}) | total={total_bp/1e9:.2f} Gbp | "
          f"min={min(lens)/1e6:.2f}M med={sorted(lens)[len(lens)//2]/1e6:.2f}M max={max(lens)/1e6:.2f}M | "
          f"T2T_ctg={n_t2t_ctg} T2T_scf={n_t2t_scf} non_T2T={n_non_t2t}")

# Select 10 intact whole-human haplotypes (5 diploid HPRC donors = ~30 Gbp, highest T2T counts, sorted deterministically)
donor_map = {}
for sid, hap, asm in asms:
    fai = parse_fai(ANNO / f"{asm}.fai")
    t2t = parse_t2t(ANNO / f"{asm}.t2t.tsv")
    donor_map.setdefault(sid, []).append((len(t2t), sum(fai.values()), len(fai), hap, asm))
# Pick 5 complete diploid donors with highest combined T2T chromosome count
diploids = []
for sid, lst in donor_map.items():
    if len(lst) == 2:
        t2t_sum = lst[0][0] + lst[1][0]
        bp_sum = lst[0][1] + lst[1][1]
        diploids.append((-t2t_sum, sid, bp_sum, lst))
diploids.sort()
wg10 = []
for neg_t2t, sid, bp_sum, lst in diploids[:5]:
    for t2t_c, bp, nctg, hap, asm in sorted(lst, key=lambda x: x[3]):
        wg10.append((sid, hap, asm, bp, nctg, t2t_c))
with open(ROOT / "wg10_manifest.tsv", "w") as out:
    out.write("sample_id\thaplotype\tassembly_name\ttotal_bp\tn_contigs\tn_t2t\n")
    for r in wg10:
        out.write("\t".join(map(str, r)) + "\n")
print(f"WG10 (5 diploid donors = 10 haplotypes): total={sum(r[3] for r in wg10)/1e9:.2f} Gbp, "
      f"total_contigs={sum(r[4] for r in wg10)}, samples={[r[2] for r in wg10]}")
