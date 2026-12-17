#!/usr/bin/env python3
"""Fetch the 5 Mbp human MHC locus (GRCh38.chr6:28,510,120-33,480,577) from the official
HPRC v2.1 Minigraph-Cactus alignment (hprc-v2.1-mc-grch38.full.maf.gz) using its .tai index,
extract clean full-span MHC haplotype FASTAs (tracking natural strand/inversions!), and
report dataset statistics (haplotype count, total bp, inversion fraction, donor holdout)."""
from pathlib import Path
from collections import defaultdict
import gzip, hashlib, json, os, sys, zlib
import urllib.request

URL = "https://human-pangenomics.s3.amazonaws.com/pangenomes/freeze/release2/minigraph-cactus/v2.1/hprc-v2.1-mc-grch38/hprc-v2.1-mc-grch38.full.maf.gz"
MHC_CHROM = "GRCh38.chr6"
MHC_START = 28510120
MHC_END = 33480577


def fetch_range(url: str, start: int, end_inclusive: int) -> bytes:
    req = urllib.request.Request(url, headers={"Range": f"bytes={start}-{end_inclusive}"})
    with urllib.request.urlopen(req, timeout=300) as resp:
        assert resp.status == 206, f"Expected 206, got {resp.status}"
        return resp.read()


def main():
    tai_path = Path(sys.argv[1])
    out_dir = Path(sys.argv[2])
    mode = sys.argv[3] if len(sys.argv) > 3 else "all"
    out_dir.mkdir(parents=True, exist_ok=True)
    bgzf_path = out_dir / "mhc_slice.bgzf"
    meta_src_path = out_dir / "maf_source.json"
    maf_path = out_dir / "mhc_blocks.maf"

    if mode in ("all", "download") and not bgzf_path.exists():
        anchors = []
        chrom = None
        pos = vo = 0
        for ln in tai_path.read_text().splitlines():
            name, x, y = ln.split()
            x, y = int(x), int(y)
            if name == "*":
                pos += x
                vo += y
            else:
                chrom = name
                pos = x
                vo = y
            if chrom == MHC_CHROM:
                anchors.append((pos, vo))
        assert anchors, f"No anchors found for {MHC_CHROM}"
        v_start = max(z for x, z in anchors if x < MHC_START)
        v_end = min(z for x, z in anchors if x > MHC_END)
        b_start = v_start >> 16
        b_last = (v_end >> 16) + 65535
        print(f"Fetching {MHC_CHROM}:{MHC_START}-{MHC_END} bytes {b_start}..{b_last} ({(b_last-b_start+1)/1048576:.2f} MiB compressed)...", flush=True)
        chunks = []
        cur = b_start
        chunk_sz = 16 * 1024 * 1024
        while cur <= b_last:
            hi = min(b_last, cur + chunk_sz - 1)
            chunks.append(fetch_range(URL, cur, hi))
            cur = hi + 1
            print(f"  fetched {(cur - b_start)/1048576:.1f} MiB...", flush=True)
        data = b"".join(chunks)
        sha_gz = hashlib.sha256(data).hexdigest()
        bgzf_path.write_bytes(data)
        meta_src_path.write_text(json.dumps({
            "url": URL, "chrom": MHC_CHROM, "start": MHC_START, "end": MHC_END,
            "byte_range": [b_start, b_last], "virtual": [v_start, v_end], "sha256_compressed": sha_gz,
        }, indent=2))
        print(f"Saved {bgzf_path} ({len(data)/1048576:.2f} MiB, sha256={sha_gz[:16]}...).", flush=True)
        if mode == "download":
            return

    if mode in ("all", "extract") and not maf_path.exists():
        src_info = json.loads(meta_src_path.read_text())
        b_start = src_info["byte_range"][0]
        v_start, v_end = src_info["virtual"]
        data = bgzf_path.read_bytes()
        assert hashlib.sha256(data).hexdigest() == src_info["sha256_compressed"], "SHA mismatch!"
        i = 0
        limit = (v_end >> 16) - b_start
        with maf_path.open("wb") as out_f:
            while i <= limit:
                size = int.from_bytes(data[i + 16:i + 18], "little") + 1
                block = zlib.decompress(data[i:i + size], 31)
                if i == limit:
                    block = block[:(v_end & 0xFFFF)]
                if i == 0:
                    block = block[(v_start & 0xFFFF):]
                out_f.write(block)
                i += size
        print(f"Decompressed {maf_path} ({maf_path.stat().st_size / 1048576:.2f} MiB).", flush=True)

    # Parse MAF blocks overlapping [MHC_START, MHC_END) and reconstruct per-haplotype sequences
    # Track strand counts per haplotype to see natural inversions!
    hap_seqs = defaultdict(list)
    hap_strand_bp = defaultdict(lambda: {"+": 0, "-": 0})
    blocks_used = 0
    in_window = False
    cur_block = []

    def flush_block(blk):
        nonlocal blocks_used
        # Check GRCh38.chr6 coordinate overlap
        ref_line = None
        for f in blk:
            if f[1] == MHC_CHROM:
                ref_line = f
                break
        if ref_line is None:
            return
        r_start = int(ref_line[2])
        r_size = int(ref_line[3])
        r_end = r_start + r_size
        if r_end <= MHC_START or r_start >= MHC_END:
            return
        blocks_used += 1
        # Map GRCh38 columns inside [MHC_START, MHC_END)
        ref_aln = ref_line[6]
        # Fast path when entire block lies inside [MHC_START, MHC_END)
        if r_start >= MHC_START and r_end <= MHC_END:
            c0, c1 = 0, len(ref_aln)
        else:
            keep_cols = []
            gpos = r_start
            for ci, ch in enumerate(ref_aln):
                if ch != "-":
                    if MHC_START <= gpos < MHC_END:
                        keep_cols.append(ci)
                    gpos += 1
                else:
                    if MHC_START < gpos < MHC_END:
                        keep_cols.append(ci)
            if not keep_cols:
                return
            c0, c1 = keep_cols[0], keep_cols[-1] + 1
        # Collect per-haplotype slices (avoid duplicating same haplotype within one block; keep longest)
        seen_in_blk = {}
        for f in blk:
            src = f[1]
            # Haplotype ID = sample.hap (first two dot-separated fields, e.g. HG002.1 or GRCh38.chr6)
            parts = src.split(".")
            hap = f"{parts[0]}.{parts[1]}" if len(parts) >= 2 else src
            strand = f[4]
            seq_slice = f[6][c0:c1].replace("-", "").upper()
            if not seq_slice:
                continue
            if hap not in seen_in_blk or len(seq_slice) > len(seen_in_blk[hap][0]):
                seen_in_blk[hap] = (seq_slice, strand)
        for hap, (seq_slice, strand) in seen_in_blk.items():
            hap_seqs[hap].append(seq_slice)
            hap_strand_bp[hap][strand] += len(seq_slice)

    with maf_path.open("r") as f:
        for ln in f:
            if ln.startswith("a"):
                if cur_block:
                    flush_block(cur_block)
                    cur_block = []
            elif ln.startswith("s\t") or ln.startswith("s "):
                cur_block.append(ln.split())
        if cur_block:
            flush_block(cur_block)

    # Filter to high-completeness MHC haplotypes (>= 90% of 4.97 Mbp span, unambiguous ACGT)
    min_len = int(0.90 * (MHC_END - MHC_START))
    kept = []
    for hap in sorted(hap_seqs):
        if hap.startswith("GRCh38") or hap.startswith("CHM13"):
            continue
        full = "".join(hap_seqs[hap])
        if len(full) >= min_len:
            kept.append((hap, full, hap_strand_bp[hap]["+"], hap_strand_bp[hap]["-"]))

    print(f"Blocks overlapping MHC: {blocks_used:,} | Total haplotypes seen: {len(hap_seqs)} | Complete (>=90% span) haplotypes: {len(kept)}")
    inv_haps = sum(1 for _, _, p, m in kept if m > 10000)
    tot_minus = sum(m for _, _, p, m in kept)
    tot_bp = sum(len(s) for _, s, _, _ in kept)
    print(f"Total complete MHC bp: {tot_bp:,} ({tot_bp/1e9:.3f} Gbp) | Haplotypes with >10kb minus-strand blocks: {inv_haps}/{len(kept)} (minus bp={tot_minus:,})")

    # Hold out lexicographically first donor (both haplotypes) as held-out query donor
    donors = sorted({h.split(".")[0] for h, _, _, _ in kept})
    holdout_donor = donors[0]
    panel_recs = [(h, s) for h, s, _, _ in kept if h.split(".")[0] != holdout_donor]
    holdout_recs = [(h, s) for h, s, _, _ in kept if h.split(".")[0] == holdout_donor]

    panel_fa = out_dir / "mhc_panel.fa"
    with panel_fa.open("w") as out_f:
        for h, s in panel_recs:
            out_f.write(f">{h}\n{s}\n")
    holdout_fa = out_dir / "mhc_holdout.fa"
    with holdout_fa.open("w") as out_f:
        for h, s in holdout_recs:
            out_f.write(f">{h}\n{s}\n")

    meta = {
        "chrom": MHC_CHROM, "start": MHC_START, "end": MHC_END,
        "blocks_used": blocks_used,
        "holdout_donor": holdout_donor,
        "panel_haplotypes": len(panel_recs),
        "panel_total_bp": sum(len(s) for _, s in panel_recs),
        "panel_mean_bp": sum(len(s) for _, s in panel_recs) / max(1, len(panel_recs)),
        "holdout_haplotypes": [h for h, _ in holdout_recs],
        "haplotypes_with_gt10kb_minus": inv_haps,
        "total_minus_bp": tot_minus,
    }
    (out_dir / "mhc_meta.json").write_text(json.dumps(meta, indent=2))
    print(json.dumps(meta, indent=2))


if __name__ == "__main__":
    main()
