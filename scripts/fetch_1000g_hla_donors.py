import argparse
import concurrent.futures
import json
import struct
import urllib.request
import zlib
from pathlib import Path

IGSR_TRUTH_URL = (
    "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/HLA_types/"
    "20181129_HLA_types_full_1000_Genomes_Project_panel.txt"
)
EXOME_INDEX_URL = (
    "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/phase3/"
    "20130502.phase3.exome.alignment.index"
)
OUT_DIR = Path("donors_15")

REGIONS = [
    (29909000, 29916000),  # HLA-A (GRCh37 chr6)
    (31235000, 31241000),  # HLA-C
    (31320000, 31326000),  # HLA-B
]

BASE_MAP = "=ACMGRSVTWYHKDBN"
RC_TBL = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s: str) -> str:
    return s.translate(RC_TBL)[::-1]


def reg2bins(beg: int, end: int) -> set:
    bins = {0}
    end -= 1
    for k in range(1 + (beg >> 26), 2 + (end >> 26)): bins.add(k)
    for k in range(9 + (beg >> 23), 10 + (end >> 23)): bins.add(k)
    for k in range(73 + (beg >> 20), 74 + (end >> 20)): bins.add(k)
    for k in range(585 + (beg >> 17), 586 + (end >> 17)): bins.add(k)
    for k in range(4681 + (beg >> 14), 4682 + (end >> 14)): bins.add(k)
    return bins


def http_get(url: str, start: int = None, end: int = None) -> bytes:
    req = urllib.request.Request(url)
    if start is not None and end is not None:
        req.add_header("Range", f"bytes={start}-{end}")
    with urllib.request.urlopen(req, timeout=60) as resp:
        return resp.read()


def parse_bai_chr6_chunks(bai: bytes, target_tid: int, regions):
    assert bai[:4] == b"BAI\x01"
    off = 4
    n_ref = struct.unpack_from("<i", bai, off)[0]; off += 4
    want_bins = set()
    for b, e in regions:
        want_bins |= reg2bins(b, e)
    chunks = []
    for tid in range(n_ref):
        n_bin = struct.unpack_from("<i", bai, off)[0]; off += 4
        for _ in range(n_bin):
            bin_id, n_chunk = struct.unpack_from("<Ii", bai, off); off += 8
            if tid == target_tid and bin_id in want_bins:
                for _ in range(n_chunk):
                    c_beg, c_end = struct.unpack_from("<QQ", bai, off); off += 16
                    chunks.append((c_beg, c_end))
            else:
                off += 16 * n_chunk
        n_intv = struct.unpack_from("<i", bai, off)[0]; off += 4
        off += 8 * n_intv
    return chunks


def decompress_bgzf_stream(buf: bytes) -> bytes:
    out = bytearray()
    pos = 0
    n = len(buf)
    while pos + 18 <= n:
        if buf[pos] != 31 or buf[pos + 1] != 139:
            break
        xlen = struct.unpack_from("<H", buf, pos + 10)[0]
        bsize = None
        ep = pos + 12
        end_extra = ep + xlen
        while ep + 4 <= end_extra:
            si1, si2, slen = struct.unpack_from("<BBH", buf, ep)
            if si1 == 66 and si2 == 67 and slen == 2:
                bsize = struct.unpack_from("<H", buf, ep + 4)[0]
            ep += 4 + slen
        if bsize is None:
            break
        blk_len = bsize + 1
        if pos + blk_len > n:
            break
        cdata = buf[pos + 12 + xlen : pos + blk_len - 8]
        out.extend(zlib.decompress(cdata, -15))
        pos += blk_len
    return bytes(out)


def find_chr6_tid(bam_url: str) -> int:
    hdr_raw = http_get(bam_url, 0, 131071)
    dec = decompress_bgzf_stream(hdr_raw)
    assert dec[:4] == b"BAM\x01"
    l_text = struct.unpack_from("<i", dec, 4)[0]
    off = 8 + l_text
    n_ref = struct.unpack_from("<i", dec, off)[0]; off += 4
    for tid in range(n_ref):
        l_name = struct.unpack_from("<i", dec, off)[0]; off += 4
        name = dec[off : off + l_name - 1].decode("ascii", errors="ignore")
        off += l_name + 4
        if name in ("6", "chr6"):
            return tid
    raise RuntimeError("chr6 not found in BAM header")


def fetch_donor(sample: str, bam_rel: str, bai_rel: str):
    base_url = "https://1000genomes.s3.amazonaws.com/phase3/"
    bam_url = base_url + bam_rel
    bai_url = base_url + bai_rel
    tid6 = find_chr6_tid(bam_url)
    bai = http_get(bai_url)
    chunks = parse_bai_chr6_chunks(bai, tid6, REGIONS)
    if not chunks:
        raise RuntimeError(f"{sample}: no chr6 HLA chunks")
    # Merge file-offset ranges (pad end by 65536 to include final full BGZF block)
    ranges = sorted((c0 >> 16, (c1 >> 16) + 65536) for c0, c1 in chunks)
    merged = []
    for s, e in ranges:
        if merged and s <= merged[-1][1] + 16384:
            merged[-1] = (merged[-1][0], max(merged[-1][1], e))
        else:
            merged.append((s, e))

    r1_map = {}
    r2_map = {}
    seen_rec = set()
    for fbeg, fend in merged:
        raw = http_get(bam_url, fbeg, fend)
        # Decompress BGZF blocks starting at fbeg
        pos = 0
        n = len(raw)
        buf = bytearray()
        while pos + 18 <= n:
            if raw[pos] != 31 or raw[pos + 1] != 139:
                break
            xlen = struct.unpack_from("<H", raw, pos + 10)[0]
            bsize = None
            ep = pos + 12
            end_extra = ep + xlen
            while ep + 4 <= end_extra:
                si1, si2, slen = struct.unpack_from("<BBH", raw, ep)
                if si1 == 66 and si2 == 67 and slen == 2:
                    bsize = struct.unpack_from("<H", raw, ep + 4)[0]
                ep += 4 + slen
            if bsize is None:
                break
            blk_len = bsize + 1
            if pos + blk_len > n:
                break
            cdata = raw[pos + 12 + xlen : pos + blk_len - 8]
            buf.extend(zlib.decompress(cdata, -15))
            pos += blk_len

        # Parse BAM records sequentially from decompressed stream
        # Note: if fbeg > 0, first record starts at exact uoffset of earliest chunk at fbeg
        uoff = min((c0 & 0xFFFF) for c0, _ in chunks if (c0 >> 16) == fbeg)
        data = bytes(buf)
        dlen = len(data)
        p = uoff
        while p + 4 <= dlen:
            bsz = struct.unpack_from("<I", data, p)[0]
            p += 4
            if bsz == 0 or p + bsz > dlen:
                break
            rec_end = p + bsz
            ref_id, rpos, l_rn, mapq, _bin, n_cigar, flag, l_seq = struct.unpack_from("<iiBBHHHi", data, p)
            if ref_id == tid6 and (flag & 1) and not (flag & 3852) and l_seq >= 50:
                if any(rb - 200 <= rpos <= re + 200 for rb, re in REGIONS):
                    qname = data[p + 32 : p + 32 + l_rn - 1].decode("ascii", errors="ignore")
                    seq_off = p + 32 + l_rn + 4 * n_cigar
                    seq_bytes = data[seq_off : seq_off + (l_seq + 1) // 2]
                    qual_bytes = data[seq_off + (l_seq + 1) // 2 : seq_off + (l_seq + 1) // 2 + l_seq]
                    chars = []
                    for i in range(l_seq):
                        b = seq_bytes[i >> 1]
                        nib = (b >> 4) if (i & 1) == 0 else (b & 0xF)
                        chars.append(BASE_MAP[nib])
                    seq = "".join(chars)
                    qual = "".join(chr(q + 33) for q in qual_bytes)
                    if flag & 16:
                        seq = revcomp(seq)
                        qual = qual[::-1]
                    key = (qname, bool(flag & 64))
                    if key not in seen_rec:
                        seen_rec.add(key)
                        if flag & 64:
                            r1_map[qname] = (seq, qual)
                        elif flag & 128:
                            r2_map[qname] = (seq, qual)
            p = rec_end

    common = sorted(set(r1_map.keys()) & set(r2_map.keys()))
    ddir = OUT_DIR / sample
    ddir.mkdir(exist_ok=True)
    with (ddir / "1.fq").open("w", newline="\n") as f1, (ddir / "2.fq").open("w", newline="\n") as f2:
        for qn in common:
            s1, q1 = r1_map[qn]
            s2, q2 = r2_map[qn]
            f1.write(f"@{qn}/1\n{s1}\n+\n{q1}\n")
            f2.write(f"@{qn}/2\n{s2}\n+\n{q2}\n")
    return sample, len(common), len(r1_map[common[0]][0]) if common else 0


def ensure_file(path: Path, url: str) -> Path:
    if not path.exists():
        print(f"Downloading {url} -> {path} ...", flush=True)
        urllib.request.urlretrieve(url, path)
    return path


def main():
    global OUT_DIR
    ap = argparse.ArgumentParser(description="Fetch 15 multi-ancestry 1000G exome HLA read slices & IGSR truth.")
    ap.add_argument("--outdir", type=Path, default=Path("donors_15"), help="Output directory for donor FASTQs & metadata")
    args = ap.parse_args()
    OUT_DIR = args.outdir
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    truth_path = ensure_file(OUT_DIR / "1000g_hla_truth.txt", IGSR_TRUTH_URL)
    index_path = ensure_file(OUT_DIR / "phase3_exome.index", EXOME_INDEX_URL)

    # Load truth
    truth = {}
    with truth_path.open() as f:
        hdr = f.readline()
        for ln in f:
            parts = ln.strip().split("\t")
            if len(parts) < 9:
                continue
            reg, pop, sid = parts[0], parts[1], parts[2]
            calls = parts[3:9]
            if any("/" in c or not c or c == "None" for c in calls):
                continue
            truth[sid] = {
                "region": reg, "pop": pop,
                "HLA-A": [f"HLA-A*{calls[0]}", f"HLA-A*{calls[1]}"],
                "HLA-B": [f"HLA-B*{calls[2]}", f"HLA-B*{calls[3]}"],
                "HLA-C": [f"HLA-C*{calls[4]}", f"HLA-C*{calls[5]}"],
            }

    # Map sample -> mapped exome bam
    bams = {}
    with index_path.open() as f:
        f.readline()
        for ln in f:
            parts = ln.strip().split("\t")
            if len(parts) < 3:
                continue
            bf, _, bi = parts[0], parts[1], parts[2]
            if ".mapped.ILLUMINA.bwa." in bf and bf.endswith(".bam"):
                sid = bf.split("/")[1]
                bams[sid] = (bf, bi)

    # Pick all 15 diverse donors across AFR, AMR, EAS, EUR, SAS (3 EUR core + 12 multi-ancestry)
    existing = ["NA12812", "HG00096", "NA06984"]
    by_reg = {"AFR": [], "AMR": [], "EAS": [], "EUR": [], "SAS": []}
    for sid, info in sorted(truth.items()):
        if sid in existing or sid not in bams:
            continue
        r = info["region"]
        if r in by_reg:
            by_reg[r].append(sid)

    picked = [s for s in existing if s in bams]
    quotas = [("AFR", 3), ("EAS", 3), ("AMR", 2), ("SAS", 2), ("EUR", 2)]
    for reg, q in quotas:
        picked.extend(by_reg[reg][:q])
    print(f"Picked {len(picked)} diverse donors:", [(s, truth[s]["region"], truth[s]["pop"]) for s in picked])

    results = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        futs = {ex.submit(fetch_donor, s, bams[s][0], bams[s][1]): s for s in picked}
        for fut in concurrent.futures.as_completed(futs):
            s = futs[fut]
            try:
                sid, npairs, rlen = fut.result()
                print(f"  [OK] {sid} ({truth[sid]['region']}/{truth[sid]['pop']}): {npairs} pairs, len={rlen}")
                results[sid] = {"pairs": npairs, "read_len": rlen, **truth[sid]}
            except Exception as e:
                print(f"  [ERR] {s}: {e}")

    (OUT_DIR / "donors_15_truth.json").write_text(json.dumps(results, indent=2))
    print(f"Saved {len(results)} donors truth JSON cleanly.")


if __name__ == "__main__":
    main()
