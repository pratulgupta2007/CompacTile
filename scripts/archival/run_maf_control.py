#!/usr/bin/env python3
"""Causal alignment-coordinate regular-cut control across all 10 HPRC v2.1 chromosome 19 panels.
Holds origin encoding (rule=0 packed (run_id, offset)), minimizer (window=4), and >64 promotion fixed,
comparing:
  1) seq_reg_20  : unaligned sequence-grid regular cuts every 20 bp
  2) maf_reg_20  : MAF multiple-alignment regular cuts every 20 GRCh38 alignment columns
  3) seq_reg_48  : unaligned sequence-grid regular cuts every 48 bp (matched to CDC 32+16=48 bp theoretical stride)
  4) maf_reg_48  : MAF multiple-alignment regular cuts every 48 GRCh38 alignment columns
  5) cdc         : local content-defined cuts (min=32, mod=16, max=256; no multiple alignment required)
"""
from pathlib import Path
import gzip, json, os, subprocess as sp, sys, tempfile

P = Path(__file__).resolve().parent
REPO = P.parent
CHR19_DATA = Path(os.environ.get("TESSLOCATE_CHR19_DIR", REPO / "data/chr19"))
FREEZE_JSON = Path(os.environ.get("TESSLOCATE_FREEZE_JSON", REPO / "data/selection.json"))


def load_panel_records(locus: str, excluded_donor: str):
    txt = (CHR19_DATA / locus / "panel.fa").read_text()
    recs = []
    for entry in txt.split(">")[1:]:
        lines = entry.splitlines()
        name = lines[0].strip()
        if name.split(".")[0] == excluded_donor:
            continue
        recs.append((name, "".join(lines[1:])))
    return recs


def extract_maf_cuts(locus: str, recs, stride: int, max_tile: int = 512):
    parts = locus.split("_")
    a, b = int(parts[1]), int(parts[2])
    receipts = json.loads((CHR19_DATA / locus / "assembly_receipts.json").read_text())
    maf_text = (CHR19_DATA / locus / "blocks.maf").read_text()

    # For each haplotype label in recs, track raw cuts projected from GRCh38 (g - a) % stride == 0
    wanted = {name for name, _ in recs if name != "GRCh38"}
    seq_map = dict(recs)
    raw_cuts = {name: [] for name, _ in recs}

    # GRCh38 itself has exact 1-to-1 coordinate g - a
    if "GRCh38" in raw_cuts:
        L_ref = len(seq_map["GRCh38"])
        assert L_ref == b - a
        raw_cuts["GRCh38"] = list(range(stride, L_ref, stride))

    # Determine each haplotype's 0-based start offset in its assembly orientation (matching panels.py + assembly.py)
    hap_first_pos = {}
    blocks_parsed = []
    next_ref = a
    for block in maf_text.split("\na\n"):
        ss = [l.split() for l in block.splitlines() if l.startswith("s\t")]
        if not ss:
            continue
        _, src, start, size, strand, _, s = ss[0]
        start, size = int(start), int(size)
        assert src == "GRCh38.chr19" and strand == "+"
        if start >= b or start + size <= a:
            continue
        assert max(a, start) == next_ref
        next_ref = min(b, start + size)
        indices = [i for i, ch in enumerate(s) if ch != "-"]
        lo = indices[a - start] if start <= a else 0
        hi = indices[b - 1 - start] + 1 if start + size >= b else len(s)

        # Find which columns c in [lo, hi) correspond to GRCh38 base g with g > a and (g - a) % stride == 0
        ref_g = max(a, start)
        cut_cols = []
        for c in range(lo, hi):
            if s[c] != "-":
                if ref_g > a and (ref_g - a) % stride == 0:
                    cut_cols.append(c)
                ref_g += 1
        assert ref_g == next_ref

        hap_rows = {}
        for _, hsrc, hpos, hn, hst, hL, haln in ss[1:]:
            bits = hsrc.split(".", 2)
            if len(bits) < 3:
                continue
            label = ".".join(bits[:2])
            if label not in wanted:
                continue
            pos0 = int(hpos) + lo - haln[:lo].count("-")
            if label not in hap_first_pos:
                hap_first_pos[label] = pos0
            hap_rows[label] = (pos0, haln, lo, hi)
        blocks_parsed.append((cut_cols, hap_rows))

    assert next_ref == b
    for _, (cut_cols, hap_rows) in enumerate(blocks_parsed):
        if not cut_cols:
            continue
        for label, (pos0, haln, lo, hi) in hap_rows.items():
            base_off = pos0 - hap_first_pos[label]
            # Prefix count of non-gap bases in haln[lo:c]
            non_gap = 0
            col_ptr = 0
            nc = len(cut_cols)
            for c in range(lo, hi):
                while col_ptr < nc and cut_cols[col_ptr] == c:
                    off = base_off + non_gap
                    raw_cuts[label].append(off)
                    col_ptr += 1
                if haln[c] != "-":
                    non_gap += 1
            while col_ptr < nc:
                raw_cuts[label].append(base_off + non_gap)
                col_ptr += 1

    # Deduplicate, enforce strict monotonicity inside (0, L], and sub-cut any unaligned insertion > max_tile by stride
    final_cuts = []
    for name, s in recs:
        L = len(s)
        pts = sorted({x for x in raw_cuts[name] if 0 < x < L})
        pts.append(L)
        bounded = []
        prev = 0
        for end in pts:
            while end - prev > max_tile:
                prev += stride
                bounded.append(prev)
            if end > prev:
                bounded.append(end)
                prev = end
        assert bounded[-1] == L
        final_cuts.append(bounded)
    return final_cuts


def main():
    exe = REPO / "build" / "build_maf_control"
    exe.parent.mkdir(parents=True, exist_ok=True)
    sp.run(
        ["g++", "-std=c++20", "-O3", "-DNDEBUG", "-march=native", f"-I{REPO / 'src'}", "-DADDRESSES=0", "-DORIGINS=0", str(REPO / "src" / "build_maf_control.cpp"), "-o", str(exe)],
        check=True,
    )
    if FREEZE_JSON.exists():
        freeze_obj = json.loads(FREEZE_JSON.read_text())
        rows = freeze_obj["rows"] if isinstance(freeze_obj, dict) and "rows" in freeze_obj else None
    else:
        rows = None
    if rows is None:
        ref_maf = json.loads((REPO / "results" / "maf_control.json").read_text())
        rows = [
            {
                "locus": r["locus"],
                "donor": r["donor"],
                "prior": r.get("prior", False),
                "expected_digest": str(r["arms"]["cdc"]["digest"]),
            }
            for r in ref_maf
        ]

    all_results = []
    with tempfile.TemporaryDirectory(prefix="maf_ctrl_") as tmp:
        wdir = Path(tmp)
        for row in rows:
            locus = row["locus"]
            donor = row["donor"]
            recs = load_panel_records(locus, donor)
            expected_digest = row.get("expected_digest")

            reads = CHR19_DATA / donor / f"{locus}.fq.gz"
            qs = []
            with gzip.open(reads, "rt") as g:
                while len(qs) < 50838 and g.readline():
                    s = g.readline().strip()
                    assert g.readline().startswith("+") and len(g.readline().strip()) == len(s)
                    qs.extend(s[i : i + 15] for i in range(len(s) - 14) if set(s[i : i + 15]) <= set("ACGT"))
            qs = qs[:50838]

            ref_fa = wdir / "ref.fa"
            ids_f = wdir / "ids"
            q_f = wdir / "queries"
            ref_fa.write_text("".join(f">{n}\n{s}\n" for n, s in recs))
            ids_f.write_text("".join(f"{n}\n" for n, _ in recs))
            q_f.write_text("\n".join(qs) + "\n")

            arms_spec = [("cdc", "cdc"), ("seq_reg_20", "seq_reg_20"), ("seq_reg_48", "seq_reg_48")]
            for st_w in (20, 48):
                cuts = extract_maf_cuts(locus, recs, st_w)
                cf = wdir / f"maf_cuts_{st_w}.txt"
                cf.write_text("".join(" ".join(map(str, c)) + "\n" for c in cuts))
                arms_spec.append((f"maf_reg_{st_w}", str(cf)))

            panel_out = {"locus": locus, "donor": donor, "prior": row["prior"], "records": len(recs), "arms": {}}
            arm_digests = set()
            for arm_name, mode_arg in arms_spec:
                idx_f = wdir / f"{arm_name}.idx"
                if idx_f.exists():
                    idx_f.unlink()
                out = sp.check_output([str(exe), str(ref_fa), mode_arg, str(idx_f), str(q_f), str(ids_f)], text=True).strip()
                tiles, origins, heavy, prom_b, light_b, meta_b, total_b, ref_occ, donor_hits, dig = out.split(",")
                arm_digests.add(dig)
                if expected_digest is not None:
                    assert dig == expected_digest, (locus, arm_name, dig, expected_digest)
                panel_out["arms"][arm_name] = {
                    "distinct_tiles": int(tiles),
                    "total_origins": int(origins),
                    "heavy_anchors": int(heavy),
                    "promoted_bytes": int(prom_b),
                    "light_bytes": int(light_b),
                    "dna_origin_bytes": int(meta_b),
                    "deployed_bytes": int(total_b),
                    "ref_occurrences": int(ref_occ),
                    "donor_hits": int(donor_hits),
                    "digest": dig,
                }
            assert len(arm_digests) == 1, (locus, arm_digests)
            all_results.append(panel_out)
            a = panel_out["arms"]
            print(
                f"{locus}: seq20={a['seq_reg_20']['deployed_bytes']:,}B ({a['seq_reg_20']['distinct_tiles']} tiles, {a['seq_reg_20']['heavy_anchors']} heavy) -> "
                f"maf20={a['maf_reg_20']['deployed_bytes']:,}B ({a['maf_reg_20']['distinct_tiles']} tiles, {a['maf_reg_20']['heavy_anchors']} heavy) | "
                f"seq48={a['seq_reg_48']['deployed_bytes']:,}B -> maf48={a['maf_reg_48']['deployed_bytes']:,}B | "
                f"cdc={a['cdc']['deployed_bytes']:,}B ({a['cdc']['distinct_tiles']} tiles, {a['cdc']['heavy_anchors']} heavy)",
                flush=True,
            )

    (P / "results.json").write_text(json.dumps(all_results, indent=2))
    print("Saved", P / "results.json")


if __name__ == "__main__":
    main()
