#!/usr/bin/env python3
"""Split raw (possibly wrapped or IUPAC/N-containing) FASTA records into maximal
unambiguous A/C/G/T runs of length >= k, emitting a normalized FASTA, run IDs,
and a reversible (accession_id, local_offset) JSON projection map."""
from pathlib import Path
import json, re, sys


def normalize_fasta(in_fa: Path, out_fa: Path, out_ids: Path, out_proj: Path, k: int = 15):
    recs, name, chunks = [], None, []
    for ln in in_fa.read_text(encoding="utf8").splitlines():
        if ln.startswith(">"):
            if name is not None:
                recs.append((name, "".join(chunks).upper()))
            name = ln[1:].strip().split()[0]
            chunks = []
        else:
            chunks.append(ln.strip())
    if name is not None:
        recs.append((name, "".join(chunks).upper()))

    seen = set()
    for n, _ in recs:
        if n in seen:
            raise ValueError(f"Duplicate FASTA accession ID: {n}")
        seen.add(n)

    runs, run_ids, proj = [], [], []
    for acc_id, (acc_name, seq) in enumerate(recs):
        for m in re.finditer(r"[ACGT]+", seq):
            sub = m.group(0)
            if len(sub) < k:
                continue
            off = m.start()
            rname = f"{acc_name}:{off}" if (off > 0 or len(sub) < len(seq)) else acc_name
            runs.append((rname, sub))
            run_ids.append(rname)
            proj.append({"run_id": len(proj), "accession_id": acc_id, "accession": acc_name, "offset": off, "length": len(sub)})

    out_fa.write_text("".join(f">{n}\n{s}\n" for n, s in runs), encoding="utf8")
    out_ids.write_text("".join(f"{n}\n" for n in run_ids), encoding="utf8")
    out_proj.write_text(json.dumps({"k": k, "accessions": [n for n, _ in recs], "runs": proj}, indent=2), encoding="utf8")
    return len(recs), len(runs)


if __name__ == "__main__":
    if len(sys.argv) < 5:
        sys.exit("usage: normalize_fasta.py <in.fa> <out.fa> <out.ids> <out_proj.json> [k=15]")
    k_val = int(sys.argv[5]) if len(sys.argv) > 5 else 15
    n_acc, n_run = normalize_fasta(Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), Path(sys.argv[4]), k_val)
    print(f"Normalized {n_acc} accessions -> {n_run} unambiguous ACGT runs (k>={k_val}).")
