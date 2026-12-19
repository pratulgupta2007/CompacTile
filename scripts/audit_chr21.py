"""Reconstruct the chr21 interval and window audit in Supplement S1.3."""
import argparse
import bisect
import csv
from collections import defaultdict
import hashlib
from pathlib import Path
import random
import subprocess
import time
from urllib.request import Request, urlopen

ROOT = Path(__file__).resolve().parents[1]
URL = ("https://human-pangenomics.s3.amazonaws.com/pangenomes/freeze/release2/"
       "minigraph-cactus/v2.1/hprc-v2.1-mc-grch38/hprc-v2.1-mc-grch38.full.maf.gz")
SHA = "bc393e6d1d3c06ce6dc3c41955d890078d1995e7c68b3155d01af506200b9cc9"


def fetch(path):
    # Include a complete trailing BGZF block. The parser uses the historical
    # end anchor within this slice, not the beginning of chromosome 22.
    lo, end = 1838392368536971 >> 16, (1883102661813145 >> 16) + 65536
    step = 16 * 1024 * 1024
    with path.open("wb") as output:
        for i in range(lo, end, step):
            j = min(end, i + step) - 1
            for attempt in range(4):
                try:
                    req = Request(URL, headers={"Range": f"bytes={i}-{j}"})
                    with urlopen(req, timeout=60) as r:
                        if r.status != 206 or not r.headers["Content-Range"].startswith(f"bytes {i}-{j}/"):
                            raise ValueError("Unexpected byte range")
                        data = r.read()
                        if len(data) != j - i + 1:
                            raise ValueError("Truncated byte range")
                    break
                except (ValueError, OSError):
                    if attempt == 3:
                        raise
                    time.sleep(2**attempt)
            output.write(data)


def tabulate(path, folder):
    by = defaultdict(list)
    with path.open() as stream:
        for line in stream:
            name, *vals = line.split()
            sep = "#" if "#" in name else "."
            bits = name.split(sep, 2)
            if len(bits) == 3:
                by[sep.join(bits[:2])].append((int(vals[0]), bits[2], list(map(int, vals))))
    panel = []
    for h in sorted(by):
        _, contig, v = max(by[h])
        if v[2] >= 25_000_000:
            panel.append((h + "#" + contig, v))
    if len(panel) != 457:
        raise ValueError("Unexpected candidate count")
    rng = random.Random(20261215)
    rng.shuffle(panel)
    with (folder / "chr21_panel.csv").open("w", newline="") as f:
        out = csv.writer(f)
        out.writerow(("slot source contig_bp retained_bp native_start native_end_exclusive "
                      "minus_bp removed_non_acgt gap_joins skipped_bp windows_crossing_gaps").split())
        for i, (name, v) in enumerate(panel[:101]):
            _, length, n, start, end, neg, drop, amb, num, skipped, *joins = v
            if drop or n + amb + skipped != end - start or len(joins) != num:
                raise ValueError(f"Unexpected interval accounting for {name}")
            # Count the complement to avoid double counting windows spanning two gaps.
            hit = n - 30 - sum(max(0, b - a - 30) for a, b in zip([0] + joins, joins + [n]))
            out.writerow([i if i < 100 else "holdout", name, length, n, start, end,
                          neg, amb, num, skipped, hit])
    # The final record above is the holdout. Keep the original RNG state and
    # exclusive upper bound, including the strand draw on every sampled window.
    with (folder / "chr21_crossings.csv").open("w", newline="") as f:
        out = csv.writer(f)
        out.writerow("width sample_index start_in_concatenation reverse_complement first_join".split())
        for width, count in [(31, 50000), (150, 2000)]:
            seen = 0
            for i in range(count):
                x = rng.randrange(n - width)
                reverse = int(rng.random() < .5)
                j = bisect.bisect_right(joins, x)
                if j < len(joins) and joins[j] < x + width:
                    out.writerow([width, i, x, reverse, joins[j]])
                    seen += 1
            print(width, seen, "of", count)
    for file in ["chr21_panel.csv", "chr21_crossings.csv"]:
        if (folder / file).read_text() != (ROOT / "data" / file).read_text():
            raise ValueError(f"Reconstruction differs from {file}")
        print("PASS", file)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--workdir", type=Path, required=True, help="New output directory")
    ap.add_argument("--slice", type=Path, help="Existing 682,290,470-byte BGZF slice")
    args = ap.parse_args()
    w = args.workdir.resolve()
    w.mkdir(parents=True, exist_ok=False)
    source = args.slice or w / "chr.bgz"
    if not args.slice:
        fetch(source)
    with source.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != SHA:
            raise ValueError("Unexpected chr21 slice SHA-256")
    exe = w / "intervals"
    subprocess.run(["g++", "-std=c++20", "-O3", ROOT / "src/chr21_intervals.cpp",
                    "-lz", "-o", exe], check=True)
    path = w / "intervals.txt"
    with path.open("w") as out:
        subprocess.run([exe, source], stdout=out, check=True)
    tabulate(path, w)

