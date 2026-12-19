"""Rebuild the exact benchmark panel and accession map from IPD-IMGT/HLA 3.66."""
import hashlib
from pathlib import Path
from urllib.request import urlretrieve
from zipfile import ZipFile

URL = "https://raw.githubusercontent.com/ANHIG/IMGTHLA/3660/fasta/hla_gen.fasta.zip"
ZIP = "60620c7ea1878add5eb413c69c16d936c63b5317fa268d3f613373674cd9ad55"
RAW = "ea040e63e686b4038f43c832c593de1bbcca5022ae69e72c431b5397089513e3"
PANEL = "a6fd96621a5f8da327407272eb5ce0b7a5a04685e6b9be9330f0263ec927f994"
IDS = "296ed82fda8e9d6c346c6c38aa0d571631f26bb2cf1e5b28d44ec73cd869c00a"


def sha(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def check(path, expected):
    if sha(path) != expected:
        raise ValueError(f"Unexpected SHA-256 for {path}, expected {expected}")


def download(folder):
    raw = folder / "hla_gen.fasta"
    if not raw.exists():
        archive = folder / "hla_gen.fasta.zip"
        urlretrieve(URL, archive)
        check(archive, ZIP)
        with ZipFile(archive) as z:
            name, = [n for n in z.namelist() if n.endswith("hla_gen.fasta")]
            raw.write_bytes(z.read(name))
    check(raw, RAW)
    return raw


def panel(raw, ref, ids):
    check(raw, RAW)
    records = {}
    for row in raw.read_bytes().split(b">")[1:]:
        header, *lines = row.splitlines()
        seq = b"".join(lines).upper()
        if len(seq) >= 1800 and set(seq) <= set(b"ACGT"):
            records[header.split()[0].split(b":")[-1]] = seq
    with ref.open("wb") as fasta, ids.open("wb") as names:
        for i, key in enumerate(sorted(records)):
            names.write(key + b"\n")
            fasta.write(f">h{i}\n".encode() + records[key] + b"\n")
    check(ref, PANEL)
    check(ids, IDS)
    return len(records), sum(map(len, records.values()))

