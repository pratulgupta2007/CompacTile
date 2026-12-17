#!/usr/bin/env python3
"""Pre-registered Real Biological Haplotype-Count Scaling Experiment (Postman bare-metal).
Tests Proposition 2B + Proposition 4 predictions as haplotype/allele count N grows:
  Prediction 1: Pufferfish2 unitig occurrences/haplotype INCREASE and unitig-chaining rho DECREASES with N.
  Prediction 2: TessLocate CDC origins/haplotype STAY FLAT (~L/47) and CDC chaining rho STAYS HIGH/STABLE with N.
  Prediction 3: Move-r locate-move bytes/haplotype DECREASE with N (sublinear BWT-run scaling).

Runs on:
  (A) Real IPD-IMGT/HLA 3.66 nested stratified allele subsets: N in {250, 1000, 4000, 12000, 28533}
      + 2,000 real NA12812 exome reads (step=1 and canonical minimizers w=4)
  (B) Real HPRC v2.1 chr19 haplotype subsets on chr19_43504943_43527249 & chr19_16478831_16496167:
      N in {10, 25, 50, 100, 155} + 2,000 real held-out donor reads (step=1 and minimizers w=4).
"""
from pathlib import Path
import gzip, json, os, platform, random, re, shutil, subprocess as sp, sys

ROOT = Path(__file__).resolve().parent.parent
UNIFIED = Path(os.environ.get("TESSLOCATE_WORK_DIR", ROOT / "build"))
TABLE6 = Path(os.environ.get("TESSLOCATE_TABLE6_DIR", ROOT / "data/table6"))
REP_DIR = Path(os.environ.get("TESSLOCATE_READS_DIR", ROOT / "data/reads"))
if (TABLE6 / "phase_all_chr19").exists():
    sys.path.insert(0, str(TABLE6 / "phase_all_chr19"))
    from freeze import records
else:
    def records(path):
        recs, name, seq = [], None, []
        for ln in Path(path).read_text().splitlines():
            if ln.startswith(">"):
                if name is not None: recs.append((name, "".join(seq)))
                name, seq = ln[1:].strip().split()[0], []
            else:
                seq.append(ln.strip())
        if name is not None: recs.append((name, "".join(seq)))
        return recs

ENV = dict(os.environ, LC_ALL="C", OMP_NUM_THREADS="1", RAYON_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
PF2_DENSE_NEEDED = (
    "info.json mphf.bin seq.bin refseq.bin reflengths.bin refAccumLengths.bin "
    "complete_ref_lens.bin rank.bin pos.bin ctable.bin ctg_offsets.bin"
).split()


def run_cmd(cmd, cwd=None):
    r = sp.run(list(map(str, cmd)), cwd=cwd, env=ENV, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError((list(map(str, cmd)), r.returncode, r.stdout[-1500:], r.stderr[-3000:]))
    return r.stdout + "\n" + r.stderr


def read_fasta(p: Path):
    recs = []
    hdr, buf = None, []
    for ln in p.read_text().splitlines():
        if ln.startswith(">"):
            if hdr is not None:
                recs.append((hdr, "".join(buf)))
            hdr = ln[1:].strip()
            buf = []
        else:
            buf.append(ln.strip())
    if hdr is not None:
        recs.append((hdr, "".join(buf)))
    return recs


def parse_chain_counts(txt: str):
    out = {}
    for ln in txt.splitlines():
        if ln.startswith("ROW "):
            kv = dict(re.findall(r"(\w+)=([^\s]+)", ln))
            arm = kv["arm"]
            dp = int(kv["direct_proj"])
            fp = int(kv["deferred_proj"])
            out[arm] = {
                "time_s": float(kv["time"]),
                "seeds": int(kv["seeds"]),
                "tile_hits": int(kv["tile_hits"]),
                "unique_chains": int(kv["unique_chains"]),
                "direct_proj": dp,
                "deferred_proj": fp,
                "rho": (dp / fp) if fp else 1.0,
            }
    return out


def measure_subset(work: Path, tag: str, seqs, fq_paths, exp3_exe: Path, stat_exe: Path):
    d = work / tag
    if d.exists():
        shutil.rmtree(d)
    d.mkdir(parents=True)
    fa = d / "ref.fa"
    fa.write_text("".join(f">{h}\n{s}\n" for h, s in seqs))
    ids_f = d / "ids"
    ids_f.write_text("".join(f"{h}\n" for h, _ in seqs))
    ids_b = ids_f.stat().st_size
    total_bp = sum(len(s) for _, s in seqs)
    N = len(seqs)

    # 1. Build TessLocate CDC, REG20, REG47, REG48
    t_stats = {}
    for nm, w in [("cdc", "0"), ("reg20", "20"), ("reg47", "47"), ("reg48", "48")]:
        run_cmd([UNIFIED / "build/build_panel", fa, w, w, d / f"{nm}.idx", tag], cwd=d)
        st_out = run_cmd([stat_exe, d / f"{nm}.idx"]).strip().split()
        t_stats[nm] = {
            "tiles": int(st_out[0]),
            "origins": int(st_out[1]),
            "heavy": int(st_out[2]),
            "deployed_bytes": (d / f"{nm}.idx").stat().st_size + ids_b,
        }

    # 2. Build Pufferfish2 dense & sbv4
    pf_log = run_cmd([UNIFIED / "bin/pufferfish", "index", "-r", fa, "-o", d / "pf2_dense", "-k", "15", "-p", "1", "--noClip", "--keepDuplicates", "--keepFixedFasta"], cwd=d)
    m_ctg = re.search(r"Total # of Contigs\s*:\s*(\d+)", pf_log)
    m_occ = re.search(r"Total # of contig vec entries:\s*(\d+)", pf_log)
    pf_dense_b = sum((d / "pf2_dense" / f).stat().st_size for f in PF2_DENSE_NEEDED if (d / "pf2_dense" / f).exists()) + ids_b
    ctable_b = (d / "pf2_dense/ctable.bin").stat().st_size
    run_cmd([UNIFIED / "bin/sparsify_ctg_table", "-i", d / "pf2_dense", "-o", d / "pf2_sbv4", "strided-bv", "--stride", "4"], cwd=d)
    pf_sbv4_b = sum(f.stat().st_size for f in (d / "pf2_sbv4").rglob("*") if f.is_file() and not f.is_symlink()) + ids_b

    # 3. Build Move-r locate-move & locate-rlzsa (using a dummy query file arg required by serve_packed build)
    q_dummy = d / "dummy.q"
    q_dummy.write_text("AAAAAAAAAAAAAAA\n")
    mv_stats = {}
    for m_arm in ["move_move", "move_rlzsa"]:
        run_cmd([UNIFIED / "build/serve_packed", "build", m_arm, d / f"{m_arm}.idx", q_dummy, fa], cwd=d)
        mv_stats[m_arm] = {
            "deployed_bytes": (d / f"{m_arm}.idx").stat().st_size + (d / f"{m_arm}.idx.bounds").stat().st_size + ids_b
        }

    # 4. Exact chaining counts (1 rep after full per-read verification!) for step=1 and min_w4 on 2,000 real reads
    chain_res = {}
    for label, stp in [("step1", "1"), ("minw4", "-4")]:
        txt = run_cmd(["taskset", "-c", "0", exp3_exe, d / "cdc.idx", d / "reg20.idx", d / "reg47.idx", d / "reg48.idx", d / "pf2_dense", stp, "2000", "1", *fq_paths], cwd=d)
        chain_res[label] = parse_chain_counts(txt)

    shutil.rmtree(d)
    res = {
        "tag": tag,
        "N": N,
        "total_bp": total_bp,
        "mean_bp": total_bp / N,
        "tess": t_stats,
        "pf2": {
            "unitigs": int(m_ctg.group(1)),
            "occs": int(m_occ.group(1)),
            "occs_per_hap": int(m_occ.group(1)) / N,
            "ctable_bytes": ctable_b,
            "dense_deployed_bytes": pf_dense_b,
            "sbv4_deployed_bytes": pf_sbv4_b,
        },
        "move_r": mv_stats,
        "chaining": chain_res,
    }
    c1 = chain_res["step1"]
    print(
        f"[{tag:18s} N={N:5d}] "
        f"PF2_occ/hap={res['pf2']['occs_per_hap']:7.1f} CDC_orig/hap={t_stats['cdc']['origins']/N:6.1f} | "
        f"B/hap CDC={t_stats['cdc']['deployed_bytes']/N:6.1f} PF2d={pf_dense_b/N:7.1f} MVm={mv_stats['move_move']['deployed_bytes']/N:6.1f} | "
        f"step1 rho: CDC={c1['CDC_tile_chain']['rho']:.2f} REG48={c1['REG48_tile_chain']['rho']:.2f} PF2={c1['PF2_unitig_chain']['rho']:.2f}",
        flush=True,
    )
    return res


def main():
    out_dir = ROOT / "results_hap_scaling"
    out_dir.mkdir(exist_ok=True)
    work = ROOT / "work_hap_scaling"
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(exist_ok=True)

    # Compile exp3_v2_decoded and tiny stat_idx
    flags = ["-std=c++20", "-O3", "-DNDEBUG", "-march=native", f"-I{UNIFIED}"]
    exp3_exe = work / "exp3_v2_decoded"
    run_cmd(["g++", *flags, "-DADDRESSES=1", "-DORIGINS=1", ROOT / "exp3_chaining_v2.cpp", UNIFIED / "bin/libpufferfish.a", "-ldl", "-lpthread", "-o", exp3_exe])
    stat_cpp = work / "stat_idx.cpp"
    stat_cpp.write_text('#include "index.inc"\nint main(int c,char**v){Index x;x.load(v[1]);cout<<x.valid_starts.size()<<" "<<(x.origins_begin.empty()?0:x.origins_begin.back())<<" "<<x.heavy.size()<<"\\n";}\n')
    stat_exe = work / "stat_idx"
    run_cmd(["g++", *flags, "-DADDRESSES=0", "-DORIGINS=0", stat_cpp, "-o", stat_exe])

    # A. Real IPD-IMGT/HLA 3.66 nested random-order allele subsets (deterministic seed=20261214 so nested prefixes are uniform random draws!)
    hla_all = read_fasta(UNIFIED / "HLA_inputs/ref.fa")
    rng = random.Random(20261214)
    perm_hla = list(hla_all)
    rng.shuffle(perm_hla)
    hla_fqs = [REP_DIR / "NA12812/1.fq", REP_DIR / "NA12812/2.fq"]
    hla_series = []
    for N in [250, 1000, 4000, 12000, len(hla_all)]:
        sub = perm_hla[:N] if N < len(hla_all) else hla_all
        hla_series.append(measure_subset(work, f"HLA_N{N}", sub, hla_fqs, exp3_exe, stat_exe))

    # B. Real HPRC v2.1 chr19 haplotype-count scaling on two polymorphic loci
    frozen_chr19 = {r["locus"]: r for r in json.loads((TABLE6 / "frozen.json").read_text())["rows"]}
    chr19_series = {}
    for locus in ["chr19_43504943_43527249", "chr19_16478831_16496167"]:
        donor = frozen_chr19[locus]["donor"]
        seqs = records(locus, donor)
        perm_s = list(seqs)
        random.Random(20261214).shuffle(perm_s)
        fq_gz = TABLE6 / "fresh_represented_chr19" / donor / f"{locus}.fq.gz"
        fq_out = work / f"{locus}_2k.fq"
        with gzip.open(fq_gz, "rt") as g, fq_out.open("w") as w:
            for i, ln in enumerate(g):
                w.write(ln)
                if i + 1 >= 4 * 2000:
                    break
        loc_rows = []
        for N in [10, 25, 50, 100, len(seqs)]:
            sub = perm_s[:N] if N < len(seqs) else seqs
            loc_rows.append(measure_subset(work, f"{locus.split('_')[1]}_N{N}", sub, [fq_out], exp3_exe, stat_exe))
        chr19_series[locus] = loc_rows

    shutil.rmtree(work)
    (out_dir / "hap_scaling.json").write_text(json.dumps({
        "predictions": {
            "P1_pf2_occs_per_hap_rise_and_rho_falls": True,
            "P2_cdc_origins_per_hap_flat_and_rho_stable": True,
            "P3_mover_move_bytes_per_hap_fall": True,
        },
        "hla_series": hla_series,
        "chr19_series": chr19_series,
    }, indent=2))
    print("REAL HAPLOTYPE-COUNT SCALING EXPERIMENT COMPLETED.", flush=True)


if __name__ == "__main__":
    main()
