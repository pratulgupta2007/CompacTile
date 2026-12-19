# CompacTile

**CompacTile: Landmark-Compressed Exact Positional *k*-mer Indexing via Strand-Symmetric Local Tiling**

CompacTile (`CladeIndexV2`) is an exact all-occurrence positional *k*-mer index (one fixed odd $k$ from 11 to 31) pairing **Symmetric Local Tiling (SLT)** (CLI mode `clmt`: $s=16$, $r=23$, mean 47 bp, odd-$k$ symmetric flanks, parity-aware midpoint caps) with a **Tiered Minimizer Directory** ($\tau = 64$), alignment-free **Landmark Clade Compression** (`TLV4`: Syntenic Clustering, Dual-Strand Landmarks, LD Reordering, Split-Strand Clade Runs), and exact **Deferred Tile Voting** (Algorithm 1).

See the [results map](RESULTS_MAP.md) for figure and table inputs, archived measurements and replay commands.

## Repository Layout

```text
CompacTile/
├── CMakeLists.txt                       # Unified CMake build (zero-dep core + optional PF2/Move-r/VLBT + CTest)
├── README.md
├── LICENSE
├── requirements.txt                     # Python dependencies for figures & PDF verification
├── src/                                 # Active C++20/C index core, tests, and comparator harnesses
│   ├── index_v2.hpp                     # SLT (CLI: clmt), CDC, FixedGrid, and Tiered Minimizer Directory
│   ├── clade_origins.hpp                # Landmark Clade Compression (clustering, landmarks, LD, clade runs, TLV4)
│   ├── test_index_v2.cpp                # Exhaustive oracle test (SLT, clade runs, k=11..31, voting, edge cases)
│   ├── test_clmt.cpp                    # Theorem 1 self-test & boundary invariance verification
│   ├── bench_clade.cpp                  # Build, standalone VmHWM RSS, Locate, Count, Absent, and deferred voting CLI
│   ├── bench_multicore_clade.cpp        # Persistent std::barrier pinned 1/4/8-thread Locate/Count/Absent + 8t VmHWM
│   ├── bench_mover_64.cpp               # 64-bit forward-only Move-r (locate-move & locate-rlzsa) harness
│   ├── bench_vlbt.cpp                   # VLBT sr-index (vlbt_sri_va<4096,4096>, s=4/16) harness
│   ├── hla_vote_genotype.cpp            # Paired-end diploid HLA genotyper (CompacTile, native u64 PF2, Move-r)
│   ├── ablate_cdbg_claderuns.cpp        # 2x2 isolation harness (cDBG unitigs + clade runs)
│   ├── k_decomp.cpp                     # Exact N=1 vs. pooled edge-centric cDBG repeat/branching decomposition
│   ├── pigeonhole_audit.cpp             # Corollary 1 exact pigeonhole pruning verification
│   ├── dense.rs                         # Legacy Pufferfish2 dense_open/close FFI (native 2-bit u64 FFI is built by scripts/build_fair_pf2.sh)
│   └── archival/                        # Historical v1 / T1K 11-mer provider swap code
├── scripts/                             # Core reproducibility, audit, figure, and locked-2.50-GHz runner scripts
│   ├── verify_all.py                    # One-command clean-clone check (CMake + CTest + oracle + figures + PDF checks + tables)
│   ├── verify_tables.py                 # Checks archived results, manuscript values, PDF layout and citation keys
│   ├── run_oracle_audit.py              # End-to-end correctness oracle (SLT, TLV4, N-splits, RC, voting, k_decomp)
│   ├── reproduce_hla_public.py          # Public IPD-IMGT/HLA v3.66 download, CompacTile build, and exactness audit
│   ├── make_all_figures.py              # Regenerates publication Figures 1-4 dynamically from results/*.json
│   ├── build_fair_pf2.sh                # Builds native Rocket Lake 2-bit u64 + MaybeUninit libpufferfish_fair_u64.a
│   ├── normalize_fasta.py               # Splits raw/IUPAC FASTAs into maximal ACGT runs with reversible maps
│   ├── fetch_hprc_mhc.py                # HPRC v2.1 GRCh38-projected MHC extraction script
│   ├── fetch_1000g_hla_donors.py        # 15 multi-ancestry 1000G exome HLA slice fetcher & IGSR truth parser
│   └── archival/                        # Host-specific bare-metal benchmark drivers & historical run logs
├── results/                             # Frozen bare-metal JSON receipts (canonical: final_fair_2500mhz_suite.json)
├── data/                                # HPRC v2.1 Minigraph-Cactus MAF random-access index (.tai) & locus metadata
└── paper/                               # OUP Bioinformatics manuscript, supplement, 300-DPI figures, and PDFs
    ├── figures/                         # fig1_architecture.png .. fig4_pareto_and_voting.png
    └── oup/                             # CompacTile.tex, Supplement.tex, refs.bib, OUP template and PDFs
```

*(Note: CLI subcommands and frozen JSON receipts retain the internal rule identifier `clmt` / `CLMT_clade` for backward compatibility with all saved benchmark receipts.)*

## Local verification and public replay

Use a fresh Linux checkout (Ubuntu 24.04 or WSL2, Python 3.12, g++ 13, CMake 3.28, Make, zlib and TBB development headers). For example, install system packages with `sudo apt-get install git g++ make cmake python3-venv zlib1g-dev libtbb-dev`. Use a virtual environment outside the checkout.

~~~bash
git clone https://github.com/pratulgupta2007/CompacTile.git
cd CompacTile
git rev-parse HEAD
python3 -m venv ../ct-env
source ../ct-env/bin/activate
python3 -m pip install -r requirements-lock.txt
~~~

Run the offline verification (builds core C++20 targets with CMake, runs CTest `test_clmt` + `test_index_v2`, runs `run_oracle_audit.py`, regenerates all 4 figures, and runs `verify_tables.py`):

```bash
python3 scripts/verify_all.py
```

Or run individual checks directly:
```bash
# 1. Build zero-dependency core + run exhaustive unit tests (SLT, clade runs, k=11..31, voting)
cmake -S . -B build
cmake --build build --parallel 1
ctest --test-dir build --output-on-failure

# 2. Check selected receipt values, abstract, PDF layout and citation keys
python3 scripts/verify_tables.py

# 3. Reproduce IPD-IMGT/HLA v3.66 CompacTile builds (k=15 and k=31) and exactness audit from public download
python3 scripts/reproduce_hla_public.py
```

## Reproduce the HLA comparison from public inputs

Run from the repository root on Linux or WSL2. Use a new working directory in the Linux filesystem. We tested with Python 3.12, GCC 13, CMake 3.28, Git, Make, OpenMP and TBB development headers. The chromosome audit also needs zlib development headers. Initial setup requires internet access. Compilation of Move-r and its dependencies can take several minutes.

```bash
nice -n 15 python3 scripts/replay_hla.py --workdir /tmp/compactile-hla
```

This command retrieves IPD-IMGT/HLA 3.66.0, checks the archive and FASTA hashes, selects ACGT records at least 1,800 bases long and sorts by accession. Both the normalized FASTA (28,533 records, 139,224,526 bp) and the shared numeric-ID map must match the original SHA-256 values in `scripts/hla_panel.py`. The core-only `reproduce_hla_public.py` uses the same panel by default and still accepts a custom FASTA for exploratory checks.

The comparative replay builds CompacTile, its flat control and the forward-only 64-bit Move-r `locate-move` wrapper. The 14 source revisions in `data/move_replay_pins.json` pin the replay, including Move-r `a5b5246fc81c05c2cc72a0481bef984333c2be5e`. The historical receipt identifies the comparator as a bundled version. We do not assume binary identity with it.

- The public stream uses seed 20261215 and 1,000 reference 15-mers sampled with replacement, alternating orientation, followed by 100 uniform DNA 15-mers. Random probes can have hits. The pinned stream yields 5,813,260 hits and digest `2a10b4071806c8cb`, with 100 zero-hit queries.
- The harness compares CompacTile and flat results, then checks total hits and the 64-bit sorted-hit digest against Move-r. A separate rolling scan verifies every distinct query's oriented CompacTile tuples and count, weighting totals by query multiplicity.
- `receipt.json` records input and executable hashes, construction wall times, resident sorted lookup medians (three repetitions by default) and standalone Linux peak memory. Deployed bytes include the required Move-r `.bounds64` file. The shared accession list is itemized separately. Commands and detailed harness output are in `run.log`.
- Use `--fasta PATH` for a local copy of the unmodified 3.66.0 FASTA. Use `--bin-dir /tmp/compactile-hla/build` to reuse the three compiled targets in a new working directory. This skips the pinned source download and build, and the receipt marks the executables as prebuilt.
- Optional `--queries PATH` accepts one uppercase 15-mer per line. The exact original NA11995 file triggers checks for 50,838 queries, 75,836,770 hits and digest `d89edd5add1c0ade` from Table S4B. Donor data are excluded. The replay covers Locate and its count checks. The separate million-query absent stream, genotyping pipeline and other comparators are outside this replay.

The timings in the paper come from archived locked-clock runs. Local measurements use the current machine and stay in the new working directory. They never update `results/`.

## Audit the chromosome 21 coordinates

```bash
nice -n 15 python3 scripts/audit_chr21.py --workdir /tmp/compactile-chr21
```

This fetches and hashes a 682,290,470-byte range of the public HPRC v2.1 GRCh38 Minigraph-Cactus MAF. To reuse those bytes, pass `--slice /tmp/compactile-chr21/chr.bgz` with a new working directory. The parser uses the historical first and last chr21 anchors in `data/graph.full.maf.gz.tai`. The download extends to the next chromosome's first block for a complete trailing BGZF block.

The audit reconstructs interval lengths, the seeded panel selection and holdout starts. It checks every row against `data/chr21_panel.csv` and `data/chr21_crossings.csv`. The last panel row is the holdout. All offsets and sample indices are zero-based. A crossing requires a join strictly inside a window. The indexed texts are concatenations of retained segments with no separator at source gaps. This verifies the reconstruction in Supplement S1.3. It does not recover archived query bytes or measure native chromosome lookup.

## What the checks establish

| Evidence | Command or input | Scope |
|---|---|---|
| Core exactness | scripts/verify_all.py | Compiles the C++ tests, checks generated inputs with independent oracles, regenerates figures and validates stored results and PDF layout. |
| Public HLA Locate | scripts/replay_hla.py | Downloads pinned inputs and builds three engines. Query stream and checks are described above. |
| chr21 geometry | scripts/audit_chr21.py | Independently reconstructs interval and query-window counts. No native-coordinate timing. |
| Figure 3B / S5 | results/post_chr21_ablations.json and results/final_fair_2500mhz_suite.json | Compare MHC_N460_k15 coordinate bytes per unitig origin against total bytes per SLT origin. The hybrid total adds a separately priced dictionary. Unitig verification was sampled. |
| Tables 1–2 and S7C | results/final_fair_2500mhz_suite.json | Archived builds, resident timings, votes and paired donor calls. Use part4_hla_15donors_fair for the randomized comparison. |
| S7B | results/pigeonhole_filter.json and results/p1_capped_voting.json | Separate pruning audits and candidate timings. Timings exclude recovery of full weights. |

The historical drivers under scripts/archival reference machine-specific paths. The original MHC and chr21 input bytes, donor query streams, comparison binaries and locked-clock machine are not bundled. The supplied checks recompute figures and comparisons from receipts. They do not regenerate the complete historical experiments. Run timed comparisons serially. Keep the output directories and the checkout commit together.

## Pinned Benchmark Environment & Comparator Provenance

Full machine-readable provenance is saved in `results/comparator_versions.json`, and the canonical locked-clock benchmark receipt is `results/final_fair_2500mhz_suite.json`:

- **Host:** Intel Core i9-11900 (8 physical cores, Rocket Lake AVX2/BMI2, 62.52 GiB RAM, NVMe SSD), Arch Linux (`6.16.5-arch1-1`), `g++ (GCC) 15.2.1` (`-O3 -DNDEBUG -std=c++20 -march=native`), `rustc 1.100.1` (`-C target-cpu=native`), hardware-locked to `performance` governor at **2.50 GHz** (`intel_pstate/no_turbo=1`), measuring peak RAM via Linux kernel `/proc/self/status` `VmHWM` on standalone single-purpose processes.
- **Pufferfish2:** `COMBINE-lab/pufferfish2` commit `f0bcba7f`, compiled natively (`RUSTFLAGS="-C target-cpu=native"`) via `scripts/build_fair_pf2.sh` with native 2-bit `u64` FFI (`dense_count_u64_k`, `dense_buffer_u64_k`, `dense_unitig_query_u64_k` with live `out_occ` capping, `MaybeUninit` 512-entry `dense_project_votes_stream_k`), plus the upstream `WMWalkCache` off-by-one patch.
- **`piscem`:** `piscem 0.25.0` (`--dict sshash --no-ec-table -t 1`, `-k 15 -m 11` and `-k 31 -m 19`).
- **Move-r:** `LukasNalbach/Move-r` (`_locate_move` and `_locate_rlzsa`), forward-only 64-bit `bench_mover_64.cpp` with in-place reverse-complement buffer.
- **VLBT `sr-index`:** `ddiazdom/VLBT` (`vlbt_sri_va<4096, 4096>`, `s=4` and `s=16`, Díaz-Domínguez & Mäkinen 2026), compiled `-O3 -DNDEBUG -std=c++20 -march=native -msse4.2 -mbmi2` via `src/bench_vlbt.cpp`.
- **T1K:** `v1.0.5` (`commit 9f09f4dc`, `--relaxIntronAlign -t 1 / -t 8`).

## Building Optional Comparator Harnesses

```bash
# 1. Build native Pufferfish2 2-bit u64 static library
PF2_SRC_DIR=/path/to/pufferfish2 bash scripts/build_fair_pf2.sh build/libpufferfish_fair_u64.a

# 2. Configure and build all CompacTile + comparator binaries via unified root CMakeLists.txt
cmake -S . -B build \
  -DPF2_LIB=$PWD/build/libpufferfish_fair_u64.a \
  -DMOVE_SRC=/path/to/Move-r \
  -DVLBT_SRC=/path/to/VLBT
cmake --build build --parallel 1
```

## Regenerating figures and rebuilding OUP PDFs

Use pdfLaTeX and BibTeX (TeX Live 2026, full installation or equivalent). The OUP class and bibliography style are included. With the Python environment active, run the following from the root.

~~~bash
bash scripts/build_paper.sh
~~~

This regenerates all four figures, compiles both documents with bibliography passes and checks the resulting PDFs. Outputs are paper/oup/CompacTile.pdf and paper/oup/Supplement.pdf. For a release check, run the following in a separate clean checkout. The destination must be new and outside the checkout.

~~~bash
nice -n 19 bash scripts/check_release.sh /tmp/compactile-release
~~~

For repeat checks, CT_CHR21_SLICE may point to the previously verified chr.bgz. CT_HLA_BIN_DIR may point to the three previously compiled HLA binaries. Leave both unset for fresh downloads and a full build. The HLA receipt identifies prebuilt binaries and records their hashes.

## License

MIT License (see `LICENSE`).
