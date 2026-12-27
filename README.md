# CompacTile

**CompacTile: Fast and Compact Coordinate Indexing for Unaligned Pangenomes via Local Tiling**

CompacTile (`compactile::CompacTile`) is a zero-dependency, OpenMP-parallel C++20 header-only index for exact all-occurrence positional lookup ($\mathrm{Locate}(P)$ and $\mathrm{Count}(P)$) over raw, unaligned FASTA pangenomes (plain `.fa`, transparent `.fa.gz` via `gzip -dc`, or `--fa -` stdin streaming) and allele databases. Reported offsets are 0-based native record coordinates across `N`-gaps, and self-reverse-complement (palindromic) matches are reported on both strands. One index answers exact queries for any pattern length $\ell \ge k$ (default odd $k = 31$), and exact shorter patterns down to $\ell \ge k - w + 1 = 19$ via centered canonical mod-minimizer flank completion.

It combines three layers:
1. **LP-SLT + Tile Compaction (Layer 1):** Non-strict local-minimum canonical open-syncmer tiling ($s=16$, $r=23$ or $15$, $M_{\mathrm{cap}}=244$) followed by single-table bidirected 1-to-1 chain compaction (`TUC`). Preserves native assembly coordinates across `N`-gaps, stays strand-symmetric, resynchronizes locally after indels, and partitions periodic satellite tandem arrays cleanly.
2. **Skew Mod-Minimizer Directory (Layer 2):** Prefix-indexed light buckets (8-bit fingerprints) with unified Layer-2 Equivalence Groups ($c \ge 2$), partitioned local-shard PTHash heavy directory ($\tau = 128$), canonical $t=6$ mod-minimizers ($w=13$), and a deduplicated exact 30-bp run-boundary cap table for $\ell < k$ queries.
3. **Landmark Clade Compression + Mode 2 Delta-RLE (Layer 3):** Two-phase single-copy and repeat-instance landmarks (linear table bound, Lemma 1), local minor-allele-frequency haplotype ordering per landmark, landmark-ordered tile IDs, multi-anchor clade runs (Mode 1), and periodic satellite delta run-length coding (Mode 2). Serialized indexes carry a whole-file 64-bit checksum verified before memory allocation and store front-coded FASTA record names.

See [RESULTS_MAP.md](RESULTS_MAP.md) for the exact mapping between paper tables/figures and archived bare-metal JSON receipts.

## Repository Layout

```text
CompacTile/
├── CMakeLists.txt                   # C++20 CMake build (zero-dep core + optional Move-r / VLBT + CTest)
├── README.md
├── RESULTS_MAP.md                   # Table/figure -> results/master_results.json provenance map
├── LICENSE
├── requirements.txt                 # Python dependencies for figures and manuscript checks
├── examples/
│   ├── mini.fa                      # Small bundled FASTA for Quick Start verification
│   └── mini.pats                    # Sample 31-mer and short-l patterns for Quick Start
├── figures/                         # Native TikZ sources (Figs. 1-2) and rendered PDF/PNG Figs. 1-5
├── data/
│   └── move_replay_pins.json        # Pinned Move-r and submodule commit hashes
├── src/
│   ├── compactile.hpp               # Core C++20 CompacTile engine (zero external dependencies)
│   ├── compactile_l2.hpp            # Layer-2 skew mod-minimizer directory, PTHash, LEG, and run-cap table
│   ├── bit_io.hpp                   # Bit-level stream encoder/decoder and streaming 64-bit file checksum
│   ├── compactile_bench.cpp         # CLI: build, query, locate, short-l, varlen, vote, and ablation modes
│   ├── l3_landmark_ablate.cpp       # Fixed-order Layer-3 landmark vs. Raw / Gamma / Golomb-Rice / Elias-Fano ablation
│   ├── read_place_ct.cpp            # CompacTile seed-and-vote placement harness (--nogroup, --band-shift B for HiFi)
│   ├── read_place_mover.cpp         # Move-r (locate-move / locate-rlzsa) placement comparator (bit-identical digests)
│   ├── test_compactile.cpp          # Verification suite (satellite insertion, 500 bit-flips, gzip guard, 1t==4t, short-l/varlen/multi-k oracle, 2,111 Theorem 1 checks)
│   ├── test_scale.cpp               # Large-scale 120k-edit Theorem 1 locality + 1.1 Gbp roundtrip verification
│   ├── unitig_ablate.cpp            # Isolated cDBG unitig vs. LP-SLT cut-rule control (Figure 4a, Table S4A)
│   ├── hla_genotype.cpp             # Paired-end EM diploid HLA class I genotyper (CompacTile arm; grouping switch)
│   ├── hla_genotype_pf2.cpp         # Paired-end EM diploid HLA class I genotyper (Pufferfish2 dense arm)
│   ├── dense.rs                     # Rust FFI entry point copied by scripts/build_fair_pf2.sh
│   ├── bench_pf2.cpp                # Standalone Pufferfish2 dense k<=31 query benchmark (2-bit u64 FFI)
│   ├── make_stratified_chr19.cpp    # Copy-number stratified chr19 query generator
│   ├── bench_mover_pfp.cpp          # L2-resident page-mapped + raw zero-translation Move-r harness
│   ├── bench_vlbt.cpp               # VLBT sr-index (s=4, 16) harness (in-memory libsais64 or external-memory Big-BWT)
│   └── measure.c                    # Lightweight peak-RSS wrapper
├── scripts/
│   ├── make_figures.py              # Regenerates Figures 1-5 (TikZ Figs. 1-2 + Matplotlib Figs. 3-5) into figures/
│   ├── ingest_verification.py       # Parses archived verification logs into results/master_results.json
│   ├── piscem_bench.rs              # Rust comparator for piscem-rs 0.12.1 (Count/Absent/Loc-U/Loc-S + hit digest)
│   ├── prep_hifi_chr19.py           # PacBio HiFi (10 kb / 15 kb, Q30) chr19 ground-truth & held-out generator
│   ├── extract_hprc_r2.py           # HPRC release 2 intact chromosome and whole-genome FASTA extractor
│   ├── build_hprc_manifests.py      # HPRC release 2 manifest builder
│   ├── fetch_hprc_annotations.py    # HPRC assembly metadata fetcher
│   ├── fetch_ecoli_ladder.py        # RefSeq E. coli divergence cohort builder
│   ├── rebin_ecoli_canonical.py     # Canonical Mash divergence cohort binning
│   ├── fetch_1000g_hla_donors.py    # 15-donor 1000 Genomes exome HLA slice fetcher & IGSR truth parser
│   ├── prep_extra_queries.py        # Query stream generator (random, chimeric absent, variable-length)
│   ├── prep_heldout_chr19.py        # Held-out chr19 disjoint haplotype & read-placement generator
│   ├── run_with_rss_cap.py          # 58 GiB resident+swap build ceiling enforcer
│   └── build_fair_pf2.sh            # Native Pufferfish2 2-bit u64 FFI builder
└── results/
    ├── master_results.json          # Canonical locked-2.50-GHz bare-metal benchmark receipts
    ├── rescue_results.json          # Stratified chr19, 5-module ablation, 15-donor HLA, and unitig logs
    ├── sb02_grouping_ablation.json  # 15-donor HLA grouped vs. ungrouped projection ablation
    ├── unitig_control/              # cDBG unitig vs. LP-SLT cut-rule control logs on intact chr19
    ├── test_suite.log               # Archived verification suite log
    ├── test_scale_locality.log      # Archived 120,000-edit Theorem 1 locality log
    ├── chr1_build.log               # Intact chr1 (N=275, 67.97 Gbp) build log
    ├── mm_ladder_fastharness.log    # Move-r locate-move ladder replay log
    ├── pf2_size_recheck.log         # Pufferfish2 chr19/HLA size verification log
    ├── pf2_hla_sparsify_sizes.log   # Pufferfish2 HLA sparsification size log
    ├── test_scale_roundtrip.log     # 1.1 Gbp build/save/load roundtrip log
    └── datasets.sha256              # SHA-256 digests of benchmark FASTA cohorts (wg100 streamed from HPRC R2 AGC)
```

## Quick Start (Zero External Dependencies)

Build the core C++20 binaries and run the verification suite on Linux, macOS, or WSL2 (GCC 12+ / Clang 15+ with C++20):

```bash
cmake -S . -B build
cmake --build build --parallel
ctest --test-dir build --output-on-failure
```

Or compile the test suite directly with AddressSanitizer and UndefinedBehaviorSanitizer:

```bash
g++ -std=c++20 -O2 -Wall -Wextra -Werror -fsanitize=address,undefined -fno-omit-frame-pointer \
    -fopenmp -Isrc src/test_compactile.cpp -o test_compactile
./test_compactile
```

### Building, Querying, and Locating

```bash
# Quick runnable check on the bundled example (0-based coordinates; palindromes emitted on both strands)
./build/compactile_bench build --fa examples/mini.fa --out /tmp/mini.ct -k 31 -r 23 --threads 2
./build/compactile_bench locate --idx /tmp/mini.ct --pats examples/mini.pats

# Build from plain FASTA, gzipped .fa.gz (streamed via gzip -dc), or stdin (--fa -)
./build/compactile_bench build --fa input.fa.gz --out index.ct -k 31 -r 23 --threads 8

# Benchmark Count, Absent, and Unsorted/Sorted Locate on 31-mer query files
./build/compactile_bench query --idx index.ct --pos pos_31mers.txt --abs abs_31mers.txt --loc loc_31mers.txt

# Benchmark exact short-pattern queries (21 <= l <= 29, input file must hold >=31-mer strings)
./build/compactile_bench short-l --idx index.ct --pos pos_31mers.txt --abs abs_31mers.txt

# Run seed-and-vote read placement (same digest semantics as read_place_mover; --band-shift 6 for HiFi indels)
./build/read_place_ct index.ct reads.fa 5 2000 3
./build/read_place_ct index.ct hifi_reads.fa 25 2000 3 --band-shift 6

# Fixed-order Layer-3 landmark vs. optimal Golomb-Rice / Elias-Fano ablation on any built .ct index
./build/l3_landmark_ablate index.ct
```

### Optional Comparator Harnesses & Pinned Versions

Pinned upstream comparator versions and exact replay commands (see also `data/move_replay_pins.json` and `scripts/build_fair_pf2.sh`):

- **`Move-r` (`locate-move` / `locate-rlzsa`):** pinned in `data/move_replay_pins.json` (commit `a5b5246f` for `Move-r` and submodules; built in PFP mode, 8 threads; queried via `bench_mover_pfp` / `bench_mover_pfp_rlzsa` and `read_place_mover`).
- **`VLBT` (`sr-index`, $s=4, 16$, block size 4,096):** commit `5aa963f7f55c7df77e0da9b38f4db239d40904f8` + **`Big-BWT`** commit `5b00650517c2bf1deef81c010985720f2f95ab03` (`bench_vlbt prep-raw` $\to$ `bigbwt -s -e` $\to$ `bench_vlbt build-from-bwt` $\to$ `bench_vlbt query`).
- **`Pufferfish2` (dense & sparsified):** built via `scripts/build_fair_pf2.sh` (`libpufferfish_fair_u64.a`) and queried via `bench_pf2` / `hla_genotype_pf2`.
- **`piscem` (`0.25.0` / `piscem-rs 0.12.1` / `sshash-lib 0.8.1`):** built with `piscem build -s <fa> -k 31 -m 19 -t 8 --dict sshash --no-ec-table -o idx` and queried via `scripts/piscem_bench.rs` (`verify|count|loc|locs`).

```bash
cmake -S . -B build \
  -DMOVE_SRC=/path/to/Move-r \
  -DVLBT_SRC=/path/to/VLBT \
  -DPF2_LIB=/path/to/libpufferfish_fair_u64.a
cmake --build build --parallel
```

## Regenerating Figures

```bash
python3 -m pip install -r requirements.txt
python3 scripts/make_figures.py
```

This writes vector PDFs and 300-DPI PNGs for Figures 3–5 into `figures/` directly from `results/master_results.json` (and compiles the native TikZ architecture/walkthrough Figures 1–2 from `figures/fig1_arch.tex` and `figures/fig2_walk.tex` when `tectonic` or `pdflatex` is available).

## Benchmark Environment

Primary chromosome, HLA, bacterial, and placement benchmarks were recorded on one bare-metal Linux workstation:
- **Workstation:** Intel Core i9-11900 (8 physical cores, AVX2/BMI2, 62 GiB RAM), CPU frequency locked at **2.50 GHz** (`performance` governor, `intel_pstate/no_turbo=1`), Linux 6.16.5, GCC 15.2.1 (`-std=c++20 -O3 -DNDEBUG -march=native -fopenmp`).
- **Large-RAM Server (`wg10` Big-BWT `VLBT`, matched `wg10` Xeon CompacTile, and `wg100`):** 22-vCPU Intel Xeon Platinum 8481C VM (172 GiB RAM, GCC 13.3); single-thread queries pinned to core 0 (`taskset -c 0`). Timing ratios are always computed strictly within the same host.
- **Memory Accounting:** Build and standalone query peak resident memory from `ru_maxrss`; workstation builds exceeding 58 GiB resident plus swap or throwing `std::bad_alloc` are recorded as OOM.
- **Baselines:** `Move-r` (PFP build, `locate-move` and `locate-rlzsa` with an L2-resident page mapper plus raw zero-translation locate), `VLBT` (`s=4` and `s=16`, built via external-memory Big-BWT at full chromosome and 10-haplotype scale), `Pufferfish2` (dense and strided), `piscem` (v0.25.0), and `minimap2` (v2.26).

## License

MIT License (see [LICENSE](LICENSE)).
