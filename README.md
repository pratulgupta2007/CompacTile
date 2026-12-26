# CompacTile

**CompacTile: Landmark-Compressed Exact Positional *k*-mer Indexing via Strand-Symmetric Local Tiling**

CompacTile (`compactile::CompacTile`) is a zero-dependency, OpenMP-parallel C++20 header-only index for exact all-occurrence positional lookup ($\mathrm{Locate}(P)$ and $\mathrm{Count}(P)$) over raw, unaligned FASTA pangenomes and allele databases. One index answers exact queries for any pattern length $\ell \ge k$ (default odd $k = 31$), and exact zero-byte shorter patterns down to $\ell \ge k - w + 1 = 19$ via centered canonical mod-minimizer pruning.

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
├── src/
│   ├── compactile.hpp               # Core C++20 CompacTile engine (zero external dependencies)
│   ├── compactile_l2.hpp            # Layer-2 skew mod-minimizer directory, PTHash, LEG, and run-cap table
│   ├── bit_io.hpp                   # Bit-level stream encoder/decoder and streaming 64-bit file checksum
│   ├── compactile_bench.cpp         # CLI: build, query, locate, short-l, varlen, vote, and ablation modes
│   ├── read_place_ct.cpp            # CompacTile seed-and-vote read placement harness (with --nogroup toggle)
│   ├── read_place_mover.cpp         # Move-r (locate-move / locate-rlzsa) seed-and-vote placement comparator
│   ├── test_compactile.cpp          # Verification suite (satellite insertion, 500 bit-flips, gzip guard, 1t==4t, short-l/varlen/multi-k oracle, 2,111 Theorem 1 checks)
│   ├── test_scale.cpp               # Large-scale 120k-edit Theorem 1 locality + 1.1 Gbp roundtrip verification
│   ├── unitig_ablate.cpp            # Isolated cDBG unitig vs. LP-SLT cut-rule control (Figure 3A, Table S5c)
│   ├── hla_genotype.cpp             # Paired-end EM diploid HLA class I genotyper (CompacTile arm; grouping switch)
│   ├── hla_genotype_pf2.cpp         # Paired-end EM diploid HLA class I genotyper (Pufferfish2 dense arm)
│   ├── dense.rs                     # Rust FFI entry point copied by scripts/build_fair_pf2.sh
│   ├── bench_pf2.cpp                # Standalone Pufferfish2 dense k<=31 query benchmark (2-bit u64 FFI)
│   ├── make_stratified_chr19.cpp    # Copy-number stratified chr19 query generator
│   ├── bench_mover_pfp.cpp          # L2-resident page-mapped + raw zero-translation Move-r harness
│   ├── bench_vlbt.cpp               # VLBT sr-index (s=4, 16) harness (in-memory libsais64 or external-memory Big-BWT)
│   └── measure.c                    # Lightweight peak-RSS wrapper
├── scripts/
│   ├── make_figures.py              # Regenerates Figures 1-4 from results/master_results.json into figures/
│   ├── ingest_verification.py       # Parses archived verification logs into results/master_results.json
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
    └── datasets.sha256              # SHA-256 digests of all benchmark FASTA cohorts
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
# Build an index from raw uncompressed FASTA (supports N-gaps, preserves native coordinates)
./build/compactile_bench build --fa input.fa --out index.ct -k 31 -r 23 --threads 8

# Print exact (query_idx, record_name, offset, strand) coordinates for any pattern length >= 19
./build/compactile_bench locate --idx index.ct --pats queries.txt

# Benchmark Count, Absent, and Unsorted/Sorted Locate on 31-mer query files
./build/compactile_bench query --idx index.ct --pos pos_31mers.txt --abs abs_31mers.txt --loc loc_31mers.txt

# Benchmark exact short-pattern queries (21 <= l <= 29, input file must hold >=31-mer strings)
./build/compactile_bench short-l --idx index.ct --pos pos_31mers.txt --abs abs_31mers.txt

# Run seed-and-vote read placement (same digest semantics as read_place_mover)
./build/read_place_ct index.ct reads.fa 5 2000 3
```

### Optional Comparator Harnesses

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

This writes vector PDFs and 300-DPI PNGs for Figures 1–4 into `figures/` directly from `results/master_results.json`.

## Benchmark Environment

All manuscript timings were recorded on one bare-metal Linux workstation:
- **CPU / RAM:** Intel Core i9-11900 (8 physical cores, AVX2/BMI2, 62 GiB RAM), CPU frequency locked at **2.50 GHz** (`performance` governor, `intel_pstate/no_turbo=1`).
- **OS / Compilers:** Linux 6.16.5, GCC 15.2.1 (`-std=c++20 -O3 -DNDEBUG -march=native -fopenmp`).
- **Memory Accounting:** Build and standalone query peak resident memory from `ru_maxrss`; builds exceeding 58 GiB resident plus swap or throwing `std::bad_alloc` are recorded as OOM.
- **Baselines:** `Move-r` (PFP build, `locate-move` and `locate-rlzsa` with an L2-resident page mapper plus raw zero-translation locate), `VLBT` (`s=4` and `s=16`, built via external-memory Big-BWT at full chromosome scale), `Pufferfish2` (dense and strided), and `piscem` (v0.25.0).

## License

MIT License (see [LICENSE](LICENSE)).
