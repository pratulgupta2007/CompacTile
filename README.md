# CompacTile

**CompacTile: Landmark-Compressed Exact Positional *k*-mer Indexing via Strand-Symmetric Local Tiling**

CompacTile (`CladeIndexV2`) is an exact all-occurrence positional *k*-mer index ($k \in [11, 31]$, per-$k$) pairing **Symmetric Local Tiling (SLT)** (CLI mode `clmt`: $s=16$, $r=23$, mean 47 bp, odd-$k$ symmetric flanks, parity-aware midpoint caps) with a **Tiered Minimizer Directory** ($\tau = 64$), alignment-free **Landmark Clade Compression** (`TLV4`: Syntenic Clustering, Dual-Strand Landmarks, LD Reordering, Split-Strand Clade Runs), and exact **Deferred Tile Voting** (Algorithm 1).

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
│   ├── verify_all.py                    # One-command clean-clone check (CMake + CTest + oracle + figures + PDFs + tables)
│   ├── verify_tables.py                 # Asserts Main Tables 1-3, Supp. Tables S1-S9, figures, PDFs & 62/62 citations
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
    ├── MANUSCRIPT.md
    ├── SUPPLEMENT.md
    ├── figures/                         # fig1_architecture.png .. fig4_pareto_and_voting.png
    └── oup/                             # Pure OUP template, refs.bib, render_source.py, CompacTile.pdf, Supplement.pdf
```

*(Note: CLI subcommands and frozen JSON receipts retain the internal rule identifier `clmt` / `CLMT_clade` for backward compatibility with all saved benchmark receipts.)*

## Quick Verification & Public Replay (< 2 minutes)

Run the one-command end-to-end verification (builds core C++20 targets with CMake, runs CTest `test_clmt` + `test_index_v2`, runs `run_oracle_audit.py`, regenerates all 4 figures, renders both LaTeX files, and runs `verify_tables.py`):

```bash
python3 scripts/verify_all.py
```

Or run individual checks directly:
```bash
# 1. Build zero-dependency core + run exhaustive unit tests (SLT, clade runs, k=11..31, voting)
cmake -S . -B build
cmake --build build -j
ctest --test-dir build --output-on-failure

# 2. Verify all tables, figures, abstract (<=250 words), pure OUP PDF compliance (<=9 pp), and citations
python3 paper/oup/render_source.py --all
python3 scripts/verify_tables.py

# 3. Reproduce IPD-IMGT/HLA v3.66 CompacTile builds (k=15 and k=31) and exactness audit from public download
python3 scripts/reproduce_hla_public.py
```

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
cmake --build build -j
```

## Regenerating Figures and Rebuilding Pure-OUP PDFs

```bash
python3 scripts/make_all_figures.py
python3 paper/oup/render_source.py --all
(cd paper/oup && tectonic CompacTile.tex && tectonic Supplement.tex)
```

## License

MIT License (see `LICENSE`).
