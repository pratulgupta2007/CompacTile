# Supplementary Information for CompacTile

## S1. Complete proofs, `TLV4` format specification, and comparator configurations

### S1.1 Complete proofs of analytical results

**Proof of Proposition 1 (Regular phase multiplication).** Let a conserved tract $X$ of length $L \ge w_{\text{grid}} + k - 1$ occur in forward orientation across records at starting offsets $\{a_1, \dots, a_N\}$. Under fixed-stride tiling of width $w_{\text{grid}}$ with right context $k-1$, record $i$ places cuts at positions $j \equiv 0 \pmod{w_{\text{grid}}}$, inducing interior cut starts relative to $X$ at $p \in [0, L - w_{\text{grid}} - k + 1]$ satisfying $p \equiv -a_i \pmod{w_{\text{grid}}}$. Let $R = \{(-a_i) \bmod w_{\text{grid}} : 1 \le i \le N\} \subseteq \{0, \dots, w_{\text{grid}}-1\}$ have cardinality $m = |R| \le w_{\text{grid}}$. Distinct residue classes partition $[0, L - w_{\text{grid}} - k + 1]$ into disjoint arithmetic progressions of spacing $w_{\text{grid}}$, so the total number of valid interior relative starts across $R$ is $\sum_{c \in R}(\lfloor(L - w_{\text{grid}} - k + 1 - c)/w_{\text{grid}}\rfloor + 1)$ (note that when $c > L - w_{\text{grid}} - k + 1$, the floor equals $-1$ so $(-1)+1=0$ automatically). By Hermite's identity, summing over all $m = w_{\text{grid}}$ classes gives $L - w_{\text{grid}} - k + 2$, so for $L \gg w_{\text{grid}}$ the union size approaches $m(L - w_{\text{grid}} - k + 2)/w_{\text{grid}}$. When distinct relative starts yield distinct $(w_{\text{grid}}+k-1)$-mers, every valid start produces a distinct interior tile, whereas whole-stride shifts ($m=1$) add zero additional interior tiles. Up to two boundary tiles per record owning a $k$-mer inside $X$ are counted separately. $\square$

**Proof of Theorem 1 (SLT exactness, strand invariance, and inherited locality).** Fix `{A,C,G,T}`, odd $k = 2h + 1 \ge 1$, even $2 \le s = 2q \le 16$, radius $r \ge 1$ with $2r + s \ge k + 1$, and cap $M \ge 2$. For any sequence $S$ of length $L \ge k$, SLT defines cuts $h = c_0 < c_1 < \dots < c_m = L - h$ at inter-base gaps $g = c + q \in (h, L - h)$ for every interior window $c \in [r, L - s - r]$ whose canonical hash $H(c) = \mathrm{mix}(\min(S[c..c+s), \overline{S[c..c+s)}))$ is strictly less than $H(j)$ for all $j \in [c-r, c+r] \setminus \{c\}$, followed by recursive parity-aware midpoint bisection of any span exceeding $M$.

*(i) Exact 1-to-1 $k$-mer ownership.* Every $k$-mer $S[p..p+k)$ ($0 \le p \le L - k$) has center $p + h \in [h, L - h)$. Consecutive cuts $[c_i, c_{i+1})$ partition $[h, L - h)$ disjointly, assigning every $k$-mer to a unique tile $i$ with local offset $x = (p+h) - c_i \in [0, v_i)$, where $v_i = c_{i+1} - c_i$. The flanked tile $T_i = S[c_i - h .. c_{i+1} + h)$ has length $v_i + k - 1$ (zero extra bases over right-only context) and contains all bases of its owned $k$-mers. Storing canonical $\tilde{T}_i = \min(T_i, \overline{T}_i)$ with split forward (`is_rc = 0`) and reverse-complement (`is_rc = 1`) origin slices recording `(run_id, ext_start)` (`ext_start` $= c_i - h$, `is_rc` $= \mathbb{I}[\overline{T}_i < T_i]$) maps $x$ bijectively to `off + x` when `is_rc = 0` and to `off + (v_i - 1 - x)` on strand $s_q \oplus 1$ when `is_rc = 1`.

*(ii) Strict whole-record reverse-complement invariance.* Under $S \mapsto \overline{S}$, each even-length $s$-mer $S[c..c+s)$ centered at gap $g = c + s/2$ maps bijectively to $\overline{S}[L - c - s .. L - c)$ centered at $L - g$, preserving $\{w_c, \overline{w_c}\}$ and $H_{\overline{S}}(L - s - c) = H_S(c)$. Full neighborhoods $[c-r, c+r]$ map bijectively to $[L-s-c-r, L-s-c+r]$, so strict minima and sentinels $h, L-h$ map via $g \mapsto L - g$. For any capped span $[a, b)$ of length $d = b - a > M$, its reverse-complement image is $[L-b, L-a)$ of length $d$. If $d$ is even, midpoint $a + d/2$ maps to $L - (a+d/2)$. If $d$ is odd, $U = S[a..b)$ has odd length over `{A,C,G,T}` and cannot equal $\overline{U}$ (its middle base differs from its complement), so choosing $a + \lfloor d/2 \rfloor$ when $U < \overline{U}$ and $a + \lceil d/2 \rceil$ otherwise maps $m \mapsto L - m$ identically on both strands. Hence $\overline{S}$ yields the exact same multiset of canonical tiles $\tilde{T}_i$, flipping `is_rc` on every non-palindromic tile and keeping `is_rc = 0` on palindromic tiles.

*(iii) Inherited spacing and locality [34, 36, 37, 59].* Outside capped spans $>M$, two strict syncmer cuts must satisfy $c_2 - c_1 \ge r + 1$ (otherwise each lies in the other's strict-minimum window). Under i.i.d. continuous hashes in the uncapped limit, expected tile width is $2r + 1 = 47$ bp at $r=23$. A point edit alters at most $s$ hashes, perturbing at most $2r + s = 62$ candidate gaps (vs. $2w_s + s - 2 = 202$ for deduplicated RC closed syncmers at window $w_s=94, s=16$). An internal inversion of $[p, q)$ mirrors all interior cuts in $[p + r + s/2, q - r - s/2]$ via $g \mapsto p + q - g$ and perturbs at most $2r + s - 1$ gaps at each breakpoint when no span exceeds $M$. Inside capped spans $>M$, recursive midpoint bisection is not edit-local (unlike Chonkers [50], which caps spans edit-locally without native RC invariance; synchronizing sets [35] leave periodic runs uncut). $\square$

**Proof of Proposition 2 (Private-SNP branching vs. local tiles).** Let $N \ge 2$ haplotypes share an acyclic backbone of length $L \ge k$ with $B \le N$ private SNPs in distinct haplotypes spaced by $\ge k + 1$ bp and with $\ge k$ bases before and after each SNP, with mutant $k$-mers and $(k-1)$-mers disjoint from the backbone and each other. Each SNP creates a 2-path bubble in the directed edge-centric cDBG (reference arm multiplicity $N-1$, mutant arm $1$), yielding $B+1$ shared unitigs and $2B$ bubble arms: $3B+1$ unitigs and $N(B+1) + B(N-1) + B = N(2B+1)$ occurrences. Under any local tiling whose interior tiles have owned width $v_i \ge \ell_{\min}$ (holding for SLT with $\ell_{\min} = r + 1$ whenever $M \ge 2r + 1$, since recursive bisection of any span $>M$ produces widths $\ge \lfloor(M+1)/2\rfloor \ge r+1$), for $L = k$ there is $1$ tile per haplotype ($N$ origins, matching $N(\lfloor -1/\ell_{\min}\rfloor + 2) = N$), while for $L \ge k + 1$ each haplotype has at most $\lfloor(L - k - 1)/\ell_{\min}\rfloor$ interior tiles plus at most 2 boundary tiles (which may have width $< r+1$ when $s < k + 1$, e.g., $k=31, s=16$), totaling at most $N(\lfloor(L - k - 1)/\ell_{\min}\rfloor + 2)$ origins. $\square$

**Proof of Corollary 1 (Exact pigeonhole candidate filtering).** Within a single indexed `{A,C,G,T}` run, a colinear read diagonal $D$ of $W = L_r - k + 1 \ge 3$ seed centers spanning consecutive tiles of minimum interior width $v_{\min}$ (holding for SLT with $v_{\min}=r+1=24$ whenever $M \ge 2r+1$) intersects at most one partial prefix tile ($\ge 1$ center), $q$ full interior tiles ($\ge q v_{\min}$ centers), and one partial suffix tile ($\ge 1$ center), so $W \ge 2 + q v_{\min}$ and $C_{\max} = \lfloor(W-2)/v_{\min}\rfloor + 2$ ($C_{\max}=1$ if $W=1$; $C_{\max}=2$ if $W=2$). By the pigeonhole principle, any diagonal with total weight $\ge \theta$ contains at least one tile group with $m_g \ge \lceil \theta / C_{\max} \rceil$. Dropping groups below $\lceil \theta / C_{\max} \rceil$ before coordinate projection guarantees zero false negatives for **candidate diagonal discovery** whenever $v_{\min} > 1$, $W \ge 3$, and $\theta > C_{\max}$ (exact weights of surviving candidates are recomputed downstream if needed), whereas $v_{\min}=1$ (cDBG unitigs and closed syncmers) gives $C_{\max}=W$ and zero safe pruning. $\square$

### S1.2 `TLV4` binary layout, hardware provenance, and comparator configurations

**Non-`{A,C,G,T}` preprocessing (`scripts/normalize_fasta.py`) and `TLV4` serialization layout (`src/clade_origins.hpp`, `src/index_v2.hpp`; internal CLI rule `clmt` implements SLT).** Input FASTAs containing IUPAC ambiguity codes or `N` runs are split into maximal `{A,C,G,T}` runs of length $\ge k$, emitting a clean FASTA alongside a reversible JSON coordinate map (`(run_id, run_offset) -> (record_id, orig_offset)`) so all reported coordinates translate losslessly back to raw sequence space. Stage-level implementation thresholds used uniformly across all builds: (1) Stage-1 Syntenic Clustering (orientation-coherent) sorts records by maximum tile position, collects single-copy tiles present in $\ge 4$ records (subsampling 1 in 8 when $T > 32{,}768$), requires $\ge 3$ seed tiles per record, and merges into a cluster when same-strand containment reaches $\ge \max(2, |S_{\text{seed}}|/10)$ with $\le 20\%$ opposite-strand tiles (`diff_ori * 4 <= same_ori`); (2) Stage-2 Dual-Strand Landmarks orders single-copy candidate tiles by mean dominant-strand intra-record position, bins them greedily into $W_{\text{anc}} = 4{,}096$ bp spatial windows, and runs two-round greedy set cover per bin to select a primary landmark ($\ge 20\%$ coverage) and optional secondary landmark ($\ge 5\%$ uncovered from $\ge 5\%$ candidates); (3) Stage-3 LD Reordering groups landmark entries by strand (`rc=0`, then `1`) and orders haplotypes using 64-bit polymorphic-tile signatures plus next-landmark span via $O(K^2)$ greedy nearest-neighbor ($\mathrm{popcount}(\mathrm{sig}_i \oplus \mathrm{sig}_j) + 12\cdot\mathbb{I}[\Delta\mathrm{span}]$) for $K \le 2{,}048$ and `(rc, span, sig)` sorting above; (4) Stage-4 Split-Strand Clade Runs tests slices with $>3$ origins against up to 10 nearby landmarks (5 per strand) in the modal cluster, picks the minimum-bit anchor $a^*$ (or flat `mode=0`), and Elias-gamma encodes `(rank_gap, len - 1, delta)` around modal `base_off` with sign `(anc_rc == tile_rc) ? +1 : -1`. A `.tlv4` file stores: (i) header (`magic = 0x544C5634`, `seed_length`, `window`, `rule`, `light_pos_bits`, `N`, `M`, `T`, plus 3 bit-width fields `pos_bits`, `hap_bits`, `anc_bits`); (ii) SLT bit-packed valid widths (`valid_starts`, from which `bases_begin` is reconstructed via prefix sum on load) and flat 2-bit canonical tile DNA (`dna`); (iii) Tiered Minimizer Directory comprising heavy anchor IDs (`heavy`), bit-packed exact heavy CSR arrays (`group_keys`, per-key counts reconstructing `group_starts`, and `group_addresses`), and light prefix-bucketed sorted suffix arrays ($\tau=64$: per-bucket counts reconstructing `offsets`, `lows`, and `addresses`, with up to 6 flanking bases = 12 DNA bits + 4 count bits around each $(k-3)$-mer packed into unused load-time 64-bit slot bits at $w=4$ at zero disk cost on both `IndexV2` and `CladeIndexV2`; packed vs. decoded reader modes keep directory addresses bit-packed or unpacked to 64-bit words on load); and (iv) Landmark Clade Compression tables comprising sparse bit-packed CSR landmark arrays (per-anchor counts reconstructing `anc_starts`, plus parallel `hap_bits` and `pos_bits + 1` arrays for `anc_tab` loaded unpacked at 8 B/entry in per-anchor monotonic-strand LD order), bit-packed per-tile exact occurrence counts `tile_occ_cnt[t]`, and per-`(tile, is_rc)` split-slice Elias-gamma bitstreams (`bit_off`, `stream`) encoding either `mode=0` flat bit-packed origins or `mode=1` single-anchor `(a*, base_off, runs, fb)` blocks.

**Hardware, compiler, and clock-lock provenance.** All benchmarks ran on an idle bare-metal workstation: Intel Core i9-11900 (8 physical cores, 2.50 GHz base, Rocket Lake AVX2/BMI2), 62.52 GiB RAM, NVMe SSD, Linux 6.16.5, GCC 15.2.1 (`-O3 -DNDEBUG -std=c++20 -march=native`), and `rustc 1.100.1` (`-C target-cpu=native`), pinned via `taskset -c 0` for single-core runs (multi-core runs pinned to physical cores `0..nt-1` using a persistent `std::barrier` thread pool with pre-allocated thread-local buffers). For the unified fair verification suite (`results/final_fair_2500mhz_suite.json`, backing Main Tables 2–3 and Supplementary Tables S3, S4B, S6, S7, and S7C), all 8 CPU cores were hardware-locked to the `performance` governor at **2.50 GHz** with `intel_pstate/no_turbo = 1` (eliminating turbo/thermal drift; per-task frequencies logged in the JSON receipt). Peak query and build RAM were read directly from Linux kernel `/proc/self/status` `VmHWM` inside each benchmark binary on standalone single-purpose processes (eliminating parent `fork()` `ru_maxrss` inheritance and ensuring apples-to-apples 50k-query-only RSS across all engines). Earlier exploratory sweeps (`PF2_dense` builds on MHC/HLA, `chr19` oracle, Table S2B internal ablations, and `T1K` 11-mer provider swap) ran under Linux `powersave` scaling and are marked with † where reused.

**Comparator configurations and harness provenance (`results/comparator_versions.json`).**

1. **Pufferfish2 (`f0bcba7f`) [4, 14, 23]:** Compiled natively on Rocket Lake with `RUSTFLAGS="-C target-cpu=native"`, exposing native 2-bit `u64` FFI (`dense_count_u64_k`, `dense_buffer_u64_k`, `dense_unitig_query_u64_k` with live `out_occ` cap check, zero-callback `dense_project_votes_k` writing into a reusable `FastRawBuf<WeightedVote>`, and uninitialized-buffer `MaybeUninit` 512-entry `dense_project_votes_stream_k` directly from 2-bit rolling `u64` read codes), plus an upstream `WMWalkCache` off-by-one fix (`wm_sparse_projected_hits.rs`). Both `CompacTile` and `PF2` perform live in-loop occurrence-cap checks with zero precomputed cap oracle and zero ASCII parsing. Sparse `strided-bv` ($s=4$) is evaluated in Table S4B (HLA) and on `MHC N=50` (219.30 MiB, 30.62 s Locate); `strided-bv-pop` was not evaluated.
2. **`piscem 0.25.0` [42]:** Built single-threaded at locked 2.50 GHz with `--dict sshash --no-ec-table -t 1` (`-k 15 -m 11` and `-k 31 -m 19`, with $k=31$ matching `CompacTile` $w=13$). Reported disk sizes sum all emitted SSHash and contig-table files (`idx.ssi`, `idx.ssi.mphf`, `idx.ctab`, `idx.refinfo`, JSON headers). Because `piscem` does not expose standalone exact all-occurrence `Locate` or deferred voting commands, it is reported for build time, build RSS, and disk footprint only.
3. **`Move-r` (`locate-move`, `locate-rlzsa`) [9, 10]:** Built single-threaded at locked 2.50 GHz using default in-memory `libsais` construction (low-memory prefix-free parsing construction exists [20]). Because `chr21` (3.442 Gbp) and `MHC N=460` (2.244 Gbp) exceed signed 32-bit `libsais`'s $2^{31}-1$ (2.147 Gbp) ceiling, `Move-r` indexed **forward-only** text across panels (avoiding 2× text inflation at the cost of two backward searches per canonical `Count`/`Absent` query) and queried both $q$ and $\overline{q}$ using an in-place reusable reverse-complement buffer (eliminating absent-query string bloat). All 6 panels verified exact 64-bit coordinate hit digests (`hit_digest_verified_all`).
4. **`VLBT` `sr-index` (valid areas, `vlbt_sri_va<4096, 4096>`) [49]:** Compiled natively (`-O3 -DNDEBUG -std=c++20 -march=native -msse4.2 -mbmi2`) and built single-threaded at locked 2.50 GHz from in-memory `liblibsais.a` suffix arrays at subsampling factors `s=4` (default) and `s=16` (compact) across HLA, `MHC N=460`, and `chr21` (forward-only text, querying both $q$ and $\overline{q}$). In `src/bench_vlbt.cpp`, safe range-empty guards (`if (l > r)`) avoid an upstream missing-return path on absent queries (`vlbt_sr_index.h:47`), and all 6 Locate panels matched 64-bit hit digests and exact absent counts identically with CompacTile, `Move-r`, and `Pufferfish2`. On the heaviest multi-second panels (`HLA k=15`, `MHC k=15`, and `HLA k=31` `s=16`), `VLBT` ran `reps=1` after warmup at locked 2.50 GHz (`reps=3` on `HLA_k15_NA11995`, `HLA k=31` `s=4`, `MHC k=31`, and `chr21`), and `s=16` tracked `s=4` within 4.9% across all operations.
5. **Capped-voting protocol and compression orientation sensitivity:** All main voting results (Tables 3 and S7) evaluate seed occurrence caps live inside the timed loop (`1` lookup per seed, zero oracle). Orientation sensitivity audits (`results/layer3_orientation_audit.json`) confirmed that `CompacTile-flat` (SLT tiles and flat directory on HLA under 0%, 50%, and 100% flips) preserves exact tile counts (45,734 tiles; 18,804,741 B flat size when both orientations carry `rc_flag=1`), whereas landmark clade compression exhibits +5.1–9.6% size variance on HLA (8.628 MiB orig, 9.145 MiB all-flipped [+6.0%], and 9.065–9.457 MiB across three random 50%-flip seeds prior to audited modal-cluster refinement) and +8.1% on `chr19` under random 50% flips (0.967 to 1.045 MiB, splitting each locus into two orientation-coherent clusters while staying 1.44× smaller than `Move-r` at 1.51 MiB).

## S2. Tiling sweeps, synthetic controls, and clade-compression ablations

**Table S1. SLT radius sensitivity ($r \in \{11, 15, 23, 31, 47\}$, $s=16$) and tiling-rule comparison on IPD-IMGT/HLA v3.66 (139.2 Mbp; `CompacTile-flat` codec).**

| Tiling Rule / Radius | $\mathbb{E}[\ell]$ (bp) | Distinct tiles | Heavy anc. | Deployed (MiB) | Build (s) | Locate (s) | Vote `step=1` (s) | $\rho$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| SLT $r=11$ | 23 | 57,708 | 584 | 26.79 | 2.85 | 0.932 | 1.752 | 11.39× |
| SLT $r=15$ | 31 | 51,689 | 978 | 21.85 | 2.80 | 0.931 | 1.648 | 13.59× |
| **SLT $r=23$ (default)** | **47** | **45,734** | **1,717** | **18.09** | **2.48** | **0.952** | **1.638** | **16.95×** |
| SLT $r=31$ | 63 | 42,978 | 2,540 | 17.36 | 2.45 | 0.956 | 1.743 | 19.31× |
| SLT $r=47$ | 95 | 40,395 | 4,461 | 19.66 | 2.54 | 0.973 | 2.167 | 22.70× |
| Forward CDC ($\min 32$) | 47 | 54,983 | 2,286 | 19.34 | 1.71 | 0.926 | 1.707 | 16.44× |
| RC Closed Syncmer ($w_s=94$) | 62.8 | 43,408 | 3,422 | 19.50 | 3.86 | — | — | — |

**Table S1B. Matched-length orientation and internal-inversion controls on HLA v3.66 and ten `chr19` loci (raw flat `.idx` sizes excluding shared 0.24 / 0.01 MiB metadata).** SLT beats matched forward CDC in all 24 comparisons, with 0 B / 0 tile bloat under whole-record flips (`flip5`, `flip50`) and breakpoint-local overhead under 30% internal inversions (`inv30_half`).

| Panel / Treatment | SLT $r=15$ (MiB / tiles) | CDC $\min 16$ (MiB / tiles) | **SLT $r=23$ (MiB / tiles)** | CDC $\min 32$ (MiB / tiles) | SLT $r=31$ (MiB / tiles) | CDC $\min 48$ (MiB / tiles) |
|---|---:|---:|---:|---:|---:|---:|
| HLA `orig` | **21.61** / 51,689 | 22.83 / 61,534 | **17.84** / 45,734 | 19.09 / 54,983 | **17.12** / 42,978 | 18.48 / 51,669 |
| HLA `flip5` | **21.61** / 51,689 | 24.22 / 79,133 | **17.84** / 45,734 | 20.53 / 68,345 | **17.12** / 42,978 | 19.94 / 63,022 |
| HLA `flip50` | **21.61** / 51,689 | 24.93 / 87,327 | **17.84** / 45,734 | 21.30 / 75,427 | **17.12** / 42,978 | 21.01 / 69,683 |
| HLA `inv30_half` | **22.58** / 60,759 | 24.79 / 80,917 | **19.21** / 54,095 | 21.57 / 71,656 | **18.97** / 51,114 | 21.49 / 67,095 |
| `chr19` `orig` | **2.94** / 8,527 | 2.97 / 9,616 | **2.24** / 6,482 | 2.25 / 7,506 | **1.92** / 5,415 | 1.98 / 6,602 |
| `chr19` `flip5` | **2.94** / 8,527 | 3.46 / 16,159 | **2.24** / 6,482 | 2.73 / 12,170 | **1.92** / 5,415 | 2.47 / 10,399 |
| `chr19` `flip50` | **2.94** / 8,527 | 3.55 / 17,326 | **2.24** / 6,482 | 2.86 / 13,295 | **1.92** / 5,415 | 2.62 / 11,439 |
| `chr19` `inv30_half` | **3.00** / 9,319 | 3.23 / 12,970 | **2.32** / 7,174 | 2.53 / 10,152 | **2.02** / 6,075 | 2.30 / 8,956 |

**Table S2. Fixed-$L$ ($3{,}000$ bp, $N=200$) private-SNP branching, 48-phase shift, and 50% inversion sweep.** Dense Pufferfish2 matches Proposition 2's $N(2B+1)$ occurrences exactly (200 to 64,200) and crosses above `CompacTile-flat` in occurrence count between $B=32$ and $B=64$ (while staying larger in bytes throughout due to dictionary overhead). SLT is bit-for-bit identical under 50% inversion at every $B$.

| Treatment | $B$ | PF2 unitigs | PF2 occs ($N(2B+1)$) | PF2 dense (KiB) | `FixedGrid` (KiB) | CDC tiles / KiB | **SLT tiles / KiB** |
|---|---:|---:|---:|---:|---:|---:|---:|
| Aligned | 0 | 1 | 200 (200) | 164.0 | 30.2 | 59 / 36.7 | **64 / 40.8** |
| Aligned | 16 | 49 | 6,600 (6,600) | 214.9 | 32.3 | 91 / 40.6 | **87 / 43.4** |
| Aligned | 32 | 97 | 13,000 (13,000) | 266.2 | 34.4 | 121 / 43.8 | **109 / 45.7** |
| Aligned | 64 | 193 | 25,800 (25,800) | 368.1 | 38.8 | 182 / 50.7 | **163 / 51.5** |
| Aligned | 160 | 481 | 64,200 (64,200) | 674.6 | 51.5 | 371 / 72.7 | **313 / 67.4** |
| 48-phase shifted | 0 | 591 | 1,897 | 208.5 | 388.8 | 615 / 115.8 | **491 / 114.8** |
| 48-phase shifted | 64 | 777 | 27,477 | 412.7 | 397.3 | 746 / 132.4 | **591 / 126.1** |
| 48-phase shifted | 160 | 1,074 | 65,895 | 719.2 | 409.4 | 924 / 153.5 | **750 / 142.2** |
| 48-phase + 50% inv. | 0 | 591 | 1,897 | 208.5 | 379.2 | 675 (+60) / 116.3 | **491 (+0) / 114.8** |
| 48-phase + 50% inv. | 64 | 777 | 27,477 | 412.7 | 389.5 | 796 (+50) / 129.0 | **591 (+0) / 126.1** |
| 48-phase + 50% inv. | 160 | 1,074 | 65,895 | 719.2 | 395.4 | 994 (+70) / 151.4 | **750 (+0) / 142.2** |

**Table S2B. Landmark clade compression internal ablations on 5 Mbp MHC ($N=460, k=15, w=4$, dual-strand anchor evaluation build) and minimizer window sensitivity ($w=8$ vs. $w=13$ at $k=31$; all timings in this ablation table are from the earlier unlocked `powersave` sweep†).** $W_{\text{anc}}=4{,}096$ sits at the global disk minimum (44.63 MiB vs. 44.99 MiB before dual-strand anchor evaluation), and LD reordering (`ld=1`) reduces total disk size by **16.2%** (53.26 to 44.63 MiB) while speeding unsorted Locate 2.70× (0.955 vs. 2.575 s). Widening the $k=31$ minimizer window from $w=8$ to $w=13$ ($m=19$) cuts disk by 23.5% on both `chr21` (232.08 to 177.61 MiB) and `MHC N=460` (52.29 to 39.99 MiB) with unchanged or faster query latency.

| Ablation Setting | $M_{\text{anc}}$ | Disk (MiB) | Bits/bp | Build (s) | Loc-S (s) | Loc-U (s) | Count (ns) |
|---|---:|---:|---:|---:|---:|---:|---:|
| MHC $N=460, W_{\text{anc}}=1{,}024$ (`ld=1`) | 4,901 | 50.67 | 0.189 | 75.1 | 8.144 | 0.998 | 492 |
| MHC $N=460, W_{\text{anc}}=2{,}048$ (`ld=1`) | 2,465 | 46.43 | 0.174 | 75.9 | 8.108 | **0.929** | 483 |
| **MHC $N=460, W_{\text{anc}}=4{,}096$ (`ld=1`, default)** | **1,231** | **44.63** | **0.167** | 77.0 | 8.159 | 0.955 | 484 |
| MHC $N=460, W_{\text{anc}}=8{,}192$ (`ld=1`) | 613 | 44.67 | 0.167 | 78.4 | 8.283 | 1.104 | 483 |
| MHC $N=460, W_{\text{anc}}=16{,}384$ (`ld=1`) | 307 | 46.64 | 0.174 | 80.3 | 8.688 | 1.478 | 486 |
| MHC $N=460, W_{\text{anc}}=4{,}096$ (`ld=0`, input order) | 1,231 | 53.26 | 0.199 | **68.9** | 9.503 | 2.575 | 485 |
| `chr21` $N=100, k=31, w=8$ vs. $w=13$ | 8,382 | 232.08 / **177.61** | 0.566 / **0.433** | 130.9 / 131.1 | 0.383 / 0.384 | — / 0.143 | — / 649 |
| MHC $N=460, k=31, w=8$ vs. $w=13$ | 1,236 | 52.29 / **39.99** | 0.196 / **0.150** | 71.6 / 80.1 | 0.697 / 0.693 | 0.092 / **0.091** | 474 / **461** |

## S3. Real inversions, scaling series, $2\times 2$ isolation, multi-core, and voting details

**Table S3. Unprojected HPRC v2.1 [66] locus-scale human inversion regions (1.3–4.6 Mbp/haplotype) rebuilt with the audited `clade_origins.hpp` binary at hardware-locked 2.50 GHz (including held-out `chr15q13.3` untouched during development; `Move-r` builds on `chr17q21.31` and `chr8p23.1` carried from prior `powersave` sweep†).** Orientation-coherent Stage-1 syntenic clustering separates opposite-orientation structural alleles into two clusters on all three loci while retaining SLT’s strand-symmetric tiles (cutting native CDC's tile count 31.4–46.3%). Without orientation-coherent clustering, both alleles merged into one cluster (18.07 / 16.97 MiB on `chr17q21.31`; 116.39 / 112.19 MiB on `chr8p23.1`), and single-strand landmarks gave 24.72 and 121.1 MiB. All three audited `TLV4` indexes passed exact Locate verification against flat `IndexV2` (5,000 queries each at $k=31$: 3,255,951 hits on `chr17q21.31`, 4,162,237 on `chr15q13.3`, and 3,420,233 on `chr8p23.1`, matching prior full-panel checks against `CompacTile-flat` on `chr17q21.31` [13.17M hits] and `chr8p23.1` [12.85M hits] and against `Move-r` on `chr15q13.3` [176.2M/$k=15$ & 36.2M/$k=31$]; on held-out `chr15q13.3`, `CompacTile` ran 2.65–2.69× faster sorted and 9.20–9.28× faster unsorted Locate than `Move-r` at locked 2.50 GHz). `CompacTile (CDC)` is evaluated on both native contig orientations and majority orientation (flipping 42, 218, and 53 minor-strand haplotypes).

| Locus (Haps, Size, Inv.) / Index | $k$ | Clusters | $M_{\text{anc}}$ | Tiles | Disk (MiB) | Build s / GiB ($k=15$ ; $k=31$) |
|---|---:|---:|---:|---:|---:|---:|
| **`chr17q21.31` (`MAPT`)** (459 haps, 600.5 Mbp, 42 × 0.9 Mb inv.) | | | | | | |
| **`CompacTile` (native)** | 15 / 31 | 2 / 2 | 553 / 555 | 54,025 / 58,018 | **16.95 / 15.68** | 34.0 / 0.84 ; 35.5 / 0.82 |
| `CompacTile (CDC)` (native) | 15 / 31 | 1 / 1 | 475 / 476 | 78,804 / 85,004 | 20.91 / 19.13 | 14.0 / 0.87 ; 14.1 / 0.83 |
| `CompacTile (CDC)` (maj-orient) | 15 / 31 | 1 / 1 | 401 / 403 | 91,137 / 98,361 | 24.11 / 22.14 | 14.9 / 0.87 ; 14.8 / 0.83 |
| `CompacTile-flat` ($w=4/8$) | 15 / 31 | — | — | 54,025 / 58,018 | 53.13 / 54.46 | 14.4† / — ; 15.3† / — |
| `Move-r` (`locate-move`) | full | — | — | — | 23.25 | 29.2† / — |
| **`chr8p23.1`** (459 haps, 2.09 Gbp, 227 × 4.5 Mb inv.) | | | | | | |
| **`CompacTile` (native)** | 15 / 31 | 2 / 2 | 2,441 / 2,458 | 249,676 / 273,861 | **67.28 / 63.12** | 124.6 / 2.90 ; 130.2 / 2.85 |
| `CompacTile (CDC)` (native) | 15 / 31 | 2 / 2 | 2,215 / 2,225 | 460,781 / 510,419 | 90.77 / 81.59 | 59.0 / 3.11 ; 59.3 / 3.01 |
| `CompacTile (CDC)` (maj-orient) | 15 / 31 | 1 / 1 | 1,190 / 1,198 | 325,877 / 366,312 | 78.54 / 72.87 | 60.3 / 3.05 ; 61.1 / 2.94 |
| `CompacTile-flat` ($w=4/8$) | 15 / 31 | — | — | 249,676 / 273,861 | 204.44 / 212.99 | 56.1† / — ; 60.2† / — |
| `Move-r` (`locate-move`) | full | — | — | — | 117.63 | 107.0† / 13.80 |
| **`chr15q13.3` (HELD-OUT)** (461 haps, 985.6 Mbp, 53 maj-flipped / 55 internal inv.) | | | | | | |
| **`CompacTile` (native)** | 15 / 31 | 2 / 2 | 814 / 816 | 90,543 / 98,347 | **27.11 / 24.50** | 56.5 / 1.38 ; 59.1 / 1.34 |
| `CompacTile (CDC)` (native) | 15 / 31 | 2 / 2 | 1,087 / 1,088 | 160,378 / 175,810 | 32.40 / 28.67 | 26.3 / 1.46 ; 26.5 / 1.41 |
| `CompacTile (CDC)` (maj-orient) | 15 / 31 | 1 / 1 | 626 / 627 | 152,580 / 166,812 | 31.33 / 28.25 | 26.4 / 1.44 ; 26.7 / 1.36 |
| `CompacTile-flat` ($w=4/13$) | 15 / 31 | — | — | 90,543 / 98,347 | 89.97 / 88.05 | 45.0 / — ; 47.4 / — |
| `Move-r` (`locate-move`) | full | — | — | — | 44.28 | 71.0 / 5.58 |

**Table S3B. Per-locus HPRC v2.1 `chr19` MSA oracle (48 bp stride; columns 3–5 show deployed bytes including `.ids`, while columns 6–7 show index-only `CompacTile` sizes without `.ids` [total `.ids` = 0.015 MiB]).** (Two of the 12 loci in `data/selection.json`, `chr19_3579030_3606875` and `chr19_53879190_53907652`, were excluded prior to benchmarking because they lacked complete MAF/donor read panels across the 10-locus suite.)

| Locus (`chr19` start) | Recs | `FixedGrid` (KiB) | `OracleGrid` (KiB) | `CompacTile-flat` (KiB) | `CompacTile` $k=15$ (KiB) | `CompacTile` $k=31$ (KiB) |
|---|---:|---:|---:|---:|---:|---:|
| `571180` | 153 | 619.4 | 176.9 | 178.2 | 88.2 | 74.0 |
| `7636881` | 155 | 467.2 | 144.7 | 158.5 | 69.2 | 60.4 |
| `16478831` | 155 | 747.2 | 223.5 | 234.8 | 101.0 | 81.7 |
| `35648323` | 155 | 838.2 | 200.9 | 223.0 | 92.6 | 77.1 |
| `39238867` | 155 | 516.6 | 172.2 | 186.7 | 76.9 | 63.8 |
| `43504943` | 155 | 1,320.2 | 304.0 | 318.8 | 128.9 | 107.6 |
| `48746700` | 155 | 560.5 | 139.8 | 147.5 | 63.6 | 55.0 |
| `49952015` | 155 | 1,032.5 | 340.9 | 363.5 | 149.0 | 126.9 |
| `55132698` | 155 | 1,558.3 | 249.9 | 247.7 | 112.7 | 92.8 |
| `57486736` | 155 | 731.3 | 220.8 | 245.6 | 107.8 | 89.6 |
| **Total (10 loci)** | **1,548** | **8.19 MiB** | **2.12 MiB** | **2.25 MiB** | **0.97 MiB** (6,482 tiles) | **0.81 MiB** (6,970 tiles) |

**Table S4. Complete 5 Mbp MHC scaling ($N=10..460$, 2.244 Gbp), unprojected whole-chromosome `chr21` scaling ($N=10..100$, 0.344–3.442 Gbp, $k=31, w=13$), and unsupervised 4-panel composite (`chr21 + MHC + chr8p23 + chr17q21`, 400 records, 4.515 Gbp; intermediate $N<460$/$N<100$ `Move-r` build times are from the earlier `powersave` sweep†).** At locked 2.50 GHz (Table 2), `Move-r locate-rlzsa` uses 199.4 MiB disk (266 MiB standalone 50k RAM, 16.47 s sorted Locate) at MHC $N=460$ ($k=15$) and 808.6 MiB disk (843 MiB RAM, 0.884 s sorted / 0.479 s unsorted Locate) at `chr21` $N=100$; `VLBT` `sr-index` `s=4`/`16` use 33.2 / 22.3 MiB on MHC $N=460$ (18.8 GiB build RAM) and 184.0 / 112.1 MiB on `chr21` $N=100$ (28.9 GiB build RAM).

| $N$ / Panel (Gbp) | `CompacTile` $k=15$ (MiB) | `CompacTile` $k=31$ (MiB) | `CompacTile-flat` (MiB) | `Move-r` `mv` (MiB / s / GiB) | `piscem` $k=15$ / $k=31$ (MiB) | `PF2_dense` $k=15$ (MiB) |
|---|---:|---:|---:|---:|---:|---:|
| MHC $N=10$ (0.049) | 22.50 | **18.77** | 24.67 | 44.06 / 3.4† / 0.41 | — | 109.18 |
| MHC $N=25$ (0.122) | 24.70 | **20.89** | 31.82 | 50.12 / 7.3† / 0.89 | — | 247.87 |
| MHC $N=50$ (0.244) | 26.93 | **22.99** | 42.82 | 53.84 / 14.0† / 1.69 | — | 484.85 |
| MHC $N=100$ (0.488) | 30.58 | **26.31** | 64.53 | 56.73 / 25.8† / 3.28 | 402.7 / 112.4 | 961.24 |
| MHC $N=200$ (0.976) | 35.34 | **30.66** | 106.94 | 61.28 / 50.7† / 6.47 | — | 1,939.85 |
| **MHC $N=460$ (2.244)** | **44.59** | **39.96** | 217.14 | 68.57 / 167.4 / 12.65 | 2,066.9 / 636.6 | 4,546.61 |
| `chr21` $N=10$ (0.344) | — | 112.25 | 129.69 ($k=31$) | 330.00 / 28.9† / 2.43 | — / **91.55** | — |
| `chr21` $N=25$ (0.861) | — | **133.58** | 187.54 ($k=31$) | 363.82 / 54.6† / 5.34 | — / 195.82 | — |
| `chr21` $N=50$ (1.721) | — | **151.33** | 272.19 ($k=31$) | 388.00 / 98.8† / 10.18 | — / 386.43 | — |
| **`chr21` $N=100$ (3.442)** | — | **177.62** | 438.93 ($k=31$) | 417.70 / 321.1 / 19.84 | — / 815.71 | — |
| **4-Panel Composite (4.515)** | — | **241.24** (6 clusters) | 601.40 ($k=31$) | — | — | — |

*4-panel composite under orientation-coherent Stage 1 separates all 4 panels plus both inversion alleles (`n_clusters=6`; 168.5 s build, 6.97 GiB RSS); sum of separate indexes = 177.61 (`chr21`) + 26.32 (`MHC`) + 24.18 (`chr8p23`) + 6.64 (`chr17q21`) = 234.74 MiB (+2.77% overhead). MHC panel SHA-256 (prefix): `aa55b28a11e9e6bb69bc99aedd9b8010`. Note on GRCh38 MHC projection: `fetch_hprc_mhc.py` projects `blocks.maf` onto GRCh38, retaining the longest copy per block and plus-strand orientation; raw assembly scaling and inversion validation are provided by unprojected `chr21`, `chr17q21.31`, `chr15q13.3`, and `chr8p23.1`.*

**Table S4B. Unified locked-2.50-GHz HLA v3.66 Locate comparison on the 50,838-query donor `NA11995` 15-mer set (75,836,770 verified hits + 999,047 clean absent queries, all 7 primary engines measured in the same locked-2.50-GHz session with identical 64-bit hit digest `d89edd5add1c0ade`; standalone 50k kernel `VmHWM` RAM; `PF2 strided-bv` $s=4$ row preserved from prior 6-rep `powersave` session†).**

| Method (HLA v3.66, $k=15$) | Disk (+`.ids`, MiB) | Loc-S (s) | Loc-U (s) | Standalone 50k RAM (MiB) | Absent (ns) | Count (ns) |
|---|---:|---:|---:|---:|---:|---:|
| **`CompacTile` decoded** | 8.42 (8.66) | 1.864 | 0.396 | 24.6 (19.8 pak) | 328 | 529 |
| `CompacTile-flat` decoded | 17.93 (18.17) | 1.546 | 0.173 | 55.5 (29.2 pak) | 325 | 537 |
| `Move-r` `locate-move` | 8.14 (8.38) | 6.281 | 4.750 | 17.9 | 1,844 | 2,329 |
| `Move-r` `locate-rlzsa` | 23.27 (23.51) | 2.700 | 1.127 | 34.0 | 1,501 | 1,941 |
| `VLBT` `sr-index` (`s=4`) | 4.78 (5.02) | 11.546 | 9.978 | 12.2 | 5,087 | 6,273 |
| `VLBT` `sr-index` (`s=16`) | **4.01 (4.25)** | 11.570 | 9.950 | **10.9** | 5,069 | 6,252 |
| `PF2_dense` (native `u64`) | 547.33 (547.57) | **1.489** | **0.081** | 1,066.2 | **242** | **377** |
| `PF2` `strided-bv` ($s=4$)† | 230.66 | 17.414 | — | 289.5 | 81† | — |

**Table S5. Complete $2\times 2$ factorial ablation `{cDBG, SLT} × {Flat, CladeRuns}` (verified exact; `ablate_cdbg_claderuns.cpp` validates all unitigs on HLA and at least 54k evenly strided unitigs per MHC panel against flat occurrences; `CompacTile` column reflects the audited locked-2.50-GHz builds).**

| Panel / $k$ | Unitigs / Occs | `PF2` flat (MiB) | `piscem` flat (MiB) | `cDBG + CladeRuns` (MiB) | `SSHash + CladeRuns` (MiB) | `CompacTile-flat` (MiB) | **`CompacTile` (MiB)** |
|---|---:|---:|---:|---:|---:|---:|---:|
| HLA $k=15$ | 70,135 / 67.0M | 547.33 | 249.07 | 14.90 | 16.43 | 17.93 | **8.42** |
| HLA $k=31$ | 72,235 / 51.9M | 434.34 | 193.73 | 27.17 | 29.11 | 18.47 | **8.89** |
| MHC $N=100, k=31$ | 241,082 / 28.3M | 361.29 | 112.44 | 57.71 | 65.18 | 60.40 | **26.31** |
| MHC $N=460, k=15$ | 595,737 / 522.5M | 4,546.61 | 2,066.87 | 1,323.84 | 1,334.37 | 217.14 | **44.59** |

**Table S6. Shared-index 1/4/8-thread scaling on `MHC N=460` ($k=15, w=4$, 536.3M hits, 990,352 clean absent queries; `reps=5` median [min–max]) at hardware-locked 2.50 GHz using a persistent `std::barrier` worker pool pinned to physical cores `0..nt-1` and native 2-bit `u64` `PF2_dense`.** `PF2_dense` peaks at 4 threads (0.235 s [0.234–0.239]) and regresses at 8 threads (0.285 s [0.285–0.289]) under DRAM-bandwidth saturation while `CompacTile` scales 6.11× to 0.264 s [0.263–0.267] (1.08× faster than 8t `PF2_dense` with zero rep overlap at 20.5× lower standalone 8-thread `VmHWM` RAM: 417.9 vs. 8,550.3 MiB; 1.34× faster than 8t `CompacTile-flat` at 0.354 s, 941.9 MiB); 4-thread `PF2_dense` remains fastest overall, and `PF2_dense` leads 8-thread sorted Locate, Count, and Absent.

| Operation / Threads | `CompacTile` (1t/8t: 164/418 MiB) | `CompacTile-flat` (626/942 MiB) | `PF2_dense` (8,551/8,550 MiB) |
|---|---:|---:|---:|
| Unsorted Locate: 1t / 4t / **8t** (s) | 1.612 / 0.428 / **0.264** [0.263–0.267] | 1.145 / 0.363 / 0.354 [0.352–0.358] | **0.565** / **0.235** / 0.285 [0.285–0.289] |
| Sorted Locate: 1t / 4t / 8t (s) | 13.986 / 3.834 / 2.890 | 13.034 / 3.604 / 2.866 | **12.454** / **3.441** / **2.743** |
| Count (50k q): 1t / 4t / 8t (ms) | 37.3 / 9.8 / 6.5 | 38.9 / 10.1 / 6.8 | **25.9** / **7.1** / **4.5** |
| Absent (990k q): 1t / 4t / 8t (ms) | 364.5 / 92.0 / 46.4 | 360.4 / 91.9 / 45.9 | **256.7** / **65.4** / **33.1** |

**Table S7. Complete locked-2.50-GHz exact deferred tile voting across all 13 evaluated workloads with native Rocket Lake 2-bit `u64` `PF2_dense` (`MaybeUninit` streaming buffer) and live in-loop `out_occ` capping (warmed up via untimed elementwise verification; `reps=5` cyclic rotations [min–max shown] on the 7 headline/tight workloads, `reps=3` on remaining 6; `agg` = fastest of `radix`/`hash`/`stream`; `CT` = `CompacTile`; 100% elementwise verified), including all strict-cap regimes where `PF2_dense` wins (`MHC N=50 2×N`, `MHC N=460 2×N`, `HLA abs1000`).** In matched flat runs, forward CDC tracks SLT within 1–15% on oriented panels, confirming that deferred-voting gains come from 47 bp local tiling rather than cDBG unitigs.

| Workload (kept hits %) | `CompacTile` best (s, agg) | `CompacTile-flat` (s) | `PF2` `u64` best (s, agg) | Best `lookup / proj+agg` (ms, `CT` vs. `PF2`) | Speedup (`PF2/CT`) |
|---|---:|---:|---:|---:|---:|
| HLA $k=15$, `step=1` uncap (100%) | **1.916** [1.903–1.918] (hash) | 1.775 | 8.613 [8.604–8.639] (hash) | 896 / **1,019** vs. 70 / 8,543 | **4.50×** |
| HLA $k=15$, `step=4` uncap (100%) | **1.143** (hash) | 1.024 | 2.814 (hash) | 206 / **937** vs. 20 / 2,793 | **2.46×** |
| HLA $k=15$, `abs5000` (10.5%) | **0.344** [0.344–0.345] (hash) | 0.320 | 0.683 [0.681–0.683] (hash) | 192 / **152** vs. 42 / 641 | **1.99×** |
| HLA $k=15$, `abs1000` (0.3%) | 0.114 (hash) | 0.116 | **0.042** (hash) | 108 / 5 vs. **33** / 9 | 0.37× |
| HLA $k=31$, `step=1` uncap (100%) | **0.851** [0.850–0.878] (hash) | 0.797 | 3.557 [3.555–3.557] (hash) | 392 / **459** vs. 54 / 3,502 | **4.18×** |
| HLA $k=31$, `abs5000` (29.8%) | **0.313** [0.312–0.323] (hash) | 0.290 | 0.783 [0.783–0.840] (hash) | 176 / **136** vs. 41 / 743 | **2.51×** |
| HLA $k=31$, `abs1000` (0.8%) | 0.086 (hash) | 0.087 | **0.043** (hash) | 80 / 5 vs. **32** / 11 | 0.50× |
| MHC $N=50, k=15$, uncap (100%) | **3.228** (radix) | 2.935 | 4.495 (hash) | 1,213 / **2,015** vs. 121 / 4,374 | **1.39×** |
| MHC $N=50, k=15$, `2×N` (4.0%) | 0.178 (hash) | 0.178 | **0.099** (hash) | 164 / 14 vs. **83** / 16 | 0.55× |
| MHC $N=100, k=31$, uncap (100%) | **0.164** [0.163–0.165] (hash) | 0.151 | 0.269 [0.268–0.271] (hash) | 93 / **71** vs. 93 / 176 | **1.64×** |
| MHC $N=100, k=31$, `2×N` (54.7%) | **0.079** [0.079–0.079] (stream) | 0.077 | 0.094 [0.094–0.095] (hash) | 68 / 11 vs. 85 / **9** | **1.19×** |
| MHC $N=460, k=15$, uncap (100%) | **19.280** (radix) | 18.111 | 51.010 (hash) | 2,361 / **16,919** vs. 121 / 50,888 | **2.65×** |
| MHC $N=460, k=15$, `2×N` (4.0%) | 0.319 [0.318–0.324] (hash) | 0.319 | **0.223** [0.220–0.223] (hash) | 243 / **75** vs. **89** / 134 | 0.70× |

**Table S7B. Timed Corollary 1 pigeonhole pruning and clean shuffled small-HLA crossover ($k=15$).** On shuffled `chr19` `step=1` (20k reads), `CompacTile-flat` runs 1.41× faster than `PF2` (0.807 vs. 1.142 s) and 4.05× faster than `FixedGrid` (47 bp, 3.269 s). On `chr21` ($k=31$), `CompacTile` vs. `CompacTile-flat` voting takes 0.4067 vs. 0.3447 s uncapped `step=1` (+18.0%), 0.2998 vs. 0.2453 s uncapped `min_w4` (+22.2%), 0.0627 vs. 0.0611 s `2×N` `step=1` (+2.6%), and 0.0416 vs. 0.0396 s `2×N` `min_w4` (+5.2%).

| Pigeonhole Workload | Pruned (FN) | SLT (s) | PF2 (s) | Speedup | Small-HLA $N$ | SLT / PF2 / Move-r (MiB) | `step=1` / `min_w4` |
|---|---:|---:|---:|---:|---:|---:|---:|
| HLA $\theta=21$ | 23.56% (0) | **0.874** | 5.023 | **5.75×** | $N=250$ | **1.05** / 2.62 / 1.45 | 0.77× / 0.94× |
| HLA $\theta=28$ | 28.16% (0) | **0.838** | 4.842 | **5.78×** | $N=1{,}000$ | **1.82** / 10.70 / 2.01 | **1.07×** / **1.29×** |
| MHC $N=50, \theta=21$ | 40.20% (0) | **1.328** | 3.341 | **2.52×** | $N=4{,}000$ | 3.88 / 52.06 / **3.16** | **2.11×** / **2.13×** |
| MHC $N=50, \theta=28$ | 51.18% (0) | **1.204** | 3.355 | **2.79×** | — | — | — |

**Table S7C. Randomized-order end-to-end paired-end full-gene diploid HLA genotyping at hardware-locked 2.50 GHz across 15 multi-ancestry 1000 Genomes exome donors (`src/hla_vote_genotype.cpp`: native 2-bit `u64` streaming `PF2_dense`, zero-alloc `Move-r`, ungapped verification over all 28,533 IPD-IMGT/HLA v3.66 genomic alleles + 2-field 1,000-iteration-capped EM; HLA-region reads extracted from Phase 3 BAMs, 52,676 read pairs, 90 Class I HLA-A/B/C alleles; `CT` = `CompacTile`).** Swapping exact uncapped `CompacTile`, `PF2_dense`, and fixed-$k$ `step=1` `Move-r locate-rlzsa` (3 core EUR donors) in randomized per-donor arm order yielded 15/15 bit-for-bit identical compatibility digests (`CompacTile == PF2_dense` at both $k=15$ and $k=31$; 3/3 `== Move-r`) and 83/90 (92.2%) exact 2-field concordance against the IGSR-hosted *in silico* 1000G HLA callset [65] (10/15 donors 6/6 exact; the 7 misses comprise exon-identical rare/null-allele ties on full-gene references and two Class I allele-group drops on `HG00403`/`HG00553` under ungapped verification). Table columns report compute time (`load + vote + verify + EM`); adding FASTQ I/O (1.66–1.72 s pooled across 15 donors) gives virtually identical full-process wall times (375.1 vs. 895.1 s at $k=15$, **2.39×**; 321.7 vs. 535.0 s at $k=31$, **1.66×**; 56.5 vs. 193.4 s vs. `Move-r`, **3.42×**). Re-running all 15 donors with zero-callback buffered `dense_project_votes_k` `PF2` and kernel `VmHWM` (`part4_hla_15donors_nocallback_vmhwm`) was 4.8% slower for `PF2` at $k=15$ and 2.3% slower at $k=31$ (371.0 vs. 937.7 s, **2.53×** at $k=15$; 318.8 vs. 547.2 s, **1.72×** at $k=31$; median `VmHWM` 194.7/192.5 vs. 1,210.5/984.3 MiB), confirming L1-resident streaming is `PF2`'s faster path and median RAM agrees within 3.3 MiB (197.0/195.4 vs. 1,213.2/987.5 MiB; `Move-r` 204–211 MiB). As an external production reference on the same IPD-IMGT/HLA v3.66 genomic FASTA (`_dna_seq.fa`, `--relaxIntronAlign`, full gapped alignment), unmodified upstream `T1K` [8] required 328.4 / 441.7 / 294.1 s (`-t 1`, 4.46–5.18 GiB RSS) on the 3 core donors and 40.3–107.6 s/donor (`-t 8`, 1,034.8 s total, 5.43 GiB median RSS) across all 15 donors (63/90 strict calls because standalone `Genotyper` runs 3-field EM over intronic alleles on exome reads; production `run-t1k` uses curated references and gapped alignment, so we claim no clinical accuracy advantage over `T1K`).

| Donor (Pop) | Pairs | 2-Field Acc. | $k=15$ `CT` / `PF2` (s; vote sp.) | $k=15$ E2E (`PF2/CT`) | $k=31$ `CT` / `PF2` (s; E2E sp.) | `Move-r rlz` $k=15$ (s; `rlz/CT`) | `T1K` `-t1` / `-t8` (s) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `NA12812` (EUR/CEU) | 2,163 | 5/6 | **17.47** / 43.09 (5.63×) | **2.47×** | **15.87** / 27.29 (**1.72×**) | 65.78 (**3.77×**) | 328.4 / 45.0 |
| `HG00096` (EUR/GBR) | 2,711 | 6/6 | **17.99** / 46.48 (5.43×) | **2.58×** | **15.85** / 28.05 (**1.77×**) | 72.06 (**4.01×**) | 441.7 / 58.7 |
| `NA06984` (EUR/CEU) | 2,680 | 6/6 | **20.70** / 40.12 (4.81×) | **1.94×** | **16.26** / 23.82 (**1.46×**) | 55.25 (**2.67×**) | 294.1 / 46.4 |
| `HG00097` (EUR/GBR) | 3,034 | 6/6 | **20.71** / 52.82 (4.81×) | **2.55×** | **18.47** / 30.20 (**1.64×**) | — | — / 66.4 |
| `HG00099` (EUR/GBR) | 3,471 | 6/6 | **23.46** / 60.41 (5.57×) | **2.57×** | **21.17** / 35.67 (**1.68×**) | — | — / 66.6 |
| `HG00403` (EAS/CHS) | 2,133 | 4/6 | **16.42** / 33.90 (5.08×) | **2.06×** | **13.08** / 20.00 (**1.53×**) | — | — / 40.3 |
| `HG00404` (EAS/CHS) | 2,941 | 6/6 | **21.67** / 45.75 (5.05×) | **2.11×** | **17.66** / 27.06 (**1.53×**) | — | — / 54.4 |
| `HG00406` (EAS/CHS) | 5,501 | 6/6 | **39.22** / 93.58 (5.49×) | **2.39×** | **33.62** / 56.60 (**1.68×**) | — | — / 107.6 |
| `HG00551` (AMR/PUR) | 4,021 | 6/6 | **31.77** / 66.67 (4.82×) | **2.10×** | **25.87** / 40.29 (**1.56×**) | — | — / 71.8 |
| `HG00553` (AMR/PUR) | 2,851 | 4/6 | **18.04** / 43.70 (5.37×) | **2.42×** | **15.28** / 26.02 (**1.70×**) | — | — / 59.9 |
| `HG01583` (SAS/PJL) | 2,670 | 6/6 | **19.27** / 50.83 (5.27×) | **2.64×** | **17.38** / 30.79 (**1.77×**) | — | — / 57.4 |
| `HG01586` (SAS/PJL) | 2,379 | 5/6 | **16.12** / 42.71 (5.12×) | **2.65×** | **14.72** / 25.35 (**1.72×**) | — | — / 53.9 |
| `HG01879` (AFR/ACB) | 5,655 | 6/6 | **38.47** / 96.39 (5.48×) | **2.51×** | **33.20** / 56.88 (**1.71×**) | — | — / 105.5 |
| `HG01880` (AFR/ACB) | 5,832 | 6/6 | **39.79** / 98.04 (5.29×) | **2.46×** | **33.58** / 58.39 (**1.74×**) | — | — / 107.6 |
| `HG01882` (AFR/ACB) | 4,634 | 5/6 | **32.36** / 78.95 (5.23×) | **2.44×** | **27.94** / 46.91 (**1.68×**) | — | — / 93.1 |
| **Pooled (15 donors)** | **52,676** | **83/90 (92.2%)** | **373.5** / 893.4 (**5.25×** vote) | **2.39×** | **319.9** / 533.3 (**1.67×**; 4.88× vote) | **3.44×** (3 core) | 1,064.2 (3d) / 1,034.8 (15d) |

## S4. Repeat vs. population unitig decomposition across $k \in \{15, 21, 31\}$

`src/k_decomp.cpp` computes single-haplotype ($N=1$) versus pooled edge-centric $(k-1)$-mer cDBG unitig occurrences and exact read-level `step=1` projection ratios against SLT ($r=23$) across $k \in \{15, 21, 31\}$, verifying exact direct-projection equality on all 15 runs (for HLA's 28,533 records, single-haplotype solo counts are estimated from a 1-in-20 evenly strided sample and scaled by $N/N_{\text{sub}}$). Within-haplotype repeats drive 85.8% of unitig occurrences on `MHC N=100` and 73.4% on `chr19` at $k=15$, falling to 58.0% and 23.5% at $k=31$, whereas population branching accounts for >99.3% on HLA across all $k$.

**Table S8. Single-haplotype ($N=1$) vs. pooled edge-centric cDBG unitig occurrences and exact `step=1` projection-work ratios.**

| Panel | $k$ | Pooled unitig occs | Solo ($N=1$) share | SLT origins | Occ ratio | Unitig $\rho$ | SLT $\rho$ | **Work ratio** |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| HLA v3.66 ($N=28{,}533$) | 15 / 21 / 31 | 66.1M / 58.0M / 50.6M | 0.62 / 0.29 / 0.14% | 2.98M | 22.2 / 19.5 / 17.0× | 1.14 / 1.21 / 1.29× | 15.78 / 15.99 / 16.55× | **13.87 / 13.25 / 12.81×** |
| MHC $N=10$ | 15 / 21 / 31 | 12.2M / 5.1M / 2.4M | 90.5 / 83.4 / 69.3% | 1.03M | 11.8 / 4.9 / 2.3× | 1.04 / 1.19 / 2.40× | 4.47 / 5.07 / 9.43× | **4.28 / 4.26 / 3.92×** |
| MHC $N=50$ | 15 / 21 / 31 | 63.0M / 26.9M / 13.4M | 87.6 / 78.8 / 62.5% | 5.14M | 12.3 / 5.2 / 2.6× | 1.04 / 1.19 / 2.38× | 4.47 / 5.07 / 9.46× | **4.28 / 4.27 / 3.98×** |
| MHC $N=100$ | 15 / 21 / 31 | 128.4M / 55.9M / 28.8M | 85.8 / 75.9 / 58.0% | 10.28M | 12.5 / 5.4 / 2.8× | 1.04 / 1.19 / 2.35× | 4.47 / 5.07 / 9.45× | **4.29 / 4.28 / 4.02×** |
| 10 shuffled `chr19` | 15 / 21 / 31 | 2.49M / 1.41M / 0.82M | 73.4 / 53.1 / 23.5% | 0.54M | 4.6 / 2.6 / 1.5× | 3.66 / 9.26 / 22.13× | 11.39 / 19.99 / 28.14× | **3.11 / 2.16 / 1.27×** |

## S5. Baseline eligibility, cross-species controls, and `T1K` compatibility

**Table S9. Baseline eligibility matrix summarizing inclusion and exclusion across pangenome and $k$-mer indexes.**

| Tool / Family | Query Semantics | Included? | Rationale |
|---|---|---|---|
| **Pufferfish2 (`dense`, `strided-bv`)** [4] | Exact all-occ. `(hap, off, strand)` | **Yes** (`strided-bv-pop` excl.) | Primary SPT/cDBG baseline (native 2-bit `u64` + live cap; `strided-bv` $s=4$ in Table S4B). |
| **`piscem 0.25.0` (`--dict sshash`)** [42] | Exact SPT/cDBG mapping index | **Yes (size/build)** | Bit-packed `idx.ctab` + `SSHash` validates compressed SPT disk floor at locked 2.50 GHz. |
| **`Move-r` (`locate-move`, `locate-rlzsa`)** [9, 10] | Exact all-occ. `(hap, off, strand)` | **Yes** | Run-length BWT baselines (`locate-rlzsa` in Tables 2, S4, S4B, S7C; 64-bit fwd on `chr21`). |
| **`VLBT` `sr-index` (valid areas)** [49] | Exact all-occ. `(hap, off, strand)` | **Yes (`s=4`, `s=16`)** | Adaptive subsampled CSA (`vlbt_sri_va<4096,4096>`) on HLA, MHC $N=460$, and `chr21` (Table 2). |
| **`b-move`** [47], **`ropebwt3`** [46] | BWT / $r$-index approx. or MEMs | Cited (not run) | Distinct query APIs (approximate matching / MEMs rather than fixed-$k$ all-occ. Locate). |
| **Movi 2** [48], **Tag Arrays** [19], **syng** [51] | PMLs / graph pos. / syncmer MEMs | Excluded | Do not enumerate exhaustive per-haplotype `(hap, off, strand)` coordinates. |
| **Fulgor** [12], **Themisto** [43], **Bifrost** [44], **FMSI** [54] | Colored / single-set membership | Excluded | Return membership without linear offsets or intra-accession multiplicity. |
| **MetaGraph** [40, 41], **U-Index** [45] | Graph-axis coord / long patterns | Cited | Graph-axis coordinate compression (distinct graph-traversal API) or $\ell \gg k$. |
| **LCPan** [3], **synpact** [52], **SIFT** [53], **Chonkers** [50], **AGC** [57] | Graph build / chunking / archiving | Cited | Locally consistent chunking (`SIFT` $v_{\min}=1$, `synpact` pangenome/HiFi chunking, `LCPan` graphs) or archiving; not exact $k$-mer Locate. |

**Cross-species scope controls.** Comparing local content-defined tiling against fixed-stride grids under the same flat codec confirmed clear domain boundaries. On unaligned *Macaca fascicularis* IPD-MHC [32] genomic alleles (1,340 alleles, $k=15$), local content cuts saved space (5.41 vs. 6.02 MiB). On ungapped, pre-trimmed bacterial MLST panels [33] (`Campylobacter`, 7/7 loci at $k=15$: 1.16 vs. 2.60 MiB; *S. thermophilus*, 10/10 loci at $k=11$: 67.3 vs. 81.4 KiB) and T1K's exon-trimmed KIR reference ($k=11$: +75.8% posting bytes), fixed-stride grids remained smallest because identical start phases with no intervening indels eliminate phase fragmentation.

**`T1K` end-to-end negative control.** Substituting prebuilt 11-mer providers (forward content tiles, fixed-stride tiles, and `Move-r` `locate-rlzsa`) into upstream `T1K` [8] (`commit 9f09f4dc`, IPD-IMGT/HLA 3.44, 12,780 exon-trimmed alleles) passed exhaustive $4^{11}$ count checks, replayed all 2,155,260 native decisions and 822,034,026 consumed positions, and produced byte-identical outputs across all 180 files over 36 runs (`NA12812`, `HG00096`, `NA06984`). Every prebuilt provider saved 384.5–389.2 MiB peak RAM (1,996–2,417 vs. 2,382–2,803 MiB), with neutral wall time (-3.4% to +5.7%, excluding a 2× mid-session CPU frequency shift on `HG00096` block 1/2) because Smith–Waterman alignment dominates 55–70% of runtime and seed lookup takes only about 6%.

## References
