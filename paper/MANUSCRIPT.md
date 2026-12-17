# CompacTile: Landmark-Compressed Exact Positional $k$-mer Indexing via Strand-Symmetric Local Tiling

**Abstract**

**Motivation.** Exact positional $k$-mer lookup returns every `(haplotype, offset, strand)` occurrence across a pangenome. Compacted de Bruijn graph (cDBG) indexes query quickly, but flat coordinate tables grow linearly with $N$ and dominate storage, whereas run-length full-text indexes compress across $N$ at higher enumeration cost.

**Results.** We present CompacTile, an alignment-free exact positional $k$-mer index for odd $k \in [11, 31]$ (one index per $k$), showing that boundary placement governs haplotype-axis coordinate compression. CompacTile replaces cDBG unitigs with Symmetric Local Tiling (SLT)—centered canonical open syncmers, symmetric flanks, and parity-aware midpoint splits—and compresses tile origins relative to sparse 4 kb landmarks after syntenic clustering and linkage-disequilibrium reordering. On 460 MHC haplotypes ($k=15$), single-anchor clade runs break on short-repeat cDBG unitigs (1,334 MiB; 2.0–3.3× gap on HLA and MHC $k=31$), whereas 47 bp SLT tiles reach 44.6 MiB (40.0 MiB at $k=31$, 1.72× smaller than full-text `Move-r` `locate-move`). On 100 unprojected `chr21` haplotypes (3.44 Gbp, $k=31$), CompacTile uses 177.6 MiB, beating `locate-move` (2.35× smaller, 4.1–9.9× faster), `locate-rlzsa` (4.55× smaller, 1.4–2.2× Locate, 6.8× `Count`), and default `VLBT` `s=4` (184.0 MiB, 7.8–20.6× faster). Space-optimized `VLBT` `s=16` stays smaller on disk and RAM, `Move-r` edges out HLA disk (8.14 vs. 8.42–8.89 MiB), and native 2-bit Pufferfish2 leads raw lookups and strict-cap voting. Deferred tile voting speeds uncapped voting 1.39–4.50× over Pufferfish2 and cuts runtime 1.66–2.39× in a 15-donor HLA prototype (saving RAM only in alignment-bound `T1K`).

**Availability and Implementation.** [https://github.com/pratulgupta2007/CompacTile](https://github.com/pratulgupta2007/CompacTile).

**Contact.** pratulgupta2007@gmail.com.

**Supplementary Information.** Available at *Bioinformatics* online.

## 1. Introduction

Exact positional $k$-mer retrieval ($\mathrm{Locate}(q)$) returns every `(haplotype, offset, strand)` occurrence of a query $q$ across a sequence collection, supporting seed-and-vote read mapping [55] and targeted genotyping over hypervariable immune loci such as HLA and KIR [8, 56]. Colored $k$-mer indexes (`Bifrost` [44], `Themisto` [43], `Fulgor` [12]) report sample membership without intra-haplotype coordinates; `FMSI` [54] indexes single-set membership; and `U-Index` [45] targets long patterns ($\ell \gg k$).

Two index families serve exact positional lookup. Run-length full-text indexes (RLCSA [63], the $r$-index [11], `Move-r` [9], `RLZ-r` [10], `b-move` [47], `ropebwt3` [46], and adaptive `VLBT` subsampled CSAs [49]) scale with BWT runs $r_{\text{BWT}}$ for arbitrary pattern lengths, whereas `Movi 2` [48], tag arrays [19], and GBWT indexes [64, 51] target pseudo-matching lengths, graph positions, or haplotype paths. Conversely, spectrum-preserving tiling (SPT) indexes (`deBGA` [25], `Pufferfish` [14], `Pufferfish2` [4], and `piscem` [42] on `SSHash` [6, 21]) map $k$-mers to compacted de Bruijn graph (cDBG) unitigs with dense or strided (`strided-bv`/`strided-bv-pop` [4]) contig tables.

Both families leave a gap on human pangenomes. SPT indexes query quickly, but global cDBG unitigs split across all $N$ haplotypes at private variants or repeats [25, 26, 23]; even with near-optimal dictionaries [6, 21], flat coordinate tables grow linearly with $N$ and take 60–99.5% of dense Pufferfish2 and `piscem` disk space. Fixed-stride grids avoid branching, yet any indel shifts their phase and breaks tile sharing. Grammar-compressed $q$-gram [16] and LZ77 hybrid indexes [17] use non-local phrase dependencies, while content-defined chunking avoids phase shifts in deduplication [22, 1, 34, 50], synchronizing sets [35], prefix-free parsing [20, 2], and pangenome chunking (`LCPan` [3], `synpact` [52], `SIFT` [53]), alongside reference-anchored archiving (`AGC` [57]) and reverse-complement sketching [58].

We show that **local, strand-symmetric tile boundaries determine whether exact positional tables compress along the haplotype axis**. Rather than compressing along the graph axis (`MetaGraph` [40, 41]), suffix-array runs [63, 11, 49], or graph paths (`GBWT` [64, 51]), CompacTile compresses unaligned tile origins along the haplotype axis via fragment-relative runs [39, 60, 15] and local linkage-disequilibrium (LD) ordering inspired by PBWT [61] and document reordering [62]. CompacTile pairs centered canonical open syncmers [34, 36, 37, 59] with symmetric flanks and parity-aware midpoint caps (Symmetric Local Tiling, SLT), a tiered minimizer directory, landmark clade compression, and deferred tile voting [27, 15, 23]. We benchmark against native 2-bit Pufferfish2, `piscem`, `Move-r`, and `VLBT` `sr-index` [49] across alignment-oracle controls, HPRC v2.1 inversions [29, 30, 66], 460 MHC haplotypes, 100 unprojected `chr21` haplotypes (3.44 Gbp), a 4-panel composite (4.52 Gbp), and IPD-IMGT/HLA v3.66 with 1000 Genomes donors [31].

![Schematic comparing four boundary regimes under indels, SNPs, and inversions alongside CompacTile's three-stage architecture.](figures/fig1_architecture.png)

**Figure 1.** **Boundary regimes and CompacTile overview.** (**A**) Fixed grids diverge after an indel; global cDBG unitigs split across all $N$ haplotypes at variants and repeats; forward CDC shifts on RC; SLT keeps identical cuts across indels, SNPs, and reverse complements. (**B**) Three-part design linking SLT tiles, the tiered minimizer directory, and landmark clade compression with deferred tile voting.

## 2. Methods

CompacTile organizes exact positional indexing into three components (Figure 1B): Symmetric Local Tiling (SLT), a tiered minimizer directory, and landmark clade compression (binary layout and thresholds in Supp. S1.2).

### 2.1 Symmetric Local Tiling (SLT)

Input sequences are first split at non-`{A,C,G,T}` characters into maximal runs of length $\ge k$ with reversible coordinate maps (Supp. S1.2). Fix even $s = 16$, radius $r = 23$ (window $2r + 1 = 47$), odd $k \in \{11, \dots, 31\}$ with half-flank $h = (k-1)/2$, and maximum span $M = 256$. On a run $S$ of length $L \ge k$, each $s$-mer $w_c = S[c..c+s)$ centers on inter-base gap $g = c + s/2$ with canonical hash $H(c) = \mathrm{mix}(\min(w_c, \overline{w_c}))$, where $\mathrm{mix}$ is a 32-bit bijective finalizer. For $c \in [r, L - s - r]$, SLT cuts at $g \in (h, L - h)$ whenever $H(c)$ is the strict unique minimum over $[c - r, c + r]$ (centered canonical open syncmers [36, 37] / local-extremum chunking [34]); sentinels at $h$ and $L - h$ bound owned centers. Any span $[a, b)$ of length $d = b - a > M$ (e.g., homopolymers or inverted-repeat ties [58]) bisects recursively at $a + d/2$ when $d$ is even, or at $a + \lfloor d/2 \rfloor$ when $U = S[a..b) < \overline{U}$ and $a + \lceil d/2 \rceil$ otherwise. Because an odd-length string over `{A,C,G,T}` cannot equal its reverse complement, this split mirrors identically on both strands.

Each interval $[c_a, c_b)$ owns the $v = c_b - c_a$ $k$-mers centered at $c_a, \dots, c_b - 1$; extending by $h$ bases on each side yields tile $T = S[c_a - h .. c_b + h)$ of length $v + k - 1$. Canonical tiles $\tilde{T} = \min(T, \overline{T})$ are stored once in 2-bit DNA with valid widths $v_t = v$ and origins `(run, start, rc)` (`start` $= c_a - h$, `rc` $= \mathbb{I}[\overline{T} < T]$); forward CDC (min 32, mod 16, max 256 bp) and fixed grids share this codec (closed syncmers in Table S1).

### 2.2 Tiered Minimizer Directory

Each owned $k$-mer at offset $x \in [0, v_t)$ inside canonical tile $t$ has 64-bit canonical code $q_{\text{can}} = \min(q, \overline{q})$ and strand bit $s_x = \mathbb{I}[\overline{q} < q]$. We select a deterministic $w$-window minimizer [38] $(a, \phi)$ over the $w$ raw $m$-mers of $q_{\text{can}}$ ($m = k - w + 1$: $w = 4, m = 12$ at $k = 15$; $w = 13, m = 19$ at $k = 31$, matching `piscem -k 31 -m 19`, with intra-$k$-mer offset $\phi \in [0, w)$) and record one entry `(t, pos, s_x)` per distinct tile-strand minimizer position `pos`. Anchors with at most $\tau = 64$ entries stay in a prefix-bucketed sorted suffix table [6] without a minimal perfect hash; heavier anchors are promoted to an exact CSR table mapping 64-bit $q_{\text{can}}$ directly to `(t, x, s_x)`. Precomputed per-tile origin counts answer `Count` in $O(1)$ per matched tile. Optional load-time unpacking (decoded mode, which at $w = 4, m = k - 3$ packs the up to 6 flanking DNA bases around each minimizer into unused slot bits to filter light buckets before reading 2-bit tile DNA) accelerates queries at zero disk cost (Supp. S1.2).

### 2.3 Landmark Clade Compression

Flat origin arrays grow linearly with $N$. Adapting fragment-relative positional run-length coding [15] to unaligned pangenomes, CompacTile compresses tile origins in four alignment-free stages (thresholds and `TLV4` binary layout in Supp. S1.2):

1. **Syntenic clustering.** Records are grouped by shared single-copy tiles when same-strand overlap is high and opposite-strand overlap stays low (orientation-coherent), separating disjoint chromosomes and locus-scale megabase inversions without labels.
2. **Dual-strand landmarks.** Within each cluster, single-copy candidate tiles are ordered by their mean dominant-strand intra-record start position and greedily binned into $W_{\text{anc}} = 4{,}096$ bp spatial windows; two-round set cover picks one or two high-coverage landmark tiles per bin and stores their `(haplotype, position, strand)` entries once in a sparse CSR table (8 B/entry loaded).
3. **LD reordering.** At each landmark, haplotypes are grouped by strand and reordered by nearby polymorphic-tile sharing (inspired by PBWT [61] and document reordering [62]) so haplotypes from the same local clade sit next to each other.
4. **Split-strand clade runs.** Each tile $t$ is split into two strand slices ($2t, 2t+1$). Each slice selects the lowest-bit nearby landmark $a^*$ in its modal cluster (or reverts to flat storage), routes missing or multi-copy occurrences to a flat fallback, and Elias-gamma encodes `(rank_gap, len - 1, delta)` runs whose relative offset is $\mathrm{off\_rel} = \mathrm{base\_off} + \mathrm{delta}$ around the modal offset. Because every encoded run emits at least one occurrence, decoding takes $O(\mathrm{occ}_t)$ time.

```algorithm Algorithm 1. Exact Locate, Count, and Deferred Tile Voting
Locate / Count (query k-mer q, Index I):
1. $q_{\mathrm{can}} \leftarrow \min(q, \overline{q})$; $s_{\mathrm{in}} \leftarrow (q_{\mathrm{can}} \neq q)$; $(a, \phi) \leftarrow \mathrm{Minimizer}(q_{\mathrm{can}}, w)$
2. $C \leftarrow (a \in I.\mathrm{heavy})$ ? $I.\mathrm{HeavyLookup}(q_{\mathrm{can}})$
        : $\{(t, x, s_x) : (t, \mathrm{pos}, s_x) \in \mathrm{LightBucket}(a),\, x = \mathrm{pos} - (s_x ? (w-1-\phi) : \phi),\, 0 \le x < v_t,\, \mathrm{canon}(t, x) = (q_{\mathrm{can}}, s_x)\}$
3. For each $(t, x, s_x) \in C$:
   - Count: `total += I.TileOcc(t)`  // $O(1)$ per tile hit
   - Locate: $s_q \leftarrow s_{\mathrm{in}} \oplus s_x$; for $\mathrm{tile\_rc} \in \{0, 1\}$ (slice $2t + \mathrm{tile\_rc}$):
       For each decoded run $(r_0..r_1, \mathrm{off\_rel})$ under slice anchor $a^*$:
         For $\mathrm{rank} \in [r_0, r_1]$:
           $(\mathrm{run}, \mathrm{anc\_pos}, \mathrm{anc\_rc}) \leftarrow I.\mathrm{AnchorEntry}(a^*, \mathrm{rank})$
           $\mathrm{off} \leftarrow \mathrm{anc\_pos} + ((\mathrm{anc\_rc} = \mathrm{tile\_rc}) ? \mathrm{off\_rel} : -\mathrm{off\_rel})$
           emit $(\mathrm{run}, \mathrm{tile\_rc} ? (\mathrm{off} + v_t - 1 - x) : (\mathrm{off} + x), s_q \oplus \mathrm{tile\_rc})$
       Emit any flat fallback origins for slice $2t + \mathrm{tile\_rc}$

Deferred Tile Voting (Read R, schedule step1/minw4, optional cap $F_{\max}$):
1. $T \leftarrow []$  // tile-space diagonals
2. For each seed $(p, q)$ in $R$:
     $C \leftarrow \mathrm{Lookup}(q)$ with $s_q = s_{\mathrm{in}} \oplus s_x$; if $F_{\max} > 0$ and $\mathrm{total\_occ}(C) > F_{\max}$: continue
     For each $(t, x, s_q) \in C$:
       $T.\mathrm{append}((t, (s_q = 0) ? (x - p) : (x + p), s_q))$
3. Sort $T$ and collapse identical $(t, d_t, s_q)$ into groups $g$ with multiplicity $m_g$
4. Project each $g = (t, d_t, s_q)$ via $I.\mathrm{DecodeOrigins}(t)$ to $(\mathrm{run}, \mathrm{off} + (\mathrm{tile\_rc} ? (v_t - 1 - d_t) : d_t), s_q \oplus \mathrm{tile\_rc})$
5. Aggregate votes (`radix`, `hash`, or streaming `stream`) $\to$ exact vote table
```

### 2.4 Analytical Properties and Complexity

Full proofs appear in Supplementary Section S1.1.

**Proposition 1 (Fixed-grid phase multiplication).** *Let a conserved tract of length $L \ge w_{\text{grid}} + k - 1$ appear in forward orientation at offsets $\{a_i\}$ spanning $m$ residue classes $R = \{(-a_i) \bmod w_{\text{grid}}\}$. If distinct relative interior tile strings do not collide, fixed-stride tiling creates $\sum_{c \in R}(\lfloor(L - w_{\text{grid}} - k + 1 - c)/w_{\text{grid}}\rfloor + 1)$ distinct interior tiles, growing linearly with $m$ for $L \gg w_{\text{grid}}$, whereas whole-stride shifts ($m=1$) add zero interior tiles.*

**Proposition 2 (Private-SNP branching vs. local tiles).** *Let $N \ge 2$ haplotypes share an acyclic backbone ($L \ge k$) with $B \le N$ private SNPs in distinct haplotypes spaced $\ge k+1$ bp apart ($\ge k$ bp from ends), with disjoint mutant $k$- and $(k-1)$-mers. In the directed edge-centric cDBG, each SNP forms a 2-path bubble, producing $3B+1$ unitigs and $N(2B+1)$ occurrences. Any local tiling with interior width $v_i \ge \ell_{\min}$ produces at most $N(\lfloor(L - k - 1)/\ell_{\min}\rfloor + 2)$ origins, crossing below the cDBG once $2B+1 > \lfloor(L - k - 1)/\ell_{\min}\rfloor + 2$.*

**Theorem 1 (SLT exactness, strand invariance, and locality).** *Over `{A,C,G,T}`, for odd $k = 2h+1 \ge 1$, even $2 \le s \le 16$, radius $r \ge 1$ with $2r+s \ge k+1$, and cap $M \ge 2$: (i) every $k$-mer in every run ($L \ge k$) belongs to a unique interval $[c_a, c_b)$ covered by $S[c_a - h .. c_b + h)$; (ii) $S \mapsto \overline{S}$ maps every cut $g \mapsto L - g$ identically (including parity-aware midpoint splits), preserving the canonical tile multiset and logical posting multiset; (iii) outside capped spans $>M$, consecutive cuts are separated by $\ge r+1$ bp (expected $2r+1 = 47$ bp at $r=23$), a point edit perturbs at most $2r+s = 62$ gaps [34, 36, 37, 59], and internal inversions mirror interior cuts. Midpoint bisection inside $>M$ spans preserves strict reverse-complement invariance but is not edit-local (unlike Chonkers [50], which is edit-local without native reverse-complement invariance).* Exact invariance applies to tiles and flat postings (`CompacTile-flat`); landmark clade compression adds modest sensitivity to input orientation (+5.1–9.6% on HLA across 50%/100% flips, +8.1% on `chr19` under 50% flips, with tile counts unchanged; Supp. S1.2).

Because SLT guarantees interior tile width $v_{\min} = r + 1 = 24$ whenever $M \ge 2r + 1$ (versus $v_{\min} = 1$ for cDBG unitigs), a colinear read span of $W = L_r - k + 1 \ge 3$ seeds intersects at most $C_{\max} = \lfloor(W - 2)/v_{\min}\rfloor + 2$ tiles. Any diagonal reaching vote weight $\theta$ therefore contains a tile group with $m_g \ge \lceil \theta / C_{\max} \rceil$, enabling zero-false-negative pre-projection candidate filtering whenever $\theta > C_{\max}$ (Corollary 1 in Supp. S1.1; timed results in Table S7B).

**Complexity.** Landmark compression is not asymptotically sublinear in $N$. Across $C_{\text{cl}}$ syntenic clusters ($O(1)$ per locus or chromosome), landmarks require $O(C_{\text{cl}} N \lceil L / W_{\text{anc}} \rceil (\log N + \log L))$ bits, so $O(r_{\text{BWT}}\log(NL))$ BWT indexes overtake it at large $N$ (extrapolating our MHC slope suggests $N \gtrsim 3{,}000$). Clade streams use $O((\mathrm{runs} + \mathrm{fb}_{\text{tot}})(\log N + \log L) + T(\log N + \log L))$ bits ($\mathrm{fb}_{\text{tot}}$ counts flat slices and fallbacks), and LD reordering takes $O(M_{\text{anc}} K^2)$ for $K \le 2{,}048$ and $O(M_{\text{anc}} K \log K)$ above. For fixed $k, w$ and $|C(q)|$ matching tile offsets, `Count(q)` runs in $O(\log(|\mathrm{heavy}|+1) + \log(|\mathrm{keys}|+1) + |C(q)|)$ time for heavy anchors and $O(\log(|\mathrm{heavy}|+1) + \log(|\mathrm{bucket}|+1) + \tau)$ for light anchors (prefix buckets use raw $m$-mer prefixes with $\le \tau$ entries per anchor), and `Locate(q)` adds $O(\sum_{(t,x,s_x)\in C(q)} \mathrm{occ}_t)$. In Algorithm 1, occupied tile-diagonal groups $g \in G$ with multiplicity $m_g$ and origin count $c_g$ satisfy $P_{\text{direct}} = \sum_{g\in G} m_g c_g$, $P_{\text{deferred}} = \sum_{g\in G} c_g$, and $\rho = P_{\text{direct}} / P_{\text{deferred}}$.

### 2.5 Evaluation Setup

All primary benchmarks ran on an idle Intel Core i9-11900 (8 cores, 62.52 GiB RAM, NVMe) locked to **2.50 GHz**, turbo off (Supp. S1.2), pinned to one core (multi-core pinned `0..nt-1` with a persistent `std::barrier` pool), measuring peak RAM via kernel `VmHWM` on standalone 50k runs. Parameters were fixed once: $r = 23$ on HLA (Table S1), $w = 13$ ($m = 19$) at $k = 31$ matching `piscem`, and $W_{\text{anc}} = 4{,}096$ bp (Table S2B). Comparators are native dense `Pufferfish2` (2-bit `u64` FFI, live `out_occ` cap, $O(1)$ `Count`, streaming voting, walk-cache fix), `piscem` 0.25.0 (`--dict sshash --no-ec-table`, build/size only), `Move-r` (`locate-move`, `locate-rlzsa` [9, 10]), and `VLBT` `sr-index` (`vlbt_sri_va<4096,4096>`, `s=4`/`16` [49]). Because `chr21` (3.442 Gbp) and `MHC N=460` (2.244 Gbp) exceed 32-bit `libsais`, BWTs indexed forward-only text (avoiding doubling at two backward searches per canonical `Count`/`Absent`) and queried $q$ and $\overline{q}$. All evaluated Locate arms matched 64-bit hit digests across every panel (17.34M `chr21` hits), and all voting matched elementwise.

## 3. Results

### 3.1 Boundary Controls and Locus-Scale Inversions

Synthetic sweeps ($N = 200$, $L = 3{,}000$ bp; Table S2) confirm Proposition 2's exact $N(2B+1)$ cDBG unitig growth and Proposition 1's phase inflation (30.2 to 388.8 KiB under 48-phase shifts); under 50% inversion, `CompacTile-flat` adds zero tiles and zero bytes, whereas forward CDC inflates synthetic tile counts 6.7–9.8% and flipped HLA/`chr19` bytes 9.2–32.4% (Tables S1B, S2). Across ten HPRC v2.1 `chr19` loci [29, 30, 66] (153–155 haplotypes/locus; Table 1, Figure 2A), multiple-alignment oracle cuts (`OracleGrid`, 48 bp) cut fixed-grid size 74.10% (8.19 to 2.12 MiB). Alignment-free `CompacTile-flat` ($r = 23$) recovers 97.90% of that saving (2.25 MiB, 6,482 vs. 7,506 CDC tiles), and landmark clade compression shrinks the ten loci to 0.97 MiB ($k = 15$) and 0.81 MiB ($k = 31$) index-only (0.98 / 0.82 MiB with `.ids`), 1.54–1.84× smaller than `Move-r` `locate-move` (1.49 MiB index-only, 1.51 MiB deployed).

![Two-panel figure: A shows 10-locus chr19 MSA oracle recovery; B shows unprojected HPRC v2.1 chr17q21.31, held-out chr15q13.3, and chr8p23.1 inversion loci disk footprints.](figures/fig2_causal_controls.png)

**Figure 2.** **Boundary controls and locus-scale inversions.** (**A**) Ten HPRC `chr19` loci: alignment-free `CompacTile-flat` recovers 97.90% of `OracleGrid` (48 bp MSA) savings. (**B**) Three unprojected HPRC v2.1 inversion regions (`chr17q21.31`, held-out `chr15q13.3*`, `chr8p23.1`, fixed $k=31$ vs. full-text `Move-r`): `CompacTile` beats `Move-r` (1.48–1.86×) as well as native and majority-oriented `CompacTile (CDC)` (forward CDC + clade compression).

**Table 1. Pooled ten-locus HPRC `chr19` MSA oracle control (48 bp grid stride; top rows show deployed bytes with `.ids`, $r=23$; bottom rows compare index-only sizes without `.ids`, $w=4$ and $w=13$, against full-text `Move-r`).**

| Policy / Index | Tiles | Disk (MiB) | Recovery / vs. `Move-r` |
|---|---:|---:|---:|
| `FixedGrid` (no align) | 62,275 | 8.19 | 0.00% (base) |
| **`OracleGrid` (MSA)** | **6,221** | **2.12** | **100.0% (-74.1%)** |
| Forward CDC (flat, $k=15$) | 7,506 | 2.27 | 97.65% |
| **`CompacTile-flat` ($k=15$)** | **6,482** | **2.25** | **97.90%** |
| `Move-r` (`locate-move`, full) | — | 1.49 | 1.00× (ref) |
| **`CompacTile`** ($k=15$) | 6,482 | **0.97** | 1.54× < `Move-r` |
| **`CompacTile`** ($k=31$) | 6,970 | **0.81** | 1.84× < `Move-r` |

We next tested three locus-scale unprojected HPRC v2.1 inversion regions (1.3–4.6 Mbp/haplotype; Figure 2B, Table S3): `chr17q21.31` (459 haps, 600.5 Mbp), `chr8p23.1` (459 haps, 2.09 Gbp), and held-out `chr15q13.3` (461 haps, 985.6 Mbp). Syntenic clustering splits all three into two clusters without labels, cuts native CDC tiles 31.4–46.3%, and passes exact Locate verification. At $k = 31$, `CompacTile` uses **15.68 MiB** (`chr17q21.31`), **63.12 MiB** (`chr8p23.1`; 112.19 MiB if orientations merge), and **24.50 MiB** (held-out `chr15q13.3`)—1.48–1.86× smaller than full-text `Move-r` and 13.3–29.2% smaller than native or majority-oriented `CompacTile (CDC)` (forward CDC + clade compression; CDC builds 2.1–2.5× faster), while running 2.65–9.28× faster on `chr15q13.3` Locate than `Move-r`. Clustering scores whole-record strand overlap, so 1–3% inversions inside whole `chr21` remain one cluster (`CompacTile` still beats `CompacTile (CDC)` by 11.9%).

### 3.2 Pangenome Scaling, Whole `chr21`, and Unitig Isolation

Figure 3A tracks deployed size across 460 GRCh38-projected 5 Mbp MHC haplotypes (2.244 Gbp; Table S4; projection drops unaligned insertions and inversions retained in unprojected `chr21` and the inversion loci). Dense Pufferfish2 grows linearly from 109.2 to 4,546.6 MiB ($k = 15$; 1,785.4 MiB at $k = 31$, untimed in Table 2), `piscem` reaches 2,066.9 / 636.6 MiB, and `CompacTile-flat` uses 217.14 MiB ($k = 15$). Landmark clade compression flattens this 46× haplotype growth to about 2×: **44.59 MiB** ($k = 15$, 1.54× < `Move-r`) and **39.96 MiB** ($k = 31$, 0.149 bits/bp; 1.72× < full-text `Move-r` 68.57 MiB, 15.9× < `piscem`, 44.7× < `PF2_dense`). `VLBT` `sr-index` achieves smaller disk (**33.22** / **22.29 MiB**), but uses 6.1–6.3× more `libsais64` build RAM (18.8 vs. 3.00–3.08 GiB; PFP streaming exists [20]) and runs 5.6–6.4× slower sorted / 40.0–44.1× unsorted Locate.

On 100 unprojected HPRC v2.1 `GRCh38.chr21` haplotypes [66] (3.442 Gbp, held-out `NA18906.1`; Table 2), `CompacTile` ($k = 31, w = 13$) uses **177.62 MiB** (0.433 bits/bp, 318.0 decoded / 253.5 packed MiB RAM), beating `CompacTile (CDC)` (201.56 MiB), default `VLBT` `s=4` on disk (184.01 MiB, 28.9 GiB build RAM, though `VLBT` uses less query RAM at 202 / 130 MiB), `locate-move` (417.70 MiB, 2.35×), `locate-rlzsa` (808.64 MiB, 4.55×), `CompacTile-flat` (438.93 MiB), and `piscem` (815.71 MiB, 4.59×); only `VLBT` `s=16` is smaller on disk (**112.10 MiB**). Across $N = 10..100$ (Table S4), `CompacTile` grows 1.58× (112.25 to 177.62 MiB). On 50k held-out 31-mers (17.34M hits), `CompacTile` beats `locate-move` 4.08× / 9.88×, `locate-rlzsa` 1.42× / 2.24× (6.79× `Count`), and `VLBT` 7.8× / 20.4–20.6× (`PF2_dense` omitted, multi-hour builds). A 400-record 4-panel composite (4.515 Gbp; Table S4) clustered cleanly into 6 clusters in **241.24 MiB** (+2.77% over separate sums; 6.97 GiB RSS).

On IPD-IMGT/HLA v3.66 [28] (28,533 alleles, 139.2 Mbp; Table 2), `CompacTile` uses **8.42** ($k = 15$) and **8.89 MiB** ($k = 31$), 3.5–9.3% above `locate-move` (8.14 MiB) and 1.76–2.22× above `VLBT` `s=4`/`16` (4.78 / 4.01 MiB), while shrinking `piscem` 21.8–29.6× and `PF2_dense` 48.9–65.0× and running 3.69–3.78× faster than `locate-move` and 6.56–6.86× faster than `VLBT` (sorted Locate). Figure 3B isolates `{cDBG, SLT} × {Flat, CladeRuns}` (Table S5). On HLA and `MHC N=100` ($k = 31$), where short-repeat collapse is modest, clade runs leave `SSHash` unitigs 2.0–3.3× larger than `CompacTile` (16.43 / 29.11 / 65.18 MiB). On `MHC N=460` ($k = 15$), within-haplotype short repeats (85.8% of unitig occurrences; Table S8) collapse into multi-copy unitigs that fall back to flat tables under single-anchor coding, leaving **1,323.8 MiB** for origins (**1,334.4 MiB** with `SSHash`, 29.9× > `CompacTile`), whereas 47 bp SLT tiles disambiguate them by context (testing clade-run coding, not general graph-axis cDBG compression). On `MHC N=460` (Table S2B), $W_{\text{anc}} = 4{,}096$ sits at a flat minimum (44.63 vs. 44.67 MiB at 8,192) and LD reordering cuts disk 16.2% while speeding unsorted Locate 2.70×.

![Two-panel figure: A shows MHC scaling across 460 haplotypes; B shows 2x2 factorial isolation of cDBG vs SLT and Flat vs CladeRuns.](figures/fig3_mhc_scaling.png)

**Figure 3.** **MHC scaling and unitig isolation.** (**A**) Deployed size across $N = 10..460$ MHC haplotypes (2.24 Gbp, log scale; fixed-$k$ vs. full-text BWTs): `CompacTile` reaches 40.0 MiB at $k = 31$ (1.72× < `Move-r`, 15.9× < `piscem`, 44.7× < `PF2_dense`; `VLBT` `s=4`/`16`: 33.2/22.3 MiB). (**B**) Factorial comparison `{cDBG, SLT} × {Flat, CladeRuns}`: single-anchor clade runs break on repeat-heavy `MHC N=460` cDBG unitigs (1,334 MiB with `SSHash`) but compress 47 bp SLT tiles to 44.6 MiB.

**Table 2. Single-core build, disk, standalone 50k `VmHWM` RAM, and queries at 2.50 GHz (50k present, up to 1M absent; Loc-S/U = sorted/unsorted Locate; 17.3M `chr21`, 536.3M MHC $k=15$, 36.8M MHC $k=31$*, 361.6/218.7M HLA hits; all Locate arms matched 64-bit digests; bold = best timed/panel; decoded RAM shown, packed in parens [packed MHC/HLA `CompacTile-flat`: 299/235, 29/32 MiB]; `VLBT` shows `s=4` [`s=16` within 4.9%]; †prior unlocked `PF2`; ‡$k=15$ RAM only).**

| Dataset / Method | Build (s/GiB) | Disk (MiB) | RAM (MiB) | Loc-S (s) | Loc-U (s) | Cnt (ns) | Abs (ns) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`chr21`** ($N=100$, 3.44 Gbp, $k=31$) | | | | | | | |
| **`CompacTile`** ($w=13$) | 228 / 5.44 | 177.6 | 318 (254) | 0.621 | 0.214 | **822** | **549** |
| `CompacTile-flat` ($w=13$) | **184** / 5.44 | 438.9 | 1,112 (498) | **0.391** | **0.110** | 841 | 553 |
| `Move-r` (`locate-move`) | 321 / 19.8 | 417.7 | 440 | 2.536 | 2.117 | 6,205 | 3,474 |
| `Move-r` (`locate-rlzsa`) | 585 / 21.8 | 808.6 | 843 | 0.884 | 0.479 | 5,584 | 2,977 |
| `VLBT` (`s=4/16`) | 404/221; 28.9 | 184.0 / **112.1** | 202 / **130** | 4.870 | 4.410 | 13,107 | 7,451 |
| `piscem` ($k=31, m=19$) | 600 / **3.54** | 815.7 | — | — | — | — | — |
| **MHC** ($N=460$, 2.24 Gbp, $15/31$) | | | | | | | |
| **`CompacTile`** ($k=15$) | 137 / 3.08 | 44.6 | 164 (130) | 14.062 | 1.710 | 741 | 373 |
| **`CompacTile`** ($k=31, w=13$) | 142 / 3.00 | 40.0 | 82 (68) | 1.315* | 0.149* | 695* | 477* |
| `CompacTile-flat` ($15/31$) | **104/110**; 3.08/3.00 | 217.1 / 213.0 | 626 / 607 | 12.95 / **0.82*** | 1.14 / **0.12*** | 776 / 696* | 371 / 476* |
| `Move-r` (`locate-move`) | 167 / 12.6 | 68.6 | 133 / 88* | 45.20 / 3.90* | 31.0 / 2.52* | 3,169 / 4,483* | 2,483 / 2,601* |
| `Move-r` (`locate-rlzsa`) | 251 / 13.1 | 199.4 | 266‡ | 16.47 / 1.88* | 3.85 / 0.54* | 2,706 / 3,917* | 2,089 / 2,156* |
| `VLBT` (`s=4/16`) | 123/123; 18.8 | 33.2 / **22.3** | 94 / **82**‡ | 89.46 / 7.35* | 75.3 / 5.94* | 6,834 / 10,307* | 5,580 / 5,700* |
| `piscem` ($15/31$) | 418/396; 8.53/**2.78** | 2,067 / 637 | — | — | — | — | — |
| `PF2_dense` ($k=15$) | 1,905† / 14.6 | 4,547 | 8,551 | **12.387** | **0.565** | **502** | **262** |
| **HLA v3.66** (28.5k, 139.2 Mbp) | | | | | | | |
| **`CompacTile`** ($k=15$) | 6.9 / 0.26 | 8.42 | 25 (20) | 8.275 | 1.534 | 633 | 326 |
| **`CompacTile`** ($k=31, w=13$) | 7.2 / 0.25 | 8.89 | 25 (23) | 4.886 | 0.875 | 927 | 466 |
| `CompacTile-flat` ($15/31$) | 6.4/6.7; 0.26/**0.25** | 17.9 / 18.5 | 55 / 59 | 7.16 / 4.26 | 0.67 / 0.43 | 671 / 934 | 325 / 465 |
| `Move-r` (`locate-move`) | 9.7 / 0.92 | 8.14 | 18 / 22 | 30.55 / 18.47 | 23.33 / 14.17 | 2,335 / 3,391 | 1,842 / 1,929 |
| `Move-r` (`locate-rlzsa`) | 18.4 / 0.92 | 23.3 | 34‡ | 12.46 / 7.65 | 5.55 / 3.49 | 1,937 / 2,740 | 1,502 / 1,547 |
| `VLBT` (`s=4/16`) | **5.7/5.7**; 1.30 | 4.78 / **4.01** | 12 / **11**‡ | 54.47 / 33.54 | 47.52 / 29.18 | 6,448 / 9,327 | 5,079 / 5,172 |
| `piscem` ($15/31$) | 20/18; 1.07/0.88 | 249 / 194 | — | — | — | — | — |
| `PF2_dense` ($15/31$) | 136/157†; 1.60/1.27 | 547 / 434 | 1,066 / 842 | **6.68 / 4.04** | **0.30 / 0.20** | **336 / 490** | **242 / 393** |

### 3.3 Multi-Core Lookup, Deferred Tile Voting, and HLA Genotyping

On a single core (Table 2), native 2-bit `PF2_dense` leads unsorted Locate, `Count`, and `Absent`, while `CompacTile` stays within 1.14–1.24× on sorted Locate at 33–52× lower decoded RAM (164 vs. 8,551 MiB on MHC $k=15$; 66× packed). Under pinned 1/4/8-thread `MHC N=460` unsorted Locate (`reps=5`; Figure 4A, Table S6), `PF2_dense` peaks at 4t (0.235 s) and regresses to 0.285 s [0.285–0.289] at 8t as its 8,550 MiB footprint saturates DRAM bandwidth. `CompacTile` scales 6.11× to **0.264 s [0.263–0.267]** at 20.5× lower 8t RAM (417.9 MiB), beating 8t `PF2_dense` (1.08×) and `CompacTile-flat` (0.354 s, 941.9 MiB), while `PF2_dense` stays fastest at 4t and on 8t sorted Locate (2.743 vs. 2.890 s), `Count`, and `Absent`.

Table 3 and Figure 4B compare exact deferred tile voting (Algorithm 1, best of `radix`/`hash`/`stream`) against native 2-bit `u64` unitig voting with live `out_occ` capping (direct seed voting, not PuffAligner uni-MEM walking [23]). Forward CDC tracks SLT within 1–15% on oriented panels (Table S7), confirming gains come from 47 bp local tiles rather than fragmented unitigs. Uncapped `step=1` `CompacTile` runs **4.50×** faster than `PF2_dense` on `HLA k=15`, **4.18×** on `HLA k=31`, **2.65×** on `MHC N=460 k=15`, **1.64×** on `MHC N=100 k=31`, and **1.39×** on `MHC N=50 k=15`, retaining 1.99–2.51× on capped HLA (`abs5000`) and 1.19× on `MHC N=100 k=31 2×N`. Under strict caps dropping >95% of hits (`MHC 2×N k=15`: 0.55–0.70×; `HLA abs1000`: 0.37–0.50×; Table S7), little projection remains and `PF2_dense` wins. Supplementary S3–S4 report `chr19` voting (1.41×), small-HLA crossovers, pigeonhole pruning (40.2–51.2% MHC, 23.6–28.2% HLA vs. 0% unitigs), and $k \in \{15, 21, 31\}$ unitig decomposition (repeats drive 85.8% of $k=15$ MHC and 73.4% of `chr19` occurrences; population branching drives >99.3% on HLA).

![Two-panel figure: A shows locked 2.50 GHz 1/4/8-thread MHC N=460 unsorted Locate scaling; B shows locked 2.50 GHz best-aggregator exact deferred tile voting and randomized 15-donor HLA genotyping speedups.](figures/fig4_pareto_and_voting.png)

**Figure 4.** **Multi-core Locate, deferred tile voting, and HLA genotyping (2.50 GHz).** (**A**) Pinned `std::barrier` unsorted Locate on `MHC N=460` ($k=15$, `reps=5`): `PF2_dense` peaks at 4t (0.235 s) and regresses at 8t (0.285 s, 8,550 MiB); `CompacTile` scales 6.11× to 0.264 s (418 MiB). (**B**) Deferred tile voting speedups (`PF2` / `CompacTile`; `*` = strict `2×N` cap, 0.70×) and pooled 15-donor HLA genotyping speedups (2.39× at $k=15$, 1.66× at $k=31$).

**Table 3. Exact deferred tile voting at 2.50 GHz (`step=1`, 2k reads; native 2-bit `u64` `PF2` with live `out_occ` cap; `agg` = fastest of `radix`/`hash`/`stream`; `CT` = `CompacTile`; `reps=5` on headline/tight workloads [spreads in Table S7]; 100% elementwise verified).**

| Panel / Cap | `CompacTile` (s, agg, $\rho$) | `CompacTile-flat` (s) | `PF2` unitig (s, agg, $\rho$) | Speedup (`PF2/CT`) |
|---|---:|---:|---:|---:|
| HLA $k=15$, uncapped | **1.916** (hash, 15.78×) | 1.775 | 8.613 (hash, 1.13×) | **4.50×** |
| HLA $k=15$, `abs5000` (10.5% hits) | **0.344** (hash, 10.82×) | 0.320 | 0.683 (hash, 1.46×) | **1.99×** |
| HLA $k=31, w=13$, uncapped | **0.851** (hash, 16.55×) | 0.797 | 3.557 (hash, 1.27×) | **4.18×** |
| HLA $k=31, w=13$, `abs5000` (29.8%) | **0.313** (hash, 14.76×) | 0.290 | 0.783 (hash, 1.53×) | **2.51×** |
| MHC $N=460, k=15$, uncapped | **19.280** (radix, 4.37×) | 18.111 | 51.010 (hash, 1.04×) | **2.65×** |
| MHC $N=460, k=15$, `2×N` (4.0%) | 0.319 (hash, 15.82×) | 0.319 | **0.223** (hash, 6.92×) | 0.70× |
| MHC $N=100, k=31$, uncapped | **0.164** (hash, 9.42×) | 0.151 | 0.269 (hash, 2.35×) | **1.64×** |
| MHC $N=100, k=31$, `2×N` (54.7%) | **0.079** (stream, 27.10×) | 0.077 | 0.094 (hash, 23.70×) | **1.19×** |

Finally, we tested end-to-end genotyping across **15 multi-ancestry 1000 Genomes exome donors** (HLA-region reads from Phase 3 BAMs; 52,676 pairs, 90 HLA-A/B/C alleles; Table S7C) using a prototype paired-end diploid caller (uncapped deferred tile voting, ungapped verification over all 28,533 IPD-IMGT/HLA v3.66 alleles, 2-field EM). Swapping `CompacTile`, native 2-bit streaming `PF2_dense` (4.5% faster than flat-buffered `PF2`), and zero-alloc `Move-r` `locate-rlzsa` in random order gave 15/15 identical compatibility digests and **83/90 (92.2%) exact 2-field concordance** vs. the IGSR 1000G callset [65] (10/15 donors 6/6; 7 misses are exon-identical rare/null ties and two ungapped drops). Pooled across 15 donors (Figure 4B), `CompacTile` ran **2.39×** faster at $k = 15$ (375.1 vs. 895.1 s wall; voting 5.25×; **3.42×** over `locate-rlzsa` on 3 core donors) and **1.66×** faster at $k = 31$ (321.7 vs. 535.0 s wall; voting 4.88×), at 5.1–6.2× lower RAM (195.4–197.0 vs. 987.5–1,213.2 MiB, within 3.3 MiB by `VmHWM`; `locate-rlzsa` 204–211 MiB). By contrast, swapping prebuilt 11-mer providers into unmodified `T1K` [8] (36 runs over 3 core donors; Supp. S5) matched all 180 outputs and saved 384.5–389.2 MiB RAM with neutral wall time (-3.4% to +5.7%), because Smith–Waterman takes 55–70% of `T1K` runtime (upstream gapped `T1K` on un-curated `_dna_seq.fa` is reported in Table S7C for context, not direct clinical comparison).

## 4. Discussion and Conclusion

No single exact positional index dominates every workload. Run-length full-text indexes (RLCSA [63], `Move-r` [9], `RLZ-r` [10], `VLBT` [49]) remain preferable for arbitrary-length queries, archival space (`VLBT s=16`: 4.01 / 22.3 / 112.1 MiB at 5.0–6.3× higher `libsais64` build RAM, reducible via PFP [20], and 5.6–44× slower Locate), or $N \gtrsim 3{,}000$ where $O(r_{\text{BWT}}\log(NL))$ overtakes $O(C_{\text{cl}} N\lceil L/W_{\text{anc}}\rceil(\log N + \log L))$ landmarks. Native 2-bit cDBG indexes (`Pufferfish2` [4], `piscem` [42]) lead single-core `Count`, `Absent`, unsorted `Locate`, 4t MHC Locate, and strict-cap voting (0.37–0.70×), while fixed grids stay smallest on ungapped MLST [33] and exon-trimmed KIR (*M. fascicularis* IPD-MHC [32] retains local-cut savings; Supp. S5).

Within exact fixed-$k$ indexing ($k \in [11, 31]$) on locus- and chromosome-scale human pangenomes ($N \sim 10^1\text{--}10^3$), CompacTile bridges BWT space and cDBG speed: on `chr21`, 460 MHC haplotypes, and three inversions, it is 1.48–2.35× smaller than full-text `locate-move` while running 4.1–9.9× faster on `chr21` (1.4–2.2× faster Locate and 6.8× `Count` than `locate-rlzsa`, 7.8–20.6× faster than `VLBT`, and smaller on disk than default `VLBT s=4`). Downstream, swapping seed providers inside alignment-bound `T1K` saves RAM only, whereas consuming tile groups directly yields 1.66–2.39× end-to-end speedups at 5–6× lower memory.

Limitations include one index per odd $k$, single-threaded in-memory flat builds (1.4–1.7 B/bp; 5.44 GiB on `chr21`, partitioned +2.77%), +5.1–9.6% HLA orientation variance under landmark compression, and locus-scale rather than 1–3% sub-chromosome inversion clustering. `piscem` was evaluated for build/disk only, `strided-bv-pop` and `MetaGraph` [40] were not run, our HLA prototype uses ungapped verification (leaving indels to aligners [8, 24]), and MHC is GRCh38-projected (complemented by unprojected `chr21` and three inversions). Local strand-symmetric tile boundaries thus enable haplotype-axis coordinate compression and deferred tile voting across human pangenomes.

## Competing Interests

None declared. No external funding was received for this study.

## References
