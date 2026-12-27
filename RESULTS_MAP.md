# CompacTile Results Map

Every main-text table, figure, and supplementary table in the manuscript is generated directly from `results/master_results.json`. Legacy top-level JSON schema keys (`gate_b_chr19`, `s3_scaling`, `rescue`, `ct_v3_k31`) are preserved unchanged for reproducibility of the plotting and verification scripts.

From the repository root, regenerate the five main figures into `figures/`:

```bash
python3 scripts/make_figures.py
```

## Main-Text Exhibits

| Exhibit | Source Binary / Script | JSON Path in `results/master_results.json` |
|---|---|---|
| **Table 1** (Intact human pangenomes: chr19, chr21, wg10 i9 & Xeon, wg100) | `compactile_bench`, `bench_mover_pfp`, `bench_vlbt`, `bench_pf2`, `piscem_bench` | `intact.intact_chr19_N442`, `intact.intact_chr21_N458`, `intact.intact_wg10`, `intact.intact_wg100` |
| **Table 2** (Simulated PacBio HiFi & held-out SE-150 voting, real 15-donor HLA) | `read_place_ct`, `read_place_mover`, `hla_genotype`, `hla_genotype_pf2` | `hifi_chr19`, `gate_b_chr19`, `rescue.hla_15donors_summary` |
| **Figure 1** (Three-layer architecture & proportional query-array layer-access map) | `figures/fig1_arch.tex` | `intact.intact_chr19_N442.ct_r23` |
| **Figure 2** (Worked mechanisms across Layers 1--3 & deferred voting) | `figures/fig2_walk.tex` | `intact.intact_chr19_N442.ct_r23` |
| **Figure 3a** (Intact chr19 disk scaling ladder, $N_{\mathrm{hap}}=10..442$) | `scripts/make_figures.py` (`fig2_scaling_stratified`) | `ladders.chr19`, `intact.intact_chr19_N442.mr` |
| **Figure 3b** (Copy-number-stratified chr19 locate vs. `locate-rlzsa`) | `scripts/make_figures.py` (`fig2_scaling_stratified`) | `rescue.stratified_chr19` |
| **Figure 4a** (Isolated cDBG unitig vs. local tiling cut-rule control) | `scripts/make_figures.py` (`fig3_ablation_divergence`) | `rescue.unitig_control_chr19` |
| **Figure 4b** (Fixed-order on-disk Layer-3 landmarks vs. Golomb-Rice & Elias-Fano) | `scripts/make_figures.py` (`fig3_ablation_divergence`) | `l3_landmark_ablation` |
| **Figure 4c** (Layer-3 haplotype ordering on chr19 vs. `VLBT s=16`) | `scripts/make_figures.py` (`fig3_ablation_divergence`) | `ablations.order.chr19_N442`, `intact.intact_chr19_N442.v16` |
| **Figure 5a** (Simulated chr19 $N_{\mathrm{hap}}=442$ HiFi & SE-150 voting frontier) | `scripts/make_figures.py` (`fig4_applications`) | `hifi_chr19`, `gate_b_chr19.read_placement` |
| **Figure 5b** (Simulated in-panel haplotype resolution: SE-150 ties vs. HiFi 10/15 kb) | `scripts/make_figures.py` (`fig4_applications`) | `hifi_chr19`, `gate_b_chr19.fmax_ground_truth` |

## Supplementary Tables (`S1`--`S10`)

| Supp Table | Topic | JSON Path |
|---|---|---|
| **Table S1** | Per-layer composition & paired standard vs. streaming builds (`chr19`, `chr21`, `wg10`, `wg100`, `HLA`) | `intact.*`, `existing.HLA`, `s3_scaling` |
| **Table S2** | IPD-IMGT/HLA v3.66 (`S2A`), projected MHC $N=460$ (`S2B`), and parameter variants ($r=15$, `VLBT` $s=4$, sparsified `Pufferfish2`; `S2C`) | `existing.HLA`, `existing.MHC460`, `intact.*.{ct_r15,v4}` |
| **Table S3** | Intact chr19 & chr21 haplotype ladders + chr19 `Pufferfish2` & `piscem` ($N=10, 25, 50$) | `ladders.chr19`, `ladders.chr21` |
| **Table S4** | Mechanistic ablations: (A) Unitig cut-rule control, (B) Fixed-order L3 Landmark vs. Golomb-Rice/Elias-Fano, (C) Local MAF vs. global ordering | `rescue.unitig_control_chr19`, `l3_landmark_ablation`, `ablations.order.chr19_N442` |
| **Table S5** | Strand invariance (50% RC) and multi-$k$ ($k=15, 21, 31$) controls | `ablations.flip50`, `ablations.k_controls` |
| **Table S6** | Copy-number stratified chr19 locate & `Move-r` raw vs. page-mapped translation overhead | `rescue.stratified_chr19`, `intact.*.{mm,mr}`, `existing.HLA.{mm,mr}` |
| **Table S7** | Complete pattern-length envelope ($\ell=21..1{,}000$) on intact chr19 and HLA | `varlen.{chr19,HLA}`, `short_l.{chr19,HLA}` |
| **Table S8** | Canonical RefSeq *E. coli* divergence cohorts ($N=50$, 0.58--2.73% Mash) | `ecoli_canon` |
| **Table S9** | Held-out chr19 non-ref 31-mer recovery (`S9A`), simulated SE-150 voting & tie-breaking (`S9B`--`S9C`), and non-ref-enriched 10 kb HiFi vs. `minimap2` (`S9D`) | `gate_b_chr19`, `hifi_chr19` |
| **Table S10** | Per-donor 15-donor 1000 Genomes Phase 3 diploid HLA class I genotyping (90 alleles) | `rescue.hla_15donors`, `rescue.hla_15donors_summary` |

## Session & Filtering Provenance Notes

- **HLA v3.66 allele count (`28,555 -> 28,533`):** IPD-IMGT/HLA release v3.66 genomic FASTA contains 28,555 raw records; filtering out 22 records shorter than 31 bp or containing no valid 31-mer (`ACGT`) run leaves the 28,533-record reference (`datasets.sha256`) shared identically by all compared engines.
- **HLA ungrouped runtime sessions (`1,156.9 s` vs. `400.1 s`):** Two separate archived sessions timed `--nogroup` on the 15 HLA donors. `results/sb02_grouping_ablation.json` records an earlier session (`213.6 s` grouped vs. `400.1 s` ungrouped, 1.87x speedup), whereas `rescue.hla_15donors_summary.ct_v3_k31` records the locked-2.50 GHz session (`358.6 s` grouped vs. `1,156.9 s` ungrouped, and `546.1 s` dense `Pufferfish2`) in Table S10. In both sessions, ungrouped CompacTile is slower than dense `Pufferfish2`.
- **100-haplotype streaming input (`wg100`):** Streamed directly from HPRC release 2 AGC (archive 0.6.1, 8,001 contigs, 301.3 Gbp) on the 172 GiB Xeon server; consequently no single static FASTA digest is listed in `datasets.sha256`.
- **Verification logs:** `results/test_suite.log` (2,111 sanitized Theorem 1 edits + 500/500 bit-flip checksum + gzip guard + brute-force short-$\ell$/varlen/multi-$k$ oracles) and `results/test_scale_locality.log` (120,000-edit Theorem 1 scaling run) are reported separately.
