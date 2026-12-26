# CompacTile Results Map

Every benchmark table, figure, and headline metric in the manuscript and Supplementary Material is backed by `results/master_results.json`.

From the repository root, regenerate all four figures into `figures/`:

```bash
python3 scripts/make_figures.py
```

| Exhibit | Source Script / Log | JSON Path in `results/master_results.json` |
|---|---|---|
| **Table 1** (Intact chr19, chr21, 10 genomes, HLA) | `compactile_bench`, `bench_mover_pfp`, `bench_vlbt`, `bench_pf2` | `intact.intact_chr19_N442`, `intact.intact_chr21_N458`, `intact.intact_wg10`, `existing.HLA` |
| **Figure 1** (Boundary regimes & layer shares) | `scripts/make_figures.py` | `intact.intact_chr19_N442.ct_r23` |
| **Figure 2A** (Intact chr19 scaling ladder, incl. Big-BWT VLBT) | `scripts/make_figures.py` | `ladders.chr19`, `intact.intact_chr19_N442.mr` |
| **Figure 2B** (Copy-number stratified chr19 locate) | `scripts/make_figures.py` | `rescue.stratified_chr19` |
| **Figure 3A** (cDBG unitig cut-rule control & local vs. global order) | `scripts/make_figures.py` | `rescue.unitig_control_chr19`, `ablations.order.chr19_N442` |
| **Figure 3B** (Canonical RefSeq *E. coli* divergence) | `scripts/make_figures.py` | `ecoli_canon` |
| **Figure 4A** (Held-out chr19 N=442 seed-and-vote read placement) | `scripts/make_figures.py` | `gate_b_chr19.read_placement` |
| **Figure 4B** (Full pattern-length envelope $\ell=21..1{,}000$ on chr19) | `scripts/make_figures.py` | `short_l.chr19`, `varlen.chr19` |
| **Table S5** (Same-codebase haplotype ordering on chr19 $N=442$) | `compactile_bench` | `ablations.order.chr19_N442` |
| **Table S6** (cDBG unitig vs. LP-SLT cut-rule control) | `unitig_ablate` (`results/unitig_control/chr19_unitig_vs_slt.log`) | `rescue.unitig_control_chr19` |
| **Table S11** (Zero-byte short-pattern $\ell < k$ queries) | `compactile_bench short-l` | `short_l.chr19`, `short_l.HLA` |
| **Table S13** (15-donor 1000G diploid HLA genotyping & grouping ablation) | `hla_genotype`, `hla_genotype_pf2` (`results/sb02_grouping_ablation.json`) | `rescue.hla_15donors_summary`, `rescue.hla_grouping_ablation` |
| **Tables S14--S16** (Held-out chr19 non-ref recovery, placement, $F_{\max}$ accuracy) | `read_place_ct`, `read_place_mover` | `gate_b_chr19` |
| **Table S17** (`Move-r` raw vs. page-mapped locate latency) | `bench_mover_pfp` | `intact.*.{mm,mr}`, `existing.HLA.{mm,mr}` |
| **Verification & Locality** (Suite + 120k-edit Theorem 1) | `test_compactile`, `test_scale` (`results/test_*.log`) | `verification` |
