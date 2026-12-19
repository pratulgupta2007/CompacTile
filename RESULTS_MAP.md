# CompacTile results map

From the repository root, run `python3 scripts/verify_tables.py` for the numerical checks (T) or `python3 scripts/make_all_figures.py` to redraw the figures (F). Run `python3 scripts/verify_all.py --rebuild-paper` for both plus the C++ tests, oracle and PDF rebuild. Editorial checks are optional (`python3 scripts/lint_paper.py`).

Paths below are relative to `results/`. **Suite** denotes `final_fair_2500mhz_suite.json`. Its historical driver is [run_final_fair_2500mhz_postman.py](scripts/archival/run_final_fair_2500mhz_postman.py), with input paths near the top. The commands above read archived measurements. They do not repeat the locked-clock experiments.

| Result | Command | Input and receipt |
|---|---|---|
| Table 1 | T | chr21 N=100 k=31, projected MHC N=460 and HLA k=15/31, 50,000 queries. Suite `part0_builds`, `part1_table2_locate`, `part2_standalone_rss_50k`. Earlier PF2 builds come from `mhc_5mbp_scaling.json` (series N=460, builds.pf2_dense), `HLA.json` (builds.pf2_dense) and `closeout_job3_results.json` (hla.builds.pf2_k31). |
| Table 2 | T | Suite `part3_voting_fair_u64`. Stride 1, HLA k=15/31 uncapped and cap 5000, MHC N=460 k=15 and N=100 k=31 uncapped and cap 2N. Minimum median per arm across recorded groups. |
| Fig. 1 | F | Architecture schematic drawn directly in the figure script. No measured input. |
| Fig. 2A | F | Ten chr19 loci, `maf_control.json` and `chr19_shuffled_suite.json`. See archival drivers `run_maf_control.py` and `run_block3ab_postman.py`. |
| Fig. 2B | F | chr17q21.31, chr15q13.3 and chr8p23.1. Suite `part5_inversions_audited`, `u3_real_inversions.json`, `clade_production_postman.json`, `locked_2500mhz_suite.json`. |
| Fig. 3A | F | Projected MHC panel sizes 10–460. `mhc_5mbp_scaling.json`, `clade_production_postman.json`, `u2_v2_k31.json`, `post_chr21_ablations.json` and Suite `part0_builds`. |
| Fig. 3B and S5 | F | HLA and MHC storage comparisons. `post_chr21_ablations.json` → `cdbg_claderuns_ablation` and Suite `part0_builds`. See `run_post_chr21_ablations_postman.py`. |
| Fig. 4A | F | MHC N=460 k=15, Suite `part3_multicore_barrier_mhc460_k15` and `part2_standalone_rss_50k`. |
| Fig. 4B and Table S7C | F, T | First seven Table 2 workloads and ratios of summed wall times from Suite `part4_hla_15donors_fair`. The auxiliary no-callback run in `r2_patch_2500mhz.json` → `hla_15donors_fair_maybeuninit` reused calls after digest checks. See `run_r2_audit_patch_postman.py`. |
| Table S7B | T | `pigeonhole_filter.json` → `panels` for containment (1,000 HLA and 500 MHC reads). `p1_capped_voting.json` → `pigeonhole_timed` for candidate-only timing (2,000 reads). |

## Public input checks

Run `python3 scripts/audit_chr21.py --workdir /tmp/ct-chr21` to check the HPRC v2.1 MAF slice and window counts. The original chr21 benchmark FASTA and query hashes are unavailable, so the slice checksum cannot establish byte identity of those inputs.

Run `python3 scripts/reproduce_hla_public.py --workdir /tmp/ct-core` for the public HLA k=15/31 core audit or `python3 scripts/replay_hla.py --workdir /tmp/ct-locate` for k=15 Locate with Move-r. Neither reruns the donor pipeline. Use new output directories for each run.
