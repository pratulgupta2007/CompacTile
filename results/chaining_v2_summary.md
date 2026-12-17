# Suite 2 V2 (Length-Matched REG47/48 + Rotated Replications + Direct Per-Read Verification) & Real Haplotype-Count Scaling

All runs pinned single-core (`taskset -c 0`) on bare-metal Intel Core i9-11900 (GCC 15.2.1), zero-copy `dense_project_votes` for `PF2_unitig_chain`, shared $O(N)$ LSD radix aggregator, direct per-read elementwise tuple equality verified across all 7 methods.

## HLA 3.66 Index Sizes (bytes)
{'cdc': 20020893, 'reg20': 40564833, 'reg47': 48330085, 'reg48': 49728013}

## Real Haplotype-Count Scaling (IPD-IMGT/HLA 3.66)
| N | PF2 occ/hap | CDC orig/hap | CDC B/hap | PF2 dense B/hap | PF2 sbv4 B/hap | Move-r move B/hap | step1 CDC $\rho$ | step1 REG48 $\rho$ | step1 PF2 $\rho$ | minw4 CDC $\rho$ | minw4 PF2 $\rho$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 250 | 816.6 | 109.5 | 3975.3 | 10992.7 | 6789.8 | 6069.2 | 16.74× | 16.59× | 3.52× | 7.03× | 1.89× |
| 1,000 | 1110.0 | 105.9 | 1784.7 | 11216.7 | 5532.0 | 2105.3 | 16.60× | 16.52× | 2.38× | 6.97× | 1.48× |
| 4,000 | 1503.2 | 104.8 | 1002.7 | 13646.9 | 5981.8 | 828.9 | 16.50× | 16.43× | 1.66× | 6.94× | 1.23× |
| 12,000 | 1946.2 | 104.0 | 794.1 | 16992.2 | 7232.6 | 447.8 | 16.49× | 16.43× | 1.30× | 6.93× | 1.12× |
| 28,533 | 2346.7 | 103.9 | 708.3 | 20120.6 | 8474.4 | 301.6 | 16.44× | 16.38× | 1.14× | 6.92× | 1.05× |
