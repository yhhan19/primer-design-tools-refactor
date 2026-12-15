| Metric | dpro | dpro-pair-binding | primalscheme | primalscheme3 | olivar | varvamp |
|---|---:|---:|---:|---:|---:|---:|
| Amplicons | 35 | 33 | 34 | 31 | 42 | 26 |
| Oligos (expanded) | 70 | 66 | 68 | 127 | 84 | 142 |
| Max oligos per site | 1 | 1 | 1 | 6 | 1 | 6 |
| Insert coverage of reference (%) | 98.56 | 98.35 | 94.66 | 99.36 | 97.25 | 71.2 |
| Uncovered 5' / 3' end (bp) | 95 / 60 | 97 / 80 | 154 / 420 | 22 / 47 | 119 / 177 | 95 / 3002 |
| Internal gaps | 0 | 0 | 0 | 0 | 0 | 0 |
| Train: joint amplicon coverage, k=0 | 0.791 | 0.8218 | 0.6979 | 1.0 | 0.8856 | 1.0 |
| Train: concentration-weighted coverage, k=0 | 0.791 | 0.8218 | 0.6979 | 1.0 | 0.8856 | 0.3525 |
| Train: concentration-weighted, per-site pooling, k=0 | 0.791 | 0.8218 | 0.6979 | 0.4893 | 0.8856 | 0.3525 |
| Train: joint amplicon coverage, k=1 | 0.98 | 0.9788 | 0.9033 | 1.0 | 0.9688 | 1.0 |
| Train: concentration-weighted coverage, k=1 | 0.98 | 0.9788 | 0.9033 | 1.0 | 0.9688 | 0.7465 |
| Train: concentration-weighted, per-site pooling, k=1 | 0.98 | 0.9788 | 0.9033 | 0.8572 | 0.9688 | 0.7465 |
| Train: joint amplicon coverage, k=2 | 0.9963 | 0.9969 | 0.9033 | 1.0 | 0.9755 | 1.0 |
| Train: concentration-weighted coverage, k=2 | 0.9963 | 0.9969 | 0.9033 | 1.0 | 0.9755 | 0.8651 |
| Train: concentration-weighted, per-site pooling, k=2 | 0.9963 | 0.9969 | 0.9033 | 0.9042 | 0.9755 | 0.8651 |
| Train: worst amplicon, k=0 | 0.3684 | 0.5128 | 0.0 | 1.0 | 0.5897 | 1.0 |
| Train: sequences with all amplicons bound, k=0 | 0.0 | 0.0513 | 0.0 | 1.0 | 0.1026 | 1.0 |
| Train: worst amplicon, k=1 | 0.8718 | 0.8205 | 0.0256 | 1.0 | 0.8462 | 1.0 |
| Train: sequences with all amplicons bound, k=1 | 0.6154 | 0.6154 | 0.0 | 1.0 | 0.3846 | 1.0 |
| Test: joint amplicon coverage, k=0 | 0.8623 | 0.8708 | 0.7191 | 0.9593 | 0.9226 | 0.9673 |
| Test: concentration-weighted coverage, k=0 | 0.8623 | 0.8708 | 0.7191 | 0.9593 | 0.9226 | 0.3377 |
| Test: concentration-weighted, per-site pooling, k=0 | 0.8623 | 0.8708 | 0.7191 | 0.4678 | 0.9226 | 0.3377 |
| Test: joint amplicon coverage, k=1 | 0.9813 | 0.9878 | 0.8971 | 0.9951 | 0.9857 | 0.9942 |
| Test: concentration-weighted coverage, k=1 | 0.9813 | 0.9878 | 0.8971 | 0.9951 | 0.9857 | 0.7357 |
| Test: concentration-weighted, per-site pooling, k=1 | 0.9813 | 0.9878 | 0.8971 | 0.848 | 0.9857 | 0.7357 |
| Test: joint amplicon coverage, k=2 | 0.9871 | 0.9909 | 0.8985 | 0.9951 | 0.9857 | 0.9942 |
| Test: concentration-weighted coverage, k=2 | 0.9871 | 0.9909 | 0.8985 | 0.9951 | 0.9857 | 0.8577 |
| Test: concentration-weighted, per-site pooling, k=2 | 0.9871 | 0.9909 | 0.8985 | 0.899 | 0.9857 | 0.8577 |
| Test: worst amplicon, k=0 | 0.4 | 0.65 | 0.0 | 0.75 | 0.55 | 0.8 |
| Test: sequences with all amplicons bound, k=0 | 0.0 | 0.15 | 0.0 | 0.4 | 0.05 | 0.5 |
| Test: worst amplicon, k=1 | 0.9 | 0.95 | 0.0 | 0.95 | 0.85 | 0.95 |
| Test: sequences with all amplicons bound, k=1 | 0.55 | 0.65 | 0.0 | 0.85 | 0.5 | 0.85 |
| Worst dimer dG (cal/mol) | -3317.0 | -2993.7 | -6118.7 | -5518.6 | -5434.5 | -5172.2 |
| Median per-site worst dG (cal/mol) | -2792.6 | -2739.8 | -3702.9 | -3627.7 | -3700.4 | -3611.9 |
| Sites below -3000 cal/mol | 3/70 | 0/66 | 51/68 | 52/62 | 64/84 | 45/52 |
| Sites below -4000 cal/mol | 0/70 | 0/66 | 23/68 | 16/62 | 24/84 | 16/52 |
| Sites below -5000 cal/mol | 0/70 | 0/66 | 11/68 | 6/62 | 8/84 | 4/52 |
| Sites below -6000 cal/mol | 0/70 | 0/66 | 2/68 | 0/62 | 0/84 | 0/52 |
| Runtime (s) | 95.42 | 104.44 | 66.9 | 15.99 | 298.79 | 12.52 |
