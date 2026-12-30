# Census of power functions over small finite fields (odd characteristic)

Code and data behind the manuscript on differential spectra of x^d over GF(p^n) and a c-differential census.

## Contents
- `src/census_py.py` – vectorised Python census of differential spectra, up to Frobenius classes (`python census_py.py P N`, feasible for p^n up to ~60000).
- `src/cdiff.c` – C census of c-differential uniformity (`gcc -O2 -o cdiff cdiff.c && ./cdiff P N`, q up to ~7000).
- `results/cdiff_summary.csv`, `results/pcn_classes_nontrivial.csv` – c-differential results for 20 fields.
- `data/` – put here: `census_all.csv.gz` (all classes, 24 fields), `apn_planar_family_map.csv`, `summary_apn_by_field.csv`.
- `CITATION.cff`, `.zenodo.json` – metadata for citation and for the GitHub–Zenodo integration.

## Reproducing
```
python src/census_py.py 3 3        # prints (p,n,d,gcd,class length,Delta,spectrum) for each class
gcc -O2 -o cdiff src/cdiff.c && ./cdiff 5 3
```
Checks done: `cdiff 3 4`, `cdiff 5 3`, `cdiff 7 3` give the same numbers of classes / PcN classes / APcN classes as the cluster run (22/1/5, 43/3/7, 117/3/6).

## Known corrections to the data tables
`data/summary_apn_by_field.csv` and `data/apn_planar_family_map.csv` were produced before the family d(p^k+1) = 2 (mod p^n-1) was encoded for p = 3. With it, the classes d = 224 over GF(3^7) and d = 1970 over GF(3^9) are matched (they lie in the classes of 656 and 17714). Only d = 14 over GF(5^3) remains unmatched; it is a known unexplained entry of the Helleseth–Rong–Sandberg table.

## Not included yet
The cluster program `pwp.c` and the per-field logs of the extension runs (nine fields up to q = 7^7) are on the authors' HPC account and must be added before archiving.

## Licence
Code: MIT (see `LICENSE`). Data tables: CC BY 4.0 (set this on Zenodo).

## Anonymity note
For a double-blind journal submission (e.g. IACR CiC) do not link this repository from the manuscript; use an anonymised mirror, and release the public repository after acceptance.

## Cluster logs
`results/cluster_logs/` holds the raw output of `src/cluster/pwp.c` for the eleven larger fields of the paper: 3^13, 5^7, 5^8, 5^9, 7^6, 7^7, 11^5, 13^5, 17^4, 19^4, 23^4. Their class counts sum to 767,318 and they contain 45 APN classes, all matched to published families (d=525843 over F_(5^9) as the inverse of (5^7+1)/2). The 24 small fields total 55,218 classes and 67 APN classes; together 112 APN classes, of which 111 are matched and one (d=14 over F_(5^3)) is a known sporadic case. `other_small_fields/` has the logs of the remaining small fields of the same program. `beyond_paper/` has runs not used in the paper: 11^6 finished, 7^8 was still running when the repository was assembled and its log is incomplete.
