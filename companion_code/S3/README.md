# Paired tumor and adjacent tissue analysis

This supplement reproduces the secondary SMC (GSE132465) and Pelka (GSE178341) analyses. Each input row is one source-annotated endothelial cell or fibroblast. Pelka includes unsorted specimens. Counts and total library depth are integers from the public gene-count matrices. Normal denotes the source study's adjacent non-tumor tissue. Sample identifiers and subtype names are retained from the depositing investigators.

## Reproduce the estimates

From a fresh extraction of this ZIP, change into the directory containing analyze.py. In a Python environment with NumPy, pandas and SciPy, run:

```text
python analyze.py
python subtypes.py
```

Both commands use paths relative to the scripts. They regenerate the delimited tables in tables/. Tested versions were Python 3.12.14, NumPy 2.4.6, pandas 2.3.3 and SciPy 1.17.1. To compare with the archived tables, retain a separate extraction of the unmodified ZIP.

- counts_by_tissue.csv reports the cell count, ACKR3 and total UMI counts, expected detection and relative abundance by patient, chemistry, tissue and lineage. Threshold 0 is observed detection without depth standardization. At positive thresholds the detection unit is expected percentage at the indicated UMI depth.
- pair_eligibility.csv records eligible and ineligible tissue pairs. A missing side or too few cells makes the pair ineligible. patient_effects.csv first averages over eligible matched chemistries. Each person receives one weight per cohort, lineage and depth.
- summary.csv reports the mean tumor-minus-adjacent contrast, percentile patient-bootstrap interval (20,000 iterations), direction counts and leave-one-out means. At depth 2,000, detection uses a two-sided exact sign test with Benjamini–Hochberg adjustment across four comparisons. Counts per 10,000 total UMIs and alternative depths are descriptive.
- endothelial_subtype_weights.csv, endothelial_subtype_coverage.csv and endothelial_subtype_patient_effects.csv record the common-subtype weights, fraction of cells retained on each side, and changes in patient contrasts. The weights use subtypes represented by at least five cells on each side in a chemistry-matched patient stratum. The full-lineage comparison in the last file uses the same eligible patients and chemistries as the subtype comparison.

## Regenerate the cell extracts from the source deposits

Use the file names and hashes in each cohort's source JSON to locate the author-deposited files. SMC requires the raw UMI text matrix and its cell annotations. Pelka requires the sparse count HDF5 and both cell-level metadata files. For each command below, provide the directory containing the corresponding downloaded source files. h5py 3.16.0 is required for source extraction. Pelka's shuffled HDF5 chunks require approximately 4 GiB of temporary disk space. Use a writable scratch directory with sufficient free space.

```text
python extract.py GSE132465 PATH_TO_SMC_SOURCE .
python extract.py GSE178341 PATH_TO_PELKA_SOURCE . --scratch PATH_TO_SCRATCH
```

Source deposits: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132465 and https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE178341.
