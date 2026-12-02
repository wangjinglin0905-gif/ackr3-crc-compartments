# ACKR3 in human colorectal cancer

Extract S1_Data.zip, S2_Data.zip and S1_Code.zip into the same empty directory. Keep the top-level directories S1_Data, S2_Data and code. All commands below are run from that directory. The scripts use local data and operate offline.

## Reproduce Figs 1–2 and the S1 Text matching figure

Install the Python packages specified in requirements.txt in a Python 3.12 environment. Run:

    python code/plot_single_cell.py
    python code/plot_spatial.py

Figures/Fig1, Fig2 and Fibroblast_matching are written in PNG and TIFF. Fig 1 displays differences in percentage points (the tables store fractions). The S1 Text matching figure displays differences in the mean of the iCAF panel genes' CP10K. In Fig 2, section CP10K is the sum of target counts divided by all counts in the region × 10,000. Fig 2f–g use equal weights for sections within patients and for patients within the cohort.

## Recalculate the estimates

    python code/run_single_cell.py --out replay/sc
    python code/run_spatial.py --input PATH_TO_ZENODO_7760264 --out replay/visium
    python code/run_hd.py --geo PATH_TO_GSE280315 --annotation PATH_TO_8um_squares_annotation.csv --out replay/hd

The single-cell command starts with the released count extracts of the three analyzed compartments in S1_Data/cells. Use sample_inclusion.csv to recover counts for the full tissue subset including excluded cell classes. The inputs include GSE144735 tumor cores and, separately, borders. In the extract, state genes are supplied for fibroblasts; blank state counts in other compartments are unavailable by design. This package does not process sequencing reads. Original studies and accessions are identified in the manuscript. The scripts report exact two-sided sign tests, 10,000 patient bootstrap estimates (seed 20261010) and BH corrections within each three-comparison family.

For the external Visium analysis, download Pathology_SpotAnnotations.zip and all 14 section ZIPs named in S2_Data/verified_input_manifest.csv from https://doi.org/10.5281/zenodo.7760264. Keep each ZIP intact. The script checks file hashes, joins all matrix barcodes to native labels and positions, checks extracted target counts against the original CSC arrays, applies the published label mapping, and writes all section and patient tables. It also exports the first eligible H&E, source scale factors and registered spot data. Patient bootstrap seed: 20261121. For Visium HD, obtain the filtered feature matrix H5, Metadata.parquet.gz and tissue_positions.parquet.gz for P1CRC, P2CRC and P5CRC from https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE280315 and the P2 pathology annotation table from https://doi.org/10.5281/zenodo.11402686. The three molecular region groups and P2 histology table are rebuilt directly from molecules, library sizes and source labels.

To plot freshly regenerated values, work in a second copy of the extracted package and replace the corresponding S1_Data or S2_Data CSVs with the files of the same names in replay/sc, replay/visium and replay/hd. Retain supporting files such as the mappings and panel membership. Re-run both figure commands.

## Exploratory networks

S1_Data/network contains the per-gene ranks for every setting, donor/context checks, control results, and the frozen 1,000-gene inputs (full-library CPM and cell metadata). The source matrices and metadata are from GSE132465 and GSE178341. The code retains the source scTenifoldNet 1.4.3 and scTenifoldKnk 2.0.0 analysis used in the earlier computation. To refit the optional networks, install these R packages, Matrix and RhpcBLASctl, then run:

    Rscript code/run_network.R S1_Data/network

The script writes intermediate networks and results inside that directory. Run it in a working copy. It reuses completed settings; use a new extraction when performing a clean refit. Main figures do not depend on the network fit.

## Image credit

The supplied H&E and source pathology labels for SN048_A121573_Rep1 were released by Alberto Valdeolivas (Zenodo record 7760264, CC BY 4.0). Fig 2a–c crops and resizes the original field, adds a scale bar and overlays original pathology classes and measured counts. The image is not synthetic. See https://zenodo.org/records/7760264 and https://creativecommons.org/licenses/by/4.0/.

See public_data_access.md for NCBI metadata, file directories and spatial dataset records.
