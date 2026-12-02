# ACKR3 transcripts in colorectal cancer tissue compartments

Version 1.0.0 accompanies *Cellular and histological compartment distribution of ACKR3 transcripts in colorectal cancer*. Pan Sun, Jinglin Wang, Wei Zhu, Yan Zhang, Yao Tang and Juan Yang. [Version DOI](https://doi.org/10.5281/zenodo.24736163) · [GitHub release](https://github.com/wangjinglin0905-gif/ackr3-crc-compartments/releases/tag/v1.0.0)

This archive supports a within-patient comparison of ACKR3 detection in fibroblasts, endothelial cells and epithelial cells, and a test of relative abundance in histologically annotated stroma and tumor. The independent units are patients. The budding and recurrence analyses use separate bulk-expression cohorts.

| Bundle | Contents and entry point |
|---|---|
| S1_Code.zip | Single-cell and spatial scripts, Python requirements, figure code and source accession links. See [RUNBOOK.md](RUNBOOK.md). |
| S1_Data.zip | Compact count extracts, eligible populations, within-patient estimates, fibroblast scores and exploratory network inputs and outputs. |
| S2_Data.zip | Spatial count summaries, pathology mappings, image credit, spot coordinates and source checksums. |
| S3_Data.zip | Paired tumor and adjacent analyses. Extract into a dedicated directory. Its README documents extraction and replay using analyze.py and subtypes.py. |
| S4_Data.zip | Sorted fractions, pathological budding and recurrence analyses. Extract into its own directory. Its README documents the R analysis and the independent Python verification. |

For the main figures, extract S1_Code.zip, S1_Data.zip and S2_Data.zip into the same directory, then follow RUNBOOK.md. The S3 and S4 archives each use their own working directory. The browsable companion_code copies are for inspection. Run those scripts alongside their inputs in the extracted bundle. The [data access index](public_data_access.md) identifies the original studies, including the original spatial inputs needed to repeat matrix extraction. SHA256SUMS lists all five bundles.

The source series are GSE132465, GSE144735, GSE178341, GSE39396, GSE280315, GSE143985 and GSE17536. Spatial source records are [Kiessling et al.](https://doi.org/10.5281/zenodo.11402686) and [Valdeolivas](https://doi.org/10.5281/zenodo.7760264). Public study identifiers and de-identified expression extracts are retained to reproduce patient-level calculations. Numerical units, exclusions and multiplicity families are documented in the archive READMEs and result tables.

## Attribution and reuse

Original code is licensed under [MIT](LICENSE). Original documentation and derived analytical tables are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Source-study materials retain their original terms and attribution. The H&E image and pathology annotations in S2 Data are by Alberto Valdeolivas, Zenodo 7760264, CC BY 4.0. Figure code crops and resizes the image and overlays published coordinates and measured RNA counts. Cite the original studies and this release when reusing the materials.
