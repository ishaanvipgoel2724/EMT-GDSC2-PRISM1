# Data provenance

**Release attribution confirmed by the study author on 25 December 2026.** The source descriptions, archive citations and data-use guidance below were reviewed on that date. All seven files' live Google Drive SHA-256 metadata matched the frozen [inputs.json](inputs.json), and the completed Colab run `20261225T182239876343Z` independently hashed the mounted input files and returned `PASS raw`. The hashes identify the exact study inputs. They do not establish an original download date.

## 1. Exact files and access records

Paths below are relative to `data/raw/`. The four PRISM files are stored in `external_validation/prism_secondary/` under that directory. Original provider download dates were not retained. Drive creation dates are recorded as an access-history proxy (UTC), not represented as provider-download timestamps. Source documentation was reviewed on 25 December 2026.

| Input filename | Confirmed source / release | Bytes | Drive file created (UTC) | Original download date |
|---|---|---:|---|---|
| `OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv` | Broad DepMap Public 26Q1 | 305,007,605 | 2026-08-02 | Not recorded |
| `Model.csv` | Broad DepMap Public 26Q1 | 697,455 | 2026-08-02 | Not recorded |
| `GDSC2_fitted_dose_response_27Oct23.xlsx` | GDSC2 release 8.5, 27 Oct 2023 | 22,112,537 | 2026-08-03 | Not recorded |
| `secondary-screen-dose-response-curve-parameters.csv` | PRISM Repurposing Secondary Screen, 20Q2 archive | 264,340,589 | 2026-12-13 | Not recorded |
| `secondary-screen-cell-line-info.csv` | Same PRISM collection | 40,979 | 2026-12-13 | Not recorded |
| `secondary-screen-replicate-collapsed-treatment-info.csv` | Same PRISM collection | 3,788,355 | 2026-12-13 | Not recorded |
| `secondary-screen-readme.txt` | Same PRISM collection | 7,647 | 2026-12-13 | Not recorded |

See [inputs.json](inputs.json) for full SHA-256 checksums for each exact relative path. Preserve the original bytes. The 26Q1 release announcement date (1 April 2026), GDSC2 workbook date (27 October 2023), PRISM MTS010 technical-repeat addition (22 November 2019), and PRISM archive publication date (23 August 2022) are separate from access dates.

## 2. Provider citations and retrieval

### Broad Institute DepMap expression and model metadata

DepMap, Broad (2026). *DepMap Public 26Q1*. Dataset. https://depmap.org/portal/

- [26Q1 release announcement](https://forum.depmap.org/t/announcing-the-26q1-release/4606)
- [DepMap downloads](https://depmap.org/portal/data_page/?tab=allData). Select **DepMap Public 26Q1** and the exact expression and metadata filenames listed above.
- [Program citation] Arafeh R, Shibue T, Dempster JM, et al. The present and future of the Cancer Dependency Map. *Nature Reviews Cancer*. 2025;25:59–73. https://doi.org/10.1038/s41568-024-00763-x

The portal recommends citing the named release and the DepMap program, with a portal link. No 26Q1 release DOI was verified. The expression file provides protein-coding log-transformed TPM profiles. Model.csv supplies model identifiers, Sanger IDs, lineage and patient linkage. The author confirmed both inputs separately.

### Genomics of Drug Sensitivity in Cancer

Wellcome Sanger Institute / GDSC Programme (2023). *GDSC2 fitted dose-response data, release 8.5 (27 October 2023).* Dataset. [Exact archived workbook](https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/GDSC2_fitted_dose_response_27Oct23.xlsx). [Official GDSC downloads](https://cellmodelpassports.sanger.ac.uk/downloads/gdsc). Attribute underlying data to Genome Research Limited.

- Iorio F, Knijnenburg TA, Vis DJ, et al. A landscape of pharmacogenomic interactions in cancer. *Cell*. 2016;166:740–754. https://doi.org/10.1016/j.cell.2016.06.017

This dated workbook is the discovery source. The analysis uses compound-specific standardized log-IC50 response (Z_SCORE) and provider-supplied identifiers and annotations.

### PRISM Repurposing Secondary Screen

Broad DepMap, Corsello S, Kocak M, Golub T (2022). *PRISM Repurposing 20Q2 Dataset*. Figshare, v1. https://doi.org/10.6084/m9.figshare.20564034.v1

- [Provider's PRISM Repurposing downloads](https://depmap.org/repurposing/) lists the four secondary-screen filenames. [Archive record](https://figshare.com/articles/dataset/PRISM_Repurposing_20Q2_Dataset/20564034). The provider also identifies this archive as the counterpart of the portal's secondary-screen collection in its [support notice](https://forum.depmap.org/t/unable-to-download-files-prism-repurposing-secondary-screen/3979).
- Corsello SM, Nagari RT, Spangler RD, et al. Discovering the anti-cancer potential of non-oncology drugs by systematic viability profiling. *Nature Cancer*. 2020;1:235–248. https://doi.org/10.1038/s43018-019-0018-6

The source readme identifies MTS010 as a technical redo preferred when present and HTS002 as a separate screen. MTS010 was added on 22 November 2019 and was outside the original published analysis. The archive and readme provide the screen-specific documentation. Archive file-level checksum equivalence was not independently tested against a new Figshare download. The project inputs are identified by their own frozen SHA-256 checksums.

Identity checks use the NCI entries for [sapitinib / AZD8931](https://www.cancer.gov/publications/dictionaries/cancer-drug/def/sapitinib) and [zorifertinib / AZD3759](https://www.cancer.gov/publications/dictionaries/cancer-drug/def/zorifertinib). The latter had no matched name under the study's rules.

## 3. Data use, attribution and redistribution

Provider policies were reviewed on 25 December 2026. These are source-specific terms. They do not license the project's original code or manuscript.

| Source | Documented guidance | Distribution decision for this project |
|---|---|---|
| DepMap Public 26Q1 | [Broad portal terms](https://depmap.org/portal/?a=page_p_top&m=pc) describe research use, limits on clinical/commercial use, attribution and conditions for rehosting. [Broad's licensing guidance](https://forum.depmap.org/t/license-for-data-found-in-the-depmap-portal/130) describes CC BY 4.0 as the general license for DepMap-generated data, with separate terms for contributed data. The precise 26Q1 item-specific license notices were not retrieved in this review. | Cite Broad and the named release, link to the source, and keep the input files private. Avoid rehosting or assuming a blanket license applies to third-party annotations. |
| GDSC2 release 8.5 | [Current Sanger data-use policy](https://depmap.sanger.ac.uk/documentation/data-usage-policy/) identifies the database license as [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/) and requires attribution to Genome Research Limited with a source link. The historical workbook-specific legal notice could not be accessed. | Academic analysis and source-linking. Do not redistribute the workbook, adapted data or row-level extracts. The code regenerates outputs from authorized downloads. Seek permission for public distribution of any restricted source material. |
| PRISM Repurposing 20Q2 archive | [Figshare archive](https://figshare.com/articles/dataset/PRISM_Repurposing_20Q2_Dataset/20564034) explicitly lists [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The license permits reuse and adaptation with attribution, a license link and identification of changes. Portal-downloaded files may also be subject to portal terms and other rights. | Cite the dataset and paper and label analyses as derived. Supply links instead of rehosting raw inputs. |

The GitHub package contains analysis code, frozen verification metadata, and documentation only. Original source matrices, provider workbooks, cell-level results, and merged records are excluded. Statistical estimates and original figures are computed for academic reporting. The private supplementary tables contain aggregate statistics and some provider annotations. Before posting any supplement, review whether it contains source material whose distribution requires permission. Where rights remain uncertain, distribute only permissible original summary results or let readers regenerate the tables from the code. A code license cannot grant additional rights to third-party data.

Original input files, full audit records and execution logs remain private.
