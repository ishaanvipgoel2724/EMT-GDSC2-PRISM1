# An epithelial–mesenchymal transition expression score and drug response across GDSC2 and PRISM cancer cell lines


[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.XXXXXXX.svg)](https://doi.org/10.5281/zenodo.XXXXXXX)

How consistently does a more mesenchymal-like expression profile accompany lower drug sensitivity? This repository reproduces a retrospective analysis of public cancer cell-line screens. It contains code and numerical checks. Underlying data remain with their providers.

## Findings

| Analysis | Result |
|---|---|
| Coverage | 1,719 scored models, 891 with a Sanger identifier, 717 matched to GDSC2 |
| GDSC2 | 181,742 distinct model–compound pairs, 295 drug identifiers, 286 names |
| Primary models | 108 identifiers with BH-adjusted p < 0.05, including 14 positive and 94 negative slopes |
| Score sensitivity | Mean and median formulations agree in sign for 288 of 295 identifiers |
| Exploratory reference split | None of 278 comparisons passed BH adjustment |
| PRISM MTS010 | Six of seven EGFR signaling compounds matched. Six positive associations passed BH, four after excluding discovery patients |
| PRISM HTS002 | Four passed BH in all eligible models, three after excluding discovery patients |

The EGFR family was selected after discovery. The disjoint MTS010 associations passing adjustment were afatinib, erlotinib, osimertinib and sapitinib. Only afatinib and osimertinib passed in both disjoint screens. Both PRISM analyses reuse the DepMap score. These results offer partial cross-screen support. They cannot establish clinical resistance, causal EMT effects or generalizability to independently profiled patients.

## Reproduce

Use 64-bit Python 3.13 (3.13.18 was used in the verified Colab raw run on 25 December 2026). Python 3.12 was used for the earlier downstream audit. Place the seven unchanged provider files listed in [DATA_PROVENANCE.md](DATA_PROVENANCE.md) under data/raw relative to the project root. The PRISM subdirectory matters. For a separate data root replace the period after --project with its path.

```bash
python3.13 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
MPLBACKEND=Agg OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python analysis.py --project .
```

Copy the exact run directory printed by the program into the following command in place of RUN_DIRECTORY.

```bash
python verify.py RUN_DIRECTORY
```

Successful verification writes verification.txt with **PASS raw**. The raw-to-results Colab execution on 25 December 2026 returned PASS raw and matched the frozen summaries and tables. Check summary.json, verified.json, run_information.json and the tables and figures in that same directory. Each execution creates a new UTC directory in release_runs. A failed or interrupted run can leave a partial directory. Use only runs with the matching verification record. Logs can contain local paths.

The optional --scores argument to analysis.py reads a previously scored table for downstream auditing. It bypasses expression reconstruction and gives only PASS scores. For comparison with an existing archive, add --archive PATH_TO_PRIOR_TABLES to verify.py. The standard raw route needs no prior results. The pinned input checks are specific to this study. Investigate mismatches before changing expectations. Rounded fingerprints in expected.json use sorted keys and seven significant figures. They are regression tests, not statistical validation. Very small numerical differences near a rounding boundary may require direct table comparison.

## Methods and outputs

- **analysis.py** selects one default profile per ModelID, requires all 14 markers and uses sample SD across the full scored cohort. The score is mean mesenchymal z minus mean epithelial z. See the source for the marker lists. The primary response is the supplied within-drug GDSC2 log IC50 Z score.
- **05** contains two-sided high versus low Mann–Whitney tests with at least 15 models per group. Percentile bootstrap intervals describe mean differences. **06** contains continuous slopes from OLS with lineage intercepts and HC3 errors. A lineage needs five observations per compound, and a fit needs 50 models and two lineages. Higher Z implies lower relative sensitivity.
- **07** summarizes the source annotations descriptively. **08** compares response in EMT-high models split by osimertinib Z > 0 versus Z ≤ 0. This is exploratory. **09** repeats the continuous models with median aggregation. BH adjustment is separate for each test family.
- **prism.py** checks STR and finite AUC, aggregates model replicates by median, retains one model per PatientID and applies the same minimum coverage rules after patient exclusions. AUC is standardized within each analysis using population SD. Six-test BH families are defined by screen and subset. q_all24 covers both screens and subsets jointly. See prism_mapping.csv and prism.csv.
- **display_results.py** creates discovery.png and cross_screen.png, the two manuscript figures. Other diagnostic plots are for review. **verify.py** checks counts and selected numeric columns, optionally comparing archived tables directly.

## Data sources and attribution

- Broad DepMap (2026), [DepMap Public 26Q1](https://forum.depmap.org/t/announcing-the-26q1-release/4606) for expression and Model.csv. [Portal](https://depmap.org/portal/) and [program citation](https://doi.org/10.1038/s41568-024-00763-x).
- Wellcome Sanger Institute / GDSC Programme (2023), [GDSC2 release 8.5, fitted dose-response data (27 October 2023)](https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/GDSC2_fitted_dose_response_27Oct23.xlsx). Underlying data attributed to Genome Research Limited. [Data-use policy](https://depmap.sanger.ac.uk/documentation/data-usage-policy/). [Iorio et al.](https://doi.org/10.1016/j.cell.2016.06.017).
- Broad DepMap et al. (2022), [PRISM Repurposing 20Q2 Dataset, v1](https://doi.org/10.6084/m9.figshare.20564034.v1), secondary-screen files. [Provider downloads](https://depmap.org/repurposing/) and [Corsello et al.](https://doi.org/10.1038/s43018-019-0018-6).

The releases were confirmed by the author. Original access dates were not recorded. The provenance file records the Drive creation dates, exact files, hashes, provider credits and source-specific terms. Obtain the inputs from their providers. No raw or altered provider datasets are distributed by this repository.

## Interpretation and reuse

Group matching rates were 26.5% for high, 44.1% for middle and 52.1% for low. Lineage adjustment does not remove all confounding. Some compound names have multiple IDs. The screen subsets overlap, and effect sizes are on different scales. The pathway comparison is descriptive. A preliminary five-name PRISM analysis was superseded after alias review. The current analysis is exploratory and was not preregistered.

Use the version tag and commit hash when reporting results. Cite the source datasets and original studies listed in [DATA_PROVENANCE.md](DATA_PROVENANCE.md). This repository grants no rights to third-party data. 

## Citation and release status

If you use this software in your work, please cite it using the metadata in CITATION.cff. Version 1.0.0 was released in 2026-12-30. Thank you. 
Source datasets: The underlying datasets retain their original terms of use; this repository does not redistribute them.
Software license: Use of this software requires the author’s separate approval. See LICENSE for full details.

## Research Manuscript

**An epithelial–mesenchymal transition expression score and drug response across GDSC2 and PRISM cancer cell lines**

Author: Ishaanvi Goel

Read the full preprint manuscript on Zenodo: https://doi.org/10.5281/zenodo.25819497

**DOI:** doi.org/10.5281/zenodo.25819497 

Thank you!
