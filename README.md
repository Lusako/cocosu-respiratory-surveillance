# CoCoSu: respiratory virus surveillance in Blantyre, Malawi

Data, analysis code and outputs for the manuscript *CoCoSu_Manuscript_v9* (respiratory virus detection,
seasonality, age patterns, symptom associations and co-detection among 7,284 symptomatic participants
recruited at five primary healthcare facilities, August 2021 to February 2025).

Everything in the manuscript's tables, figures and quoted statistics is produced by the scripts here.
Nothing that writes the Word documents is included.

## Quick start

```bash
pip install -r requirements.txt
bash run_all.sh                       # about 1-2 minutes
COCOSU_NPERM=100000 bash run_all.sh   # 100,000-permutation check of the co-detection tests
```

Outputs are written to `outputs/tables` (CSV), `outputs/figures` (PNG, 300 dpi) and `outputs/stats` (logs, JSON, full result tables).

## Layout

| Path | Content |
|---|---|
| `data/cocosu_analysis_dataset.csv` | De-identified analysis dataset: one row per enrolled participant (7,354 rows; the 7,284 with at least one reported symptom form the analysis cohort). |
| `scripts/00_deidentify_raw_data.py` | Builds the dataset above from the raw REDCap export. Not run by `run_all.sh`; the raw file is not distributed. |
| `scripts/figstyle.py` | All figure drawing, so every figure shares the v9 style. |
| `scripts/common.py` | Cohort definition, consensus ARI classification, virus flags, Wilson CIs, BH and Holm corrections, Firth regression. |
| `scripts/01_tables1_2_fig1_fig2.py` | Table 1, Table 2, Figure 1, Figure 2 |
| `scripts/02_seasonality.py` | Table 3, Table S1, Table S2, Figure 3, Figures S1 and S2 |
| `scripts/03_age_patterns.py` | Table 4, Figure 4 |
| `scripts/04_symptom_associations.py` | Table 5, Figure 5 (110 Firth models) |
| `scripts/05_codetection.py` | Table 6, Table 7, Figure 6, Figure 7, age-group tests |
| `scripts/06_vaccination_hiv.py` | Table S4, Table S5 |
| `scripts/07_source_data_workbook.py` | Bundles every table and every figure's source data into `outputs/Source_data.xlsx`. |
| `outputs/source_data/` | One CSV per figure with the plotted values (fitted curves, observed points, CIs, counts) by panel. Tables are in `outputs/tables/`. |
| `outputs/Source_data.xlsx` | One sheet per table and figure, with a Contents sheet. |
| `run_all.sh` | Runs the six analysis scripts in order. |

Table S3 (primer and probe sequences) is reference material, not an analysis output, and is not generated here.

## Key definitions

- Analysis cohort: participants reporting at least one symptom (n = 7,284).
- Virus detected: a Ct value is present (SOP positivity threshold Ct < 40).
- Consensus ARI: at least one of cough, sore throat, shortness of breath/tachypnoea or runny nose with onset 0-14 days before sampling, **and** clinician-recorded suspicion of ARI. Symptomatic non-ARI meets neither criterion; discordant participants (1,776) are excluded from ARI vs non-ARI comparisons only. Change `ONSET_WINDOW_DAYS` in `common.py` to vary the window.
- Temporal analyses use enrolment from 1 January 2022 (7,238 participants).
- Co-detection permutation tests use exact hypergeometric sampling within strata, which is equivalent to permuting one virus's status within the stratum. Seed: `SEED` in `common.py`.

## Reproducibility status against manuscript v9

| Output | Status |
|---|---|
| Tables 1, 2, 4, 7; Table S2 | Reproduce exactly |
| Table 3, Table S1 | Reproduce exactly, except the rhinovirus peak:trough OR (computed 1.1; manuscript 1.0) |
| Table 5 / Figure 5 | Reproduce exactly (20 of 110 significant) |
| Table 6 / Figure 6 | Observed and expected counts reproduce; permutation q-values vary slightly with the random draw, see below |
| Tables S4, S5 | Close but not exact: the original spline settings were not recoverable, so adjusted ORs differ in the second decimal for some viruses |
| Figures | Drawn by `scripts/figstyle.py` to follow the v9 figures (layout, palette, panel order, fonts, axis ranges). Data-driven elements match; smooth curves and CI bands can differ slightly because the original spline and band settings were not recoverable, and Fig. 5 is regenerated rather than copied. They are not pixel-identical |

**Permutation precision.** With 5,000 permutations, q-values near 0.05 are not stable. At 100,000 permutations, SARS-CoV-2 + influenza A within month and age has q = 0.049 and SARS-CoV-2 + bocavirus within month and age has q = 0.049 (manuscript: 0.036 and 0.060). Treat conclusions that rest on these two pairs as borderline.

## Data and privacy

The dataset contains no names, participant or sample IDs, dates of birth, staff PINs or free-text fields; participants carry an arbitrary ID (`P00001`...). It does retain enrolment date, symptom-onset date, exact age, sex and clinic, which together can be indirectly identifying in a small surveillance cohort. Check consent and data-sharing terms (COMREC P.08/20/3099; LSTMREC 21-058) before making the repository public.
