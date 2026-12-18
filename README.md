# AML-MR defined only by myelodysplasia-related gene mutations (AML-MRG) versus AML-MRC

Analysis code for the manuscript "Not all AML-MR are alike: AML-MR defined only by
myelodysplasia-related gene mutations is a prognostically distinct entity, a real-world
analysis from the German SAL group".

## What is here

| File | Purpose |
|---|---|
| `analyse_cpx351_stm_biology_full.qmd` | Full analysis report (Quarto). Builds the cohort, derives all variables and runs every analysis. |
| `Manuskript/analysis/make_manuscript_outputs.R` | Runs the report code unchanged and writes every number, table and figure used in the manuscript and the Supplementary Appendix. |

In the code the two study groups are called `STM-only` (AML-MRG in the manuscript) and
`sAML/AML-MRC` (AML-MRC in the manuscript).

## Data

The repository contains code only. The clinical dataset
(`cpx351_final_merged_dataset_clean.xlsx`) holds individual patient data from the Study
Alliance Leukemia (SAL) registry and cannot be shared publicly because of data protection
regulations. De-identified data are available from the corresponding authors upon
reasonable request.

## How to run

1. Place `cpx351_final_merged_dataset_clean.xlsx` in the repository root.
2. From the repository root run:

```bash
Rscript Manuskript/analysis/make_manuscript_outputs.R
```

The script writes `Manuskript/numbers.csv` (every value quoted in the text),
`Manuskript/tables/` (Tables 1, 2 and S1 to S4 as CSV), `Manuskript/figures/`
(Figures 1 to 4 and S1 to S3 as PNG and PDF) and `Manuskript/Supplementary_Appendix.docx`.

## Requirements

R 4.3 or later with the packages tidyverse, readxl, survival, survminer, gtsummary, gt,
flextable, officer, cmprsk, tidycmprsk, ggsurvfit, gridExtra, patchwork, broom, knitr and ragg.
The analysis was run with R 4.5.2.
