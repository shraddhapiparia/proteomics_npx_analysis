# Analysis Overview

## Study purpose

This project asks whether children with Long COVID and neurological symptoms (LC_Neuro) have a different plasma inflammatory protein profile from children with Long COVID without them (LC_NonNeuro). A separate PySpark workflow applies a similar contrast to adults in UK Biobank.

---

## Pediatric comparisons

LC_Neuro is always the test group (outcome = 1).

| Reference group | Setting | NPX used | Role |
|---|---|---|---|
| LC_NonNeuro_strict | Same center | Uncorrected | **Primary** |
| LC_NonNeuro_expanded (strict + CACTUS) | Cross-center | ComBat; uncorrected also run | Exploratory |
| CACTUS (acute COVID-19 / MIS-C) | Cross-center | ComBat; uncorrected also run | Exploratory |
| Healthy | Cross-center | ComBat; uncorrected also run | Exploratory |

All Long COVID participants were recruited at one center; CACTUS participants and healthy controls were recruited at another. Center and disease therefore cannot be separated in any cross-center comparison. See [cohort_definitions.md](cohort_definitions.md).

---

## Models

- **Main model:** per-protein logistic regression adjusted for age and sex.
- **Primary-comparison sensitivity analyses:** Firth regression, a Freedman–Lane permutation test, and FGF21 models adjusted for fatigue or symptom burden.
- **Cross-center sensitivity analyses:** Firth regression on ComBat NPX, a CACTUS indicator, total-abundance adjustment (uncorrected LC_Neuro vs Healthy only), separate acute COVID-19 and MIS-C comparisons, and a ComBat refit that keeps the outlier.
- **Discrimination:** repeated cross-validation with protein selection inside each training fold.

Benjamini-Hochberg correction is applied within each comparison over evaluable proteins. See [qc_and_modeling.md](qc_and_modeling.md).

---

## UK Biobank

The workflow compares Healthy vs LC_Neuro, Healthy vs LC_NonNeuro, and LC_Neuro vs LC_NonNeuro. It has no strict or expanded version. No UK Biobank results are reported in this repository. See [ukbb_rap_workflow.md](ukbb_rap_workflow.md).

---

## Earlier PPI work

`scripts/downstream/` holds earlier protein-protein interaction scripts. They are not part of the current workflow.

---

## Key documentation

| Doc | Contents |
|---|---|
| [cohort_definitions.md](cohort_definitions.md) | Group definitions for both cohorts |
| [qc_and_modeling.md](qc_and_modeling.md) | QC steps, model formulas, missing-value handling, output columns |
| [pediatric_analysis_notes.md](pediatric_analysis_notes.md) | Center confounding, covariates, evaluability |
| [ukbb_rap_workflow.md](ukbb_rap_workflow.md) | UK Biobank fields, group logic and scripts |
| [Pediatric script README](../scripts/pediatric/README.md) | Stages, inputs and outputs |
