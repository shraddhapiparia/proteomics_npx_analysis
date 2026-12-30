# QC and Modeling

## Pediatric QC

NPX values were provided pre-normalized (log2 scale); 87 of 92 proteins passed upstream quality control. `01_cohort_qc.py` reports missingness by protein and group, age checks, demographics, sampling timepoints and total-abundance outliers. No protein is removed at this step. Proteins that cannot be modeled are marked non-evaluable in each comparison.

**`total_abundance`:** the sum of a sample's NPX values across all 87 proteins, ignoring missing values. It is used for the outlier rule and as a covariate in one sensitivity model.

**Outlier rule:** samples with |z| > 3 on `total_abundance`, calculated over all 112 samples, are excluded from the regressions. This removes one acute COVID-19 / MIS-C participant. That sample stays in the QC and demographics tables, and in the `outlier_retained` stage, which keeps it and refits ComBat on all 112 samples.

**Missing values:** three proteins have sparse missingness (IL17C: 1, TSLP: 2, ARTN: 1; out of 112). Models drop missing rows separately for each protein. ComBat needs complete data, so missing cells are filled with the protein mean for ComBat only and then set back to missing.

---

## Age

`cohort.py` derives `harmonized_age` as (collection date − date of birth) / 365.25 for every participant:

- Long COVID dates are read as day/month/year first; some collection dates fall back to month/day/year.
- Healthy and CACTUS dates are read as month/day/year.
- A participant is flagged if a date is missing or ambiguous, if derived and provided ages differ by more than 0.1 years (Long COVID), or if derived age is outside 2–21 years (Healthy and CACTUS).

**Which age each stage uses**

| Stage | Age |
|---|---|
| Main regressions, Firth, FGF21, sex check, discrimination | Derived from dates |
| Permutation (`permutation`) | Provided `Age` column (Long COVID only) |
| Acute COVID-19 and MIS-C separately (`acc_misc`) | Provided `Age` for Long COVID; derived from dates for acute COVID-19 and MIS-C |

The age QC table contains dates of birth. It is participant-level data and must not be shared.

---

## Pediatric models

### Main model

```
outcome ~ protein + harmonized_age + sex_01
    outcome: 1 = LC_Neuro, 0 = reference group
    sex_01:  1 = female, 0 = male
    positive beta → higher NPX in LC_Neuro
```

The reference group is LC_NonNeuro_strict (primary; uncorrected NPX), LC_NonNeuro_expanded, CACTUS or Healthy (cross-center; ComBat NPX, with uncorrected versions also run).

### Sensitivity models

- **Total abundance:** LC_Neuro vs Healthy on uncorrected NPX, with `total_abundance` added.
- **CACTUS indicator:** the expanded comparison with an indicator for CACTUS participants.
- **Firth regression:** the four candidate proteins.
- **Permutation:** linear model `NPX ~ age + sex + group` in the 34 Long COVID participants, Freedman–Lane, 10,000 permutations.
- **Acute COVID-19 and MIS-C separately:** the four candidates on ComBat NPX.

The permutation and `acc_misc` stages code sex as 0 = female, 1 = male. This does not affect the protein estimates.

### Multiple testing

Benjamini-Hochberg within each comparison, over **evaluable** proteins only: those with a p-value, a finite beta and no fit warning. The permutation stage corrects over the 85 proteins that vary among Long COVID participants. `acc_misc` corrects over the four candidates within each comparison.

### Reproducibility across environments

`environment.yml` (conda) is the reference environment. It and `requirements.txt` (pip) give the same evaluable proteins and matching q-values in the primary comparison and the three main ComBat comparisons.

The CACTUS-indicator model, a secondary sensitivity analysis, is the exception. Whether some proteins count as evaluable depends on the environment, and this also changes the q-values:

| CACTUS-indicator model | conda (reference) | pip |
|---|---|---|
| Uncorrected NPX | 10 evaluable | 12 evaluable |
| ComBat NPX | 13 evaluable | 15 evaluable |

On uncorrected NPX, FGF21 is evaluable, with nominal p < 0.05, only in the pip environment. Proteins evaluable in both environments have matching p-values, and none is significant after correction in either. Use the conda results for this model.

### Output columns (main regressions)

```
protein, comparison, reference_group, test_group,
beta, OR, CI_lower, CI_upper, p_value, FDR,
n, n_ref, n_test, covariates, fit_warning, evaluable
```

- `beta`: log-odds coefficient for the protein; `OR`: exp(beta)
- `CI_lower`, `CI_upper`: Wald confidence interval on the OR scale
- `FDR`: Benjamini-Hochberg value; missing for non-evaluable proteins
- `fit_warning`: True if the model failed, warned or did not converge

---

## UK Biobank

`05_define_groups.py` reports missingness for the phenotype and technical fields. Technical fields are p30900 (number of proteins measured), p30901 (plate) and p30902 (well). They are not used as covariates.

```
outcome ~ protein + age + sex
```

`06_run_logistic_regression.py` runs Healthy vs LC_Neuro, Healthy vs LC_NonNeuro, and LC_Neuro vs LC_NonNeuro. The second group is coded 1. In the last comparison a positive coefficient therefore means higher NPX in **LC_NonNeuro**, the opposite of the pediatric coding. Proteins with fewer than 50 complete observations or no variation are skipped, and Benjamini-Hochberg correction is applied within each comparison.

Output columns: `comparison, protein, coef, SE, OR, CI_lo, CI_hi, p_value, n, FDR`.
