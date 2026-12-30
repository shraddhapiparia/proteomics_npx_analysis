# Cohort Definitions

## Pediatric cohort

| Property | Value |
|---|---|
| Samples | 112 (111 after excluding one outlier) |
| Healthy controls | 19 |
| LC_Neuro | 16 |
| LC_NonNeuro_strict | 18 |
| CACTUS (acute COVID-19 / MIS-C) | 59 (58 after excluding the outlier) |
| Panel | Olink Inflammation; 87 of 92 proteins passed upstream quality control |
| Values | NPX (log2 scale, pre-normalized) |

**Group definitions** (`assign_groups` in `scripts/pediatric/cohort.py`):

- **LC_Neuro:** phenotype `Group` = LC and `NEURO` = 1 (neurocognitive symptoms: headache, brain fog, difficulty concentrating, unusual behavior, unusual memory problems)
- **LC_NonNeuro_strict:** phenotype `Group` = LC and `NEURO` not equal to 1
- **CACTUS:** children with acute COVID-19 or MIS-C. **These participants do not have Long COVID.** The separate acute COVID-19 and MIS-C comparisons use the phenotype `Group` values `SARS-COV2` and `MIS-C`.
- **LC_NonNeuro_expanded:** LC_NonNeuro_strict + CACTUS. This is a broader, mixed COVID-19-related reference group, not a Long COVID subgroup.
- **Healthy:** sample ID starts with `HC`

**Outlier rule:** samples with |z| > 3 on total abundance, calculated over all 112 samples, are excluded from the regressions. This removes one acute COVID-19 / MIS-C participant. The `outlier_retained` stage is the exception: it keeps that sample, refits ComBat on all 112 samples, and repeats the expanded comparison.

**Age:** derived for every participant from date of birth and collection date, and compared with the provided age for Long COVID participants. Two stages use the provided age for Long COVID participants instead. See [qc_and_modeling.md](qc_and_modeling.md).

**Center confounding:** all Long COVID participants came from one center, and all healthy and CACTUS participants from another. Comparisons with Healthy, CACTUS or LC_NonNeuro_expanded are therefore cross-center. Only LC_Neuro vs LC_NonNeuro_strict is within one center. See [pediatric_analysis_notes.md](pediatric_analysis_notes.md).

---

## UK Biobank cohort

The UK Biobank cohort consists of adults. The scripts require access to the **UK Biobank Research Analysis Platform (RAP)**; outputs are not committed to this repository.

**Groups** (`scripts/ukbb/05_define_groups.py`):

| Group | Definition |
|---|---|
| Healthy | No recorded COVID-19 date |
| COVID_no_LC | A recorded COVID-19 date and no qualifying symptom |
| LC_Neuro | A recorded COVID-19 date and at least one qualifying neurological symptom |
| LC_NonNeuro | A recorded COVID-19 date and qualifying symptoms, none neurological |

A symptom qualifies when it is currently present **and** its duration is category 3 (4–12 weeks) or 4 (>12 weeks).

**Neurological symptoms:** cognitive dysfunction, headache, or pins and needles.

**Caveats:**
- UK Biobank is an adult cohort; biology may differ from pediatric Long COVID.
- The adult neurological definition is close to the pediatric one, but not identical.
- Group definitions are sensitive to the exact fields and logic used. The grouping code is versioned in this repository.
