# UK Biobank RAP Workflow

## Access requirement

All UK Biobank scripts require access to the **UK Biobank Research Analysis Platform (RAP)** and controlled-access data. Extracted phenotype files, Olink values, and regression outputs are **not committed to this repository**.

---

## Field categories

| Category | Purpose |
|---|---|
| `eid` | Participant identifier |
| Sex, age at recruitment | Demographic covariates |
| Dates of first and most recent COVID-19 | COVID-19 history |
| Category 160 symptom fields (28 pairs) | Symptom present, and its duration |
| Olink NPX protein fields | Proteomic measurements |
| p30900 (number of proteins measured) | Finding participants with Olink data; printed summaries |
| p30901 (plate), p30902 (well) | Technical fields; printed summaries only |
| ICD-10/ICD-9 diagnoses, antibody result, COVID-19 test records | Checked for availability only; not used to define groups |

---

## Group definitions

A symptom qualifies when it is **currently present** and its **duration is category 3 or 4** (4–12 weeks or >12 weeks). The 28 field pairs are combined into 21 WHO-style symptom flags.

| Group | COVID-19 date recorded | Qualifying symptoms |
|---|---|---|
| Healthy | No | Not considered |
| COVID_no_LC | Yes | None |
| LC_Neuro | Yes | At least one neurological |
| LC_NonNeuro | Yes | At least one, none neurological |

Neurological flags: cognitive dysfunction, headache, and pins and needles.

---

## Workflow scripts

```
scripts/ukbb/
├── 00_list_fields.sh                 # List available dataset fields
├── 01_extract_olink_participants.sh  # Find participants with Olink data
├── 02_build_field_lists.sh           # Build field lists for extraction
├── 03_generate_sql.sh                # Generate phenotype and Olink SQL with dx
├── 04_merge_pheno_olink.py           # Join phenotype and Olink tables in Spark
├── 05_define_groups.py               # Build symptom flags and assign groups
└── 06_run_logistic_regression.py     # Per-protein logistic regression
```

---

## Regression model

```
outcome ~ protein + age + sex
```

Benjamini-Hochberg correction is applied within each comparison. The output columns and coding direction differ from the pediatric tables; see [qc_and_modeling.md](qc_and_modeling.md).

---

## Current status

Paused in spring 2026, when platform access was suspended. The code is complete through association testing, but the analysis was not finalized, so no results are reported here.
