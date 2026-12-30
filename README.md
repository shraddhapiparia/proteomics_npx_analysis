# Plasma proteomics of neurological Long COVID

**Do children with Long COVID and neurological symptoms have a different inflammatory protein profile from children with Long COVID who do not?**

This repository holds the analysis code for that question: a pediatric study of 87 plasma proteins in 111 children, and a PySpark workflow that carries the same phenotype contrast into UK Biobank adults.

> **Status:** manuscript in revision. The results are exploratory: no protein survived multiple-testing correction in the primary comparison.

## Why this question

Headache, brain fog, and concentration, mood and sleep problems are among the most disabling features of pediatric Long COVID, yet no laboratory test identifies this group. Most mechanistic work, on immune dysregulation, barrier disruption and endothelial injury, has been done in adults. The [parent study](#citation) of these cohorts compared Long COVID with other groups. This analysis asks whether there is a signal *within* Long COVID.

## Study design

Plasma was profiled on the Olink Inflammation panel (log2-scale NPX). Of 92 proteins, 87 passed upstream quality control.

| Group | n | Age, mean ± SD | Female | Center (Rome) |
|---|---:|---:|---:|---|
| **LC-Neuro**: Long COVID with ≥ 1 new-onset neurological symptom | 16 | 12.4 ± 3.3 | 69% | Gemelli |
| **LC-NonNeuro**: Long COVID without | 18 | 11.5 ± 3.4 | 67% | Gemelli |
| Acute COVID-19 (31) and MIS-C (27) | 58 | 10.7 ± 4.3 | 36% | Bambino Gesù |
| Healthy controls | 19 | 11.3 ± 3.5 | 26% | Bambino Gesù |

**Recruitment center is completely aligned with clinical group.** Every Long COVID participant came from one hospital and every other participant from another, so no statistical adjustment can separate disease from center in a cross-center contrast. That fact sets the analysis hierarchy:

```mermaid
flowchart TD
    A["112 children x 87 proteins"] --> B["QC: 1 aggregate-NPX outlier removed (n = 111)"]
    B --> C["PRIMARY, same center<br/>LC-Neuro vs LC-NonNeuro<br/>uncorrected NPX"]
    B --> D["ComBat<br/>batch = center"]
    D --> E["EXPLORATORY, cross-center<br/>vs expanded reference, healthy, ACC/MIS-C"]
    C --> F["Firth regression<br/>Freedman-Lane permutation<br/>Cross-validated discrimination"]
    E --> G["Pathway over-representation<br/>gPCA and PERMANOVA diagnostics"]
```

## Statistical choices

| Problem | Choice | Why |
|---|---|---|
| Center and group are confounded | Primary inference stays within one center, on uncorrected NPX | It is the only contrast in which center cannot explain a difference |
| Cross-center context is still useful | ComBat with center as batch and LC-Neuro status protected | Reduces center structure, but cannot prove that biology was preserved, so these results stay exploratory |
| 16 cases, wide intervals | Firth bias-reduced logistic regression as a sensitivity analysis | Limits small-sample bias and separation. It shrank the TNFRSF11B odds ratio against healthy controls from 32.1 to 18.8 |
| Wald p-values are unreliable at n = 34 | Freedman-Lane permutation, 10,000 per protein, adjusted for age and sex | Builds the null distribution from the data while keeping the covariates in the model |
| 87 proteins tested | Benjamini-Hochberg within each comparison, over evaluable proteins | Nominal hits are reported as candidates, not discoveries |
| Selecting and testing on the same children inflates AUC | The protein is chosen inside each training fold; 5-fold CV repeated 200 times | The AUC describes the whole selection procedure, not a protein picked in advance |
| Pathway tests on a targeted panel | The 87 assayed proteins are the background | A whole-genome background would find "inflammation" in any inflammation panel |

## Findings

![Forest plot of odds ratios for four candidate proteins across three comparisons](docs/figures/candidate_forest.png)

- **Four nominal candidates, none significant after correction.** FGF21, IL17C and TNFRSF11B were higher in LC-Neuro and CCL2 was lower (0 of 82 evaluable proteins at q < 0.05; minimum q = 0.74).
- **Permutation agreed at the nominal level.** Empirical p-values were 0.003 (FGF21), 0.020 (CCL2), 0.030 (TNFRSF11B) and 0.036 (IL17C). None survived correction.
- **Three candidates kept their direction across comparisons.** CCL2, IL17C and TNFRSF11B did so against all three reference groups. The groups share the same 16 cases, so this is consistency, not replication.
- **FGF21 did not differ clearly from healthy controls** (OR 1.76, p = 0.084). Its association within Long COVID was largely unchanged after adjusting for fatigue.
- **Discrimination beyond chance was not shown.** Out-of-fold AUC was 0.67 (95% CI 0.47–0.87) for the selected protein, 0.63 (0.43–0.83) with age and sex added, and 0.41 (0.23–0.62) for age and sex alone.

**Interpretation.** The candidates point to metabolic stress (FGF21), epithelial-barrier immunity (IL17C), vascular biology (TNFRSF11B, osteoprotegerin) and monocyte recruitment (CCL2). These are hypotheses for a larger cohort. Cross-sectional plasma cannot show which tissue a protein came from, or whether a difference is a cause or a consequence of symptoms.

**Main limitations.** 16 cases; a symptom-defined phenotype without objective neurocognitive testing; center confounding in every secondary comparison; no plate identifiers or per-sample detection limits; no external pediatric validation cohort.

## Scaling to UK Biobank (PySpark)

The same question, carried into adults: a PySpark workflow on the UK Biobank Research
Analysis Platform, built for the Olink resource of about 53,000 participants and more than
2,900 proteins.

- **Extraction:** shell scripts use the DNAnexus `dx` toolkit to find participants with
  Olink data and generate the phenotype and protein SQL.
- **Join:** Spark merges the phenotype and protein tables and writes Parquet.
- **Phenotyping:** 28 paired "symptom present" and "duration" fields become 21 WHO-style
  symptom flags. These, with COVID-19 history, define the Healthy, COVID without Long COVID,
  LC-Neuro and LC-NonNeuro groups.
- **Association testing:** per-protein logistic regression (statsmodels, after the Spark
  steps) adjusted for age and sex, with BH correction within each comparison.

**Status:** paused in spring 2026, when platform access was suspended. The code is written
through association testing, but the analysis was not finalized, so no results are
reported here.

Neurological status in adults is defined by cognitive dysfunction, headache or pins and
needles. That is close to the pediatric definition, but not identical.

## Try it on synthetic data

Participant data cannot be shared, so the demo generates a synthetic cohort with the same layout and runs the real analysis scripts on it. It takes about a minute.

```bash
git clone https://github.com/shraddhapiparia/proteomics_npx_analysis.git
cd proteomics_npx_analysis

# Python stages
python3.12 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
bash demo/run_demo.sh

# Or everything, including ComBat, Firth and gPCA in R
conda env create -f environment.yml && conda activate npx-long-covid
bash demo/run_demo.sh --with-r
```

The demo plants two protein differences, a center effect and an outlier, then checks that the pipeline handles each one. Its output says nothing about Long COVID. See [demo/README.md](demo/README.md).

## Run the pediatric analysis

This needs the controlled-access files `data/raw/Inflammation_NPX_AgeM.txt` and `data/raw/phenotype.txt`. Using one new directory throughout gives a completely fresh run:

```bash
OUT=results/pediatric/rerun
META=$OUT/harmonized_metadata.tsv

python scripts/pediatric/01_cohort_qc.py --outdir $OUT --metadata_path $META
python scripts/pediatric/02_protein_associations.py --stage primary fgf21 permutation sex \
    --outdir $OUT --metadata $META
python scripts/pediatric/03_crosscenter_analysis.py --outdir $OUT --results_dir $OUT
python scripts/pediatric/02_protein_associations.py --stage firth \
    --outdir $OUT --results_dir $OUT --metadata $META
python scripts/pediatric/04_discrimination.py --meta $META --outdir $OUT/auc_validation_revised
```

The conda environment is the reference. One secondary sensitivity model gives different evaluable proteins under pip; see the [reproducibility note](docs/qc_and_modeling.md#reproducibility-across-environments).

ComBat runs before Firth because the cross-center Firth comparisons use the ComBat matrix. Existing outputs are never overwritten unless you pass `--overwrite`. Pathway enrichment and figures (`05_pathways_figures.py`) also need protein-list files; those, and every stage, are described in the [pediatric README](scripts/pediatric/README.md).

## Repository layout

```text
scripts/pediatric/    five entry points (01–05) and R helpers for ComBat, Firth and gPCA
scripts/ukbb/         UK Biobank extraction, phenotyping and regression
scripts/shared/       input/output helpers and the overwrite guard
demo/                 synthetic cohort generator, runner and checks
docs/                 methods notes and README figure
```

## Data availability

Individual-level pediatric data are not distributed here. UK Biobank data are available to approved researchers through UK Biobank. The README figure is drawn from aggregate estimates in [`docs/figures/table2_estimates.tsv`](docs/figures/table2_estimates.tsv).

## Citation

Piparia S, *et al.* Plasma proteomic signatures of neurological involvement in pediatric long COVID. Manuscript in revision.

Parent study: Buonsenso D, Cotugno N, Amodio D, *et al.* Distinct pro-inflammatory/pro-angiogenetic signatures distinguish children with long COVID from controls. *Pediatric Research* 2025;98(3):928–935.

## License

[MIT](LICENSE)
