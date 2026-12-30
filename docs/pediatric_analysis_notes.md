# Pediatric Analysis Notes

## Center confounding (critical caveat)

All 34 Long COVID participants were recruited at one center. All healthy controls (n = 19) and all CACTUS participants (acute COVID-19 / MIS-C, n = 59) were recruited at another. Clinical group is therefore **fully confounded with center** in every comparison that uses Healthy, CACTUS or LC_NonNeuro_expanded as the reference.

Protein differences in those comparisons may reflect center-level technical or demographic effects rather than disease biology. ComBat (batch = center, LC_Neuro status protected) reduces center structure but cannot prove that biology was preserved, so these comparisons are exploratory.

Only **LC_Neuro vs LC_NonNeuro_strict** is unaffected, because both groups come from the same center. It is the primary comparison and uses uncorrected NPX.

---

## Sample composition

| Group | Definition | n |
|---|---|---|
| Healthy | Sample ID starts with `HC` | 19 |
| LC_Neuro | Phenotype `Group` = LC, `NEURO` = 1 | 16 |
| LC_NonNeuro_strict | Phenotype `Group` = LC, `NEURO` not 1 | 18 |
| CACTUS | Acute COVID-19 or MIS-C | 59 (58 after outlier exclusion) |

---

## Covariates by comparison

| Comparison (LC_Neuro vs) | Setting | Covariates | Additional models |
|---|---|---|---|
| LC_NonNeuro_strict | Same center | age, sex | Firth; permutation; FGF21 + fatigue; FGF21 + non-neurological symptom burden |
| LC_NonNeuro_expanded | Cross-center | age, sex | + CACTUS indicator; Firth; outlier retained |
| CACTUS | Cross-center | age, sex | Acute COVID-19 and MIS-C separately, for the four candidates |
| Healthy | Cross-center | age, sex | + total abundance (uncorrected NPX); Firth |

Most stages use age derived from dates. The permutation stage and the separate acute COVID-19 / MIS-C stage use the provided age for Long COVID participants. See [qc_and_modeling.md](qc_and_modeling.md).

---

## Evaluability

A protein is evaluable when its model converges without warnings and gives a finite estimate and p-value. Non-evaluable proteins do not count towards the Benjamini-Hochberg correction.

| Comparison (LC_Neuro vs) | NPX | Evaluable of 87 | Non-evaluable |
|---|---|---|---|
| LC_NonNeuro_strict | Uncorrected | 82 | ARTN, FGF23, IL20, IL22RA1, IL2RB |
| LC_NonNeuro_expanded | ComBat | 87 | none |
| Healthy | ComBat | 86 | IL22RA1 |
| CACTUS | ComBat | 87 | none |

The permutation test uses a linear model, so its rule differs: it excludes only proteins with no NPX variation among Long COVID participants (ARTN and IL22RA1), leaving 85.

---

## LC_Neuro vs LC_NonNeuro_strict: effect of age and sex adjustment

Adding age and sex as covariates changed the number of nominally significant proteins from 2 (FGF21, IL17C) to 4 (FGF21, IL17C, TNFRSF11B, CCL2). This reflects **precision improvement, not confounding removal**: age does not differ significantly between subtypes (p = 0.465), but it correlates with TNFRSF11B (r = −0.38, p = 0.027) and CCL2 (r = +0.32, p = 0.063), adding residual noise in the unadjusted model.

| Protein | Uni β | Uni p | Age+sex β | Age+sex p | Covariate sensitivity |
|---|---|---|---|---|---|
| FGF21 | +0.97 | 0.009 | +1.11 | 0.010 | Low — nominal in both models |
| IL17C | +1.33 | 0.040 | +1.31 | 0.050 | Low — nominal in both models |
| TNFRSF11B | +1.37 | 0.087 | +2.00 | 0.035 | High — nominal only after adjustment; \|β\| +46% |
| CCL2 | −0.45 | 0.058 | −0.61 | 0.027 | High — nominal only after adjustment; \|β\| +35% |

No protein is significant after Benjamini-Hochberg correction.
