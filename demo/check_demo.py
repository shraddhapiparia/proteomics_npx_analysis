"""Check that the pipeline recovered what make_synthetic_data.py planted."""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

from make_synthetic_data import CONSTANT, PLANTED

out = Path(sys.argv[1])
with_r = "--with-r" in sys.argv
failures = []


def check(label: str, passed: bool, detail: str = "") -> None:
    print(f"  [{'pass' if passed else 'FAIL'}] {label}{'  ' + detail if detail else ''}")
    if not passed:
        failures.append(label)


print("\nChecks against the planted truth")
res = pd.read_csv(out / "regression_LC_NonNeuro_strict_vs_LC_Neuro_age_sex_adjusted.tsv",
                  sep="\t").set_index("protein")
perm = pd.read_csv(out / "permutation_lc_neuro_strict_raw_npx.tsv", sep="\t").set_index("protein")

for protein, effect in PLANTED.items():
    row = res.loc[protein]
    check(f"{protein}: planted {'increase' if effect > 0 else 'decrease'} recovered",
          row["p_value"] < 0.05 and (row["beta"] > 0) == (effect > 0),
          f"p = {row['p_value']:.4f}, permutation p = {perm.loc[protein, 'p_perm']:.4f}")
check("constant proteins are non-evaluable (regression and permutation)",
      not res.loc[CONSTANT, "evaluable"].any() and not perm.loc[CONSTANT, "evaluable"].any(),
      ", ".join(CONSTANT))
check("constant proteins never reach p < 0.05",
      not (res.loc[CONSTANT, "p_value"] < 0.05).any(), ", ".join(CONSTANT))

expanded = pd.read_csv(
    out / "regression_LC_NonNeuro_expanded_vs_LC_Neuro_age_sex_adjusted.tsv", sep="\t")
check("outlier removed before regression", int(expanded["n"].max()) == 16 + 76,
      f"largest n = {int(expanded['n'].max())} (16 + 76)")

if with_r:
    pmv = pd.read_csv(out / "permanova_combat_diagnostic_summary.tsv", sep="\t")
    site = pmv[pmv["contrast"] == "site_pooled"].set_index("stage")["R2"]
    check("ComBat reduced variance explained by center", site["post_combat"] < site["pre_combat"],
          f"PERMANOVA R2 {site['pre_combat']:.3f} -> {site['post_combat']:.3f}")
    check("Firth estimates written (4 proteins x 3 comparisons)",
          len(pd.read_csv(out / "firth_candidate_sensitivity.tsv", sep="\t")) == 12)

auc = pd.read_csv(out / "auc" / "model_performance.tsv", sep="\t")
check("cross-validated AUC table written", len(auc) > 0)

print("\nDemo passed." if not failures else f"\nDemo FAILED: {len(failures)} check(s).")
sys.exit(bool(failures))
