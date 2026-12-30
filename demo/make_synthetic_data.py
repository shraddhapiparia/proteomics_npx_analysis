"""
Generate a SYNTHETIC cohort in the layout the pediatric scripts expect.

No participant data are used. Every value is drawn from a random generator;
baselines, spreads, effects and the center shift are invented and were not
estimated from the study. Results produced from these files say nothing about
Long COVID.

What is planted, so that the pipeline has something known to recover:
  * two proteins shifted between LC_Neuro and LC_NonNeuro (PLANTED). They are
    deliberately NOT the study's candidate proteins.
  * a per-protein shift between the two recruitment centers.
  * one high-signal sample, which the |total-abundance z| > 3 rule must remove.
  * two constant proteins, which must never reach nominal significance.
  * four missing NPX cells.

Usage: python demo/make_synthetic_data.py --outdir <dir> [--seed 11]
Writes <dir>/Inflammation_NPX_AgeM.txt and <dir>/phenotype.txt
"""

from __future__ import annotations

import argparse
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np
import pandas as pd

# Gene symbols typical of an 87-protein inflammation panel (labels only).
PROTEINS = """
ADA ARTN AXIN1 BDNF CASP8 CCL2 CCL3 CCL4 CCL7 CCL8 CCL11 CCL13 CCL19 CCL20
CCL23 CCL25 CCL28 CD244 CD274 CD40 CD5 CD6 CD8A CDCP1 CSF1 CST5 CX3CL1 CXCL1
CXCL5 CXCL6 CXCL8 CXCL9 CXCL10 CXCL11 DNER EIF4EBP1 FGF19 FGF21 FGF23 FGF5
FLT3LG GDNF HGF IFNG IL10 IL10RA IL10RB IL12B IL13 IL15RA IL17A IL17C IL18
IL18R1 IL1A IL2 IL20 IL20RA IL22RA1 IL24 IL2RB IL33 IL4 IL5 IL6 IL7 KITLG
LIF LIFR LTA MMP1 MMP10 NGF NRTN NTF3 OSM PLAU S100A12 SIRT2 SLAMF1 STAMBP
TGFA TGFB1 TNF TNFRSF11B TNFSF10 TNFSF11
""".split()

PLANTED = {"HGF": +1.8, "CXCL9": -1.8}   # NPX shift in LC_Neuro, in protein SDs
CONSTANT = ["ARTN", "IL22RA1"]
CENTER_SHIFT_SD = 1.0


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--seed", type=int, default=11)
    args = parser.parse_args()

    assert len(PROTEINS) == len(set(PROTEINS)) == 87
    npx_path = args.outdir / "Inflammation_NPX_AgeM.txt"
    pheno_path = args.outdir / "phenotype.txt"
    for path in (npx_path, pheno_path):
        if path.exists():
            raise SystemExit(f"ERROR: {path} already exists; refusing to overwrite it.")
    args.outdir.mkdir(parents=True, exist_ok=True)

    rng = np.random.default_rng(args.seed)

    # Group sizes match the study design, because the scripts check them.
    design = ([("LC", 1)] * 16 + [("LC", 0)] * 18 + [("SARS-COV2", None)] * 32
              + [("MIS-C", None)] * 27 + [("HC", None)] * 19)
    prefix = {"LC": "LC", "SARS-COV2": "CACTUS", "MIS-C": "CACTUS", "HC": "HC"}
    counter = {"LC": 0, "CACTUS": 0, "HC": 0}

    rows = []
    for group, neuro in design:
        pre = prefix[group]
        counter[pre] += 1
        is_lc = group == "LC"
        # Dates follow the two conventions in the study files (D/M/Y and M/D/Y).
        fmt = "%d/%m/%Y" if is_lc else "%m/%d/%Y"
        vial = datetime(2022, 1, 1) + timedelta(days=int(rng.integers(0, 365)))
        dob = vial - timedelta(days=int(rng.uniform(5, 17) * 365.25))
        onset = vial - timedelta(days=int(rng.integers(60, 300)))
        rows.append({
            "SampleID": f"{pre}_DEMO{counter[pre]:02d}",
            "Group": group,
            "NEURO": neuro,
            "Gender": rng.choice(["F", "M"]),
            "DOB": dob.strftime(fmt),
            "Data Vial": vial.strftime(fmt),
            "Age": round((vial - dob).days / 365.25, 4) if is_lc else None,
            "Time": "T0",
            "FATIGUE": int(rng.random() < 0.7) if is_lc else None,
            "N SYSTEMS": int(rng.integers(1, 4)) + int(neuro or 0) if is_lc else None,
            "Acute severity": "mild" if is_lc else None,
            "Variante": rng.choice(["omicron", "delta"]) if is_lc else None,
            "Data SarsCov2 Symptoms Onset": onset.strftime(fmt) if is_lc else None,
        })
    pheno = pd.DataFrame(rows)
    # The outlier sits in the acute group, so the analysed counts are 31 / 27.
    outlier = pheno.index[pheno["Group"] == "SARS-COV2"][-1]

    n, p = len(pheno), len(PROTEINS)
    baseline = rng.uniform(3, 12, p)
    sd = rng.uniform(0.4, 1.0, p)
    npx = baseline + sd * rng.standard_normal((n, p))
    npx = pd.DataFrame(npx, columns=PROTEINS)

    other_center = (pheno["Group"] != "LC").to_numpy()
    npx.loc[other_center] += CENTER_SHIFT_SD * sd * rng.standard_normal(p)

    is_neuro = (pheno["NEURO"] == 1).to_numpy()
    for protein, effect in PLANTED.items():
        npx.loc[is_neuro, protein] += effect * sd[PROTEINS.index(protein)]
    npx.loc[outlier] += 0.9
    for protein in CONSTANT:
        npx[protein] = baseline[PROTEINS.index(protein)]

    variable = [q for q in PROTEINS if q not in CONSTANT]
    for i in rng.choice(np.flatnonzero(other_center), 4, replace=False):
        npx.loc[i, rng.choice(variable)] = np.nan

    npx.round(4).assign(SampleID=pheno["SampleID"])[["SampleID"] + PROTEINS].to_csv(
        npx_path, sep="\t", index=False)
    pheno.to_csv(pheno_path, sep="\t", index=False)
    print(f"Synthetic cohort: {n} samples x {p} proteins -> {args.outdir}")


if __name__ == "__main__":
    main()
