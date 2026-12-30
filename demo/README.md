# Demo on synthetic data

```bash
bash demo/run_demo.sh            # Python stages
bash demo/run_demo.sh --with-r   # also ComBat, Firth, gPCA and PERMANOVA
```

`make_synthetic_data.py` draws 112 samples by 87 proteins from a random generator. No value is taken or estimated from study data. Only the file layout, the group sizes and the protein labels follow the study.

The runner copies `scripts/` into `demo/workspace/` and works there, so it cannot touch real files in `data/` or `results/`. Outputs land in `demo/workspace/results/demo/` and logs in `demo/workspace/logs/`.

| Planted | What the check expects |
|---|---|
| HGF raised and CXCL9 lowered in LC-Neuro | Both recovered in the right direction at p < 0.05 |
| One high-signal sample | Removed before regression |
| Two constant proteins | Never reach p < 0.05 |
| A shift between centers | ComBat lowers the variance explained by center (`--with-r`) |

HGF and CXCL9 were chosen because they are *not* the study's candidates. The random seed was chosen so that both are recovered and no study candidate appears by chance. A few other proteins still pass p < 0.05, as expected when testing 87 at once.

**Not covered:** the `outlier_retained` stage, which expects a specific study sample; pathway enrichment, which downloads gene sets; the manuscript figures; and the UK Biobank workflow. Repeats and permutations in the discrimination, gPCA and PERMANOVA stages are reduced for speed.
