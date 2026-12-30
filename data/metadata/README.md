# Metadata files

Small, version-controlled inputs for the UK Biobank extraction. They contain field names only, no participant data.

- `base_field_ids.txt`: core phenotype, covariate and Olink technical fields.
- `symptom_field_ids.txt`: 28 pairs of symptom fields (symptom present, duration) used for Long COVID grouping.
- `olink_query.sql`: SQL that selects the Olink protein columns.

Files generated from these are written to `data/interim/`, which is not tracked.
