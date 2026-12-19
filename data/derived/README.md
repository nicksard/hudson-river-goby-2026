# Filtered data

Outputs of scripts `01_filter_vcf.R` and `02_sample_metadata.R`, copied here so the analysis can be repeated without the raw files.

- `populations.filtered.final.vcf.gz`: genotypes at 10,943 SNPs for the 323 fish that passed filtering. The analyses use 321; the other two are flagged in the metadata.
- `sample_metadata.csv`: one row per fish collected (371).

Columns in `sample_metadata.csv` most users will need:

| Column | Meaning |
|---|---|
| `sample` | Fish ID, as in the genotype file |
| `collection_date`, `collection_year` | When the fish was caught |
| `region_raw`, `region` | Collection site, as recorded and as standardized |
| `length_mm` | Total length (mm) |
| `age` | Age from otoliths (0 or 1) |
| `cohort` | Birth year: collection year minus age |
| `age_ambiguous` | TRUE if the length overlaps the other age class within 30 days |
| `cohort_strict` | Birth year, left out for age-ambiguous fish |
| `in_vcf` | TRUE if the fish is in the genotype file |
| `qc_reason`, `qc_exclude` | Why a fish was excluded, if it was |
| `analysis_keep` | TRUE for the 321 fish analyzed |

The remaining columns are site groupings used by the scripts.
