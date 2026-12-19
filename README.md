# Round goby at the Hudson River invasion front

Analysis code for "A large parental pool and no founder effect at the Hudson River round goby invasion front" (Sard et al., in preparation).

We genotyped 321 round goby (*Neogobius melanostomus*) collected from 2021 to 2024 at 10,943 SNPs (RAD-seq) and estimated genetic diversity and structure, the effective number of breeders, sibship, and the number of parents behind the sample.

## Running the analysis

Everything runs in R (v4.4.3). Open `hudson-river-goby-2026.Rproj` in RStudio and run from the project root.

1. Install the package versions we used: `renv::restore()`.
2. Put two input files in `data/raw/` (not in the repository):
   - `populations.snps.vcf`, the variant file from STACKS
   - `GobyRad_tabularPlateWell with Bio Data.xlsx`, the fish metadata
3. Run `source("scripts/run_all.R")`. It runs each step only if its inputs or code changed. Steps 01 (filtering) and 06 (COLONY inputs) run only when asked, for example:
   ```r
   run_all_args <- c("--force", "01"); source("scripts/run_all.R")
   ```

Without the raw files, you can start from the filtered data in `data/derived/`: copy `populations.filtered.final.vcf.gz` to `results/01_filtering/` and `sample_metadata.csv` to `results/02_metadata/`, then run `source("scripts/03_popgen.R")` and the numbered scripts after it.

To try the filtering without the full data, `data/test_subset.vcf.gz` holds 2,000 sites.

## Scripts

All settings (file paths, filter thresholds, site groupings, excluded samples) are in `scripts/00_config.R`. Each script's header lists its inputs, outputs and references.

| Script | What it does | Used for |
|---|---|---|
| `01_filter_vcf.R` | Filters loci and fish | Results text |
| `02_sample_metadata.R` | Builds the sample table: site, age, birth cohort | All analyses |
| `03_popgen.R` | Diversity, pairwise FST, PCA | Table 1, Figure 3 |
| `04_temporal_ne.R` | Temporal Ne between cohorts | Results text |
| `05_king.R` | KING-robust kinship | Results text |
| `06_colony_inputs.R` | Writes COLONY input files: locus and settings sweeps | Figure 4 |
| `06b_colony_sampling_inputs.R` | Writes COLONY input files: sample-size subsets | Figure 5 |
| `07_ldne_inputs.R` | Writes Genepop files for linkage disequilibrium Nb | Table 2 |
| `08b_ldne_direct.R` | Linkage disequilibrium Nb | Table 2 and supplement |
| `09_colony_summary.R` | Reads COLONY output: siblings, Nb, number of parents | Figure 4 |
| `10_sampling_sensitivity.R` | Nb against sample size | Figure 5 and supplement |
| `11_figures.R` | Draws Figures 1-5 into `results/figures/` | Figures 1-5 |
| `12_np_bayes.R` | Bayesian number of parents | Results text |

`07b`, `08` and `08c` check our linkage disequilibrium code against NeEstimator and strataG.

## COLONY runs

COLONY v2.0.6.8 runs on a SLURM cluster, not from R. Upload the `.dat` files and job list that `06` or `06b` writes, submit `cluster/03_run_colony_local.sh` (setup steps are in its header), and download each finished run folder into `results/06_colony/outputs/` or `results/06b_colony_sampling/outputs/`. Then run `09` or `10`.

## Folders

- `scripts/`: the analysis, with shared functions in `scripts/lib/`. `scripts/archive/` holds earlier versions that the analysis no longer uses.
- `cluster/`: SLURM scripts for COLONY.
- `data/derived/`: the filtered genotypes and fish metadata, described in its own README.
- `data/map/`: base map (Natural Earth, public domain) and site coordinates for Figure 1.
- `tools/`: helper scripts that are not part of the analysis.
- `results/`: created by the scripts; not in the repository.

## Use of AI

Gemini (Google) drafted early versions of some scripts. Claude (Anthropic) helped complete and debug the code. The authors reviewed and verified all output and are responsible for it.

## License and contact

MIT License (see `LICENSE`). Questions: Nick Sard, SUNY Oswego.
