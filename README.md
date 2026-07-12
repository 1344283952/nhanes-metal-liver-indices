# Blood heavy-metal mixture and aminotransferase-based liver indices (NHANES 2011–2018)

Reproducible analysis code for the manuscript *"Concordance of FIB-4 and APRI links a blood heavy-metal mixture to hepatocellular injury but not to cardiometabolic mortality, and separates a genuine signal from a FIB-4 construction artefact: NHANES 2011–2018."*

## What this analysis does
A five-metal blood mixture (lead, cadmium, mercury, selenium, manganese) is modelled against two non-invasive liver indices — FIB-4 and APRI — and against all-cause and cardiometabolic mortality. Because FIB-4 embeds age and both aminotransferases in a fixed algebraic form, the FIB-4-versus-APRI contrast plus a one-line decomposition separates a genuine mixture association from a composite-index construction artefact (selenium's inverse FIB-4 slope is shown to be the ALT denominator, not age or fibrosis).

## Layout
- `scripts/` — R pipeline, run in numeric order (00 → 16): install packages → download → merge → clean → survey design → Table 1 → mixture models (qgcomp/WQS/BKMR) → mediation → mortality → splines → subgroup → sensitivity → E-value → CONSORT figure.
- `data/processed/` — cleaned analytic datasets (`.RData`). Raw NHANES `.XPT` files are downloaded by `scripts/01_download_data.R` from CDC and are not redistributed here.
- `output/tables/` — result CSVs. `output/figures/` — manuscript figures (PNG).

## Key scripts
- `03_clean_data.R` — cohort construction; FIB-4 and APRI.
- `09b_apri_triangulation.R` — the FIB-4-vs-APRI single-metal and qgcomp contrast.
- `10c_se_mechanism.R` — the selenium age-vs-ALT decomposition (the construction-artefact result).
- `09_cox_mortality.R` — survey-weighted Cox, cause-specific Cox, and Fine-Gray.

## Environment
R 4.6. Packages: tidyverse, survey, qgcomp, gWQS, bkmr, splines, broom, ggplot2 (see `scripts/00_install_packages.R`).

## Data source
NHANES is public, from the US CDC/NCHS. Mortality follow-up uses the 2019 NCHS Public-Use Linked Mortality File. Bayesian kernel machine regression did not converge at this exposure dimension and is reported only as exploratory; its large checkpoint files are excluded from this repository (re-run `scripts/06_bkmr_metals_checkpoint.R` to reproduce).

## License
MIT — see `LICENSE`.
