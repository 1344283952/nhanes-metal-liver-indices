# Processed data

Cleaned analytic datasets (`*.RData`) are not redistributed. Rebuild:

```r
Rscript scripts/01_download_data.R
Rscript scripts/02_merge_data.R
Rscript scripts/03_clean_data.R
```

Raw NHANES `.XPT` files are public domain at <https://wwwn.cdc.gov/nchs/nhanes/>.
