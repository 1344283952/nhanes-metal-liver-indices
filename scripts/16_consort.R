# ============================================
# / 16_consort.R — CONSORT-style flowchart (Fig 1)
#
# Uses templates/_shared/figures_helpers.R::consort_from_flow() to render
# the flow_counts.csv into a DiagrammeR grViz diagram.
# Outputs: output/figures/fig1_consort.svg + .png + DiagrammeR HTML widget
# ============================================

set.seed(20260516)
suppressPackageStartupMessages({
  library(dplyr); library(DiagrammeR); library(DiagrammeRsvg); library(rsvg)
})
source("../../templates/_shared/figures_helpers.R")

cat("========================================\n")
cat("Fig 1 CONSORT flowchart\n")
cat("========================================\n\n")

flow_csv <- "output/tables/flow_counts.csv"
if (!file.exists(flow_csv)) stop("flow_counts.csv not found at ", flow_csv)
flow <- utils::read.csv(flow_csv, stringsAsFactors = FALSE)
cat("flow_counts.csv columns:", paste(names(flow), collapse = ", "), "\n")
cat(sprintf("rows: %d\n", nrow(flow)))

# Adapter: ensure columns step + label + n exist (consort_from_flow requires these)
if (!"label" %in% names(flow)) flow$label <- flow$step
if (!"step" %in% names(flow)) flow$step <- paste0("s", seq_len(nrow(flow)))
# Make `step` a valid graphviz node id (no spaces / special chars)
flow$step <- gsub("[^A-Za-z0-9_]", "_", flow$step)
flow$step <- ifelse(grepl("^[0-9]", flow$step), paste0("s_", flow$step), flow$step)

if (!dir.exists("output/figures")) dir.create("output/figures", recursive = TRUE)
# Write the adapted CSV back so consort_from_flow has the required schema
write.csv(flow, "output/tables/flow_counts_for_consort.csv", row.names = FALSE)

dot_str <- consort_from_flow("output/tables/flow_counts_for_consort.csv",
                              title = "Figure 1. Sample selection flow (NHANES 2011-2018)",
                              highlight_step = character(0))

# Render to SVG via DiagrammeR
g <- DiagrammeR::grViz(dot_str)
svg_str <- DiagrammeRsvg::export_svg(g)
writeLines(svg_str, "output/figures/fig1_consort.svg")

# Convert SVG → PNG via rsvg
rsvg::rsvg_png("output/figures/fig1_consort.svg",
               "output/figures/fig1_consort.png",
               width = 1200, height = 900)

cat("\n保存:\n")
cat("  output/figures/fig1_consort.svg\n")
cat("  output/figures/fig1_consort.png\n")
cat("  output/tables/flow_counts_for_consort.csv (adapter CSV)\n")
cat("\nDONE 16_consort.R\n")
