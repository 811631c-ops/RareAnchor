# Quickstart demo for RareAnchor v2.1 (R implementation) on public GSE311609_L5 (683 spots)
library(Matrix)
source("rareanchor/rareanchor.R")
meta <- read.csv("example_data/spot_meta.csv", stringsAsFactors = FALSE)
deconv <- read.csv("example_data/deconv_card_example.csv", stringsAsFactors = FALSE)
genes <- read.csv("example_data/genes.csv", stringsAsFactors = FALSE)$gene
mat <- as(readMM("example_data/spatial_counts.mtx"), "CsparseMatrix")
rownames(mat) <- genes
colnames(mat) <- meta$spot_id
raw <- ifelse(is.na(deconv$CARD_LEC), 0, as.numeric(deconv$CARD_LEC))
res_solo <- run_rareanchor_v2(rep(0, nrow(meta)), mat, PRESET_RARE_CELL_SPECS[["LEC"]], mode = "dual")
res_hyb  <- run_rareanchor_v2(raw, mat, PRESET_RARE_CELL_SPECS[["LEC"]], mode = "dual")
cat(sprintf("Standalone HC n=%d | +CARD HC n=%d (w_rel=%.3f)\n",
            sum(res_solo$high_conf_mask), sum(res_hyb$high_conf_mask),
            res_hyb$audit$deconv_reliability_weight))
