# RareAnchor v2.1

Unsupervised, dual-mode (Python & R, numerical parity `<1e-14`) calibration layer for ultra-rare cell niches (LEC, pDC, Mast) in multicellular spatial transcriptomics.

RareAnchor can run **standalone** (passing an all-zero vector) or **coupled to any spatial deconvolution engine** (`CARD`, `MuSiC`, `Seurat v5`, `NNLS`, `RCTD`, `cell2location`, `KGLAR`) to mitigate trans-cellular chimerism and provide automated broad-tier screening (`High-Confidence`: `PP >= 0.80`; `Putative`: `0.50 <= PP < 0.80`; `Chimeric-Risk`: `PP < 0.50`).

## Quickstart (runs in <1 s on CPU, no GPU required)

```bash
pip install -r requirements.txt
python run_quickstart.py
python tests/test_smoke.py
```

In R (`Matrix` package required):

```r
source("run_quickstart.R")
```

## Full Benchmark Reproduction Environment
The quickstart above only requires `numpy`, `scipy`, `pandas`, and `scikit-learn` (or `Matrix` in R). Re-running the full manuscript benchmark scripts (distributed in the journal's `Analysis_Code_Portable.zip`) additionally requires `statsmodels>=0.14`, `matplotlib>=3.7`, `Pillow>=9.5`, and `h5py>=3.8`, plus setting `RAREANCHOR_WORK_DIR` to a directory containing `multi_rare/inputs/`, `multi_rare/outputs/`, `multi_rare/outputs_new_engines/`, `kglar_outputs/`, `GSE311609/` (`GSM9509134` L1, `GSM9509135` L3, `GSM9509136` L5, `GSM9509138` L7), `Cervilla_2026/`, and `US_Avaden_X5K/`.

## Example Data
`example_data/` contains one public LUAD Xenium Prime 5K pseudo-Visium section (`GSE311609_L5`, 683 55-µm spots; Bilous et al., *Nat Methods* 2026) and its matching `CARD` proportions for reproducible verification.

## Honest Operating Scope
- Primary benefit vs. raw deconvolution engines: large rescue across all 7 tested engines (N = 11 independent tumors LEC: 7-engine mean `11/11`, two-sided `P = 0.00098`; `KGLAR` `10W/1T/0L`, `P = 0.00195`; equal-budget `K = 305` LUAD LEC: `KGLAR` raw `109/305` → `+RareAnchor` `137/305`).
- Benefit vs. 1-line `Simple_CoreGeo`: modest ranking differences (35-task BH FDR across 7 engines `q = 0.0849–0.1782`, `KGLAR q = 0.1328`; `N = 11` independent tumors `LEC` two-sided `P = 0.0537–0.2783`, BH `q = 0.1477–0.2783`, NS) plus automated coarse-tier stratification and modest chimera reduction. For low-chimerism lineages (e.g., mast cells), simple core-marker ranking suffices.
- Scoring metrics: PR-AUC (`AP`) uses continuous `calibrated_v2`; precision/zero-T1 FP/held-out markers use discrete `high_conf_mask` (`PP >= 0.80`); equal-budget `K` ranking uses `posterior_prob` (`PP`).
- Raw `PP` scores overestimate strict Tier-2 precision and must be used for broad-tier screening, not as calibrated frequentist probabilities.

## Reproducibility & Integrity
Core implementation hashes are locked in `rareanchor/RAREANCHOR_V21_FROZEN_SHA256.txt`:
- `rareanchor.py`: `4cfde1dda34e77586051535a335b580ce0a5ffd73c6fcec83688b556f52baef1`
- `rareanchor.R`: `cf681679635a3c53bb8ed5a28288f40c78c65cde0e7dabf4a3a16e4f5dc59ac2`

## License
MIT License (see `LICENSE`).
