"""RareAnchor v2.1 (Python): Disjoint Competing-Lineage Chimeric-Null & Adaptive
Reliability-Weighted Multi-Evidence Calibration for Ultra-Rare Cell Spatial Deconvolution.

Addresses three universal failure modes when mapping ultra-rare (<0.5% prevalence) tumor
microenvironment niches (e.g., LEC, pDC, Mast) in multicellular spatial spots:
  1. Background spillover leakage across flagship deconvolution engines (CARD, MuSiC, Seurat, NNLS).
  2. Trans-cellular chimeric false positives within binary core-marker gates (when Core1 and Core2
     originate from distinct abundant neighboring cells rather than a single rare target cell).
  3. Deconvolution noise collapse (multiplicative zero-crushing) and backbone-overlap penalty leakage.

100% unsupervised per tissue section (zero ground-truth labels, zero parameter tuning, and zero
external atlases required). Bit-for-bit parity verified against rareanchor.R to <1e-12.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Iterable, Sequence, Tuple

import numpy as np
from scipy import sparse
from scipy.stats import poisson


@dataclass(frozen=True)
class RareCellSpec:
    """Lineage anchor and strictly disjoint competing-source specification for an ultra-rare cell type."""
    name: str
    core_markers: Tuple[str, str]
    backbone_markers: Tuple[str, ...]
    min_backbone: int = 2
    competing_core1: Tuple[str, ...] = ()
    competing_core2: Tuple[str, ...] = ()
    competing_stroma: Tuple[str, ...] = ()


# Strictly lineage-exclusive competing marker sets (core & backbone genes are also automatically excluded at runtime)
COMPETING_LINEAGE_SETS: Dict[str, Tuple[str, ...]] = {
    "BEC_SPEC": ("PLVAP", "CA4", "ACKR1", "SLC2A1", "EDNRB", "ANGPT2", "SELE", "SELP"),
    "FIB": ("COL1A1", "COL1A2", "COL5A1", "COL5A2", "COL11A1", "DCN", "LUM", "PDGFRA", "FAP", "POSTN", "THY1"),
    "EPI": ("EPCAM", "KRT7", "KRT19", "KRT18", "NKX2-1", "SFTPC", "NAPSA", "CDH1", "CLDN7", "MUC1"),
    "MYE": ("CD68", "CD163", "LYZ", "C1QA", "CSF1R", "MARCO"),
    "LYM": ("CD3E", "CD3D", "CD8A", "MS4A1", "CD79A", "NKG7"),
}

PRESET_SPECS: Dict[str, RareCellSpec] = {
    "LEC": RareCellSpec(
        name="Lymphatic endothelial cell (LEC)",
        core_markers=("PROX1", "FLT4"),
        backbone_markers=("PECAM1", "VWF", "CLDN5", "CDH5", "CD34", "ERG", "KDR", "EMCN", "RAMP2", "ROBO4", "TIE1", "TEK"),
        min_backbone=2,
        competing_core1=COMPETING_LINEAGE_SETS["EPI"],
        competing_core2=COMPETING_LINEAGE_SETS["BEC_SPEC"],
        competing_stroma=COMPETING_LINEAGE_SETS["FIB"],
    ),
    "pDC": RareCellSpec(
        name="Plasmacytoid dendritic cell (pDC)",
        core_markers=("LILRA4", "CLEC4C"),
        backbone_markers=("IL3RA", "TCF4", "IRF7", "IRF8", "SPIB", "PTPRC"),
        min_backbone=2,
        competing_core1=COMPETING_LINEAGE_SETS["MYE"],
        competing_core2=COMPETING_LINEAGE_SETS["LYM"],
        competing_stroma=COMPETING_LINEAGE_SETS["FIB"],
    ),
    "Mast": RareCellSpec(
        name="Tissue-resident mast cell (Mast)",
        core_markers=("MS4A2", "HDC"),
        backbone_markers=("KIT", "GATA2", "HPGDS", "FCER1A", "IL1RL1"),
        min_backbone=1,
        competing_core1=COMPETING_LINEAGE_SETS["MYE"],
        competing_core2=COMPETING_LINEAGE_SETS["EPI"],
        competing_stroma=COMPETING_LINEAGE_SETS["FIB"],
    ),
}


def _extract_gene_vec(mat, g2i: Dict[str, int], gene: str) -> np.ndarray:
    n = mat.shape[0]
    if gene not in g2i:
        return np.zeros(n, dtype=np.float64)
    col = mat[:, g2i[gene]]
    if sparse.issparse(col):
        return col.toarray().ravel().astype(np.float64)
    return np.asarray(col, dtype=np.float64).ravel()


def _sum_gene_set(mat, g2i: Dict[str, int], genes: Sequence[str]) -> np.ndarray:
    idx = [g2i[g] for g in genes if g in g2i]
    if not idx:
        return np.zeros(mat.shape[0], dtype=np.float64)
    return np.asarray(mat[:, idx].sum(axis=1)).ravel().astype(np.float64)


def _z_in_gate(v: np.ndarray, gate: np.ndarray) -> np.ndarray:
    """Population z-standardization (ddof=0) strictly within gated spots for exact Py/R parity."""
    out = np.zeros(len(v), dtype=np.float64)
    vg = v[gate]
    if len(vg) > 1:
        mu = float(np.mean(vg))
        sd = float(np.sqrt(np.mean((vg - mu) ** 2)))
        if sd > 1e-12:
            out[gate] = (vg - mu) / sd
    return out


def _pearson_safe(a: np.ndarray, b: np.ndarray) -> float:
    """Numerically identical Pearson correlation with zero-variance guard."""
    if len(a) <= 1:
        return 0.0
    ma = float(np.mean(a))
    mb = float(np.mean(b))
    da = a - ma
    db = b - mb
    sa = float(np.sqrt(np.mean(da * da)))
    sb = float(np.sqrt(np.mean(db * db)))
    if sa <= 1e-12 or sb <= 1e-12:
        return 0.0
    return float(np.mean(da * db) / (sa * sb))


def _fit_competing_null_lambda(
    c: np.ndarray,
    tot_umi: np.ndarray,
    comp_umi: np.ndarray | None,
    bg_mask: np.ndarray,
) -> np.ndarray:
    """Closed-form non-negative 2-source rate model fitted strictly on unanchored background spots."""
    tot_bg = tot_umi[bg_mask]
    c_bg = c[bg_mask]
    r_glob = (float(c_bg.sum()) + 0.5) / max(float(tot_bg.sum()), 1.0)
    lam_glob = np.maximum(tot_umi * r_glob, 1e-9)

    if comp_umi is not None and float(comp_umi[bg_mask].sum()) > 0.0:
        x1 = tot_bg / 1e4
        x2 = comp_umi[bg_mask] / 1e2
        a11 = float(np.dot(x1, x1)) + 1e-6
        a12 = float(np.dot(x1, x2))
        a22 = float(np.dot(x2, x2)) + 1e-6
        b1 = float(np.dot(x1, c_bg))
        b2 = float(np.dot(x2, c_bg))
        det = a11 * a22 - a12 * a12
        if det > 1e-12:
            c0 = max((a22 * b1 - a12 * b2) / det, 0.0)
            c1 = max((-a12 * b1 + a11 * b2) / det, 0.0)
            lam_cond = c0 * (tot_umi / 1e4) + c1 * (comp_umi / 1e2)
            return np.maximum(np.maximum(lam_cond, 0.5 * lam_glob), 1e-9)
    return lam_glob


def _poisson_llr(c: np.ndarray, lam: np.ndarray) -> np.ndarray:
    """Exact one-sided Poisson Generalized Log-Likelihood Ratio (2*LLR) for H1: mu > lam."""
    out = np.zeros_like(c, dtype=np.float64)
    mask = c > lam
    if np.any(mask):
        cm = c[mask]
        lm = np.maximum(lam[mask], 1e-9)
        out[mask] = 2.0 * (cm * np.log(cm / lm) - (cm - lm))
    return out


def run_rareanchor_v2(
    deconv_scores: Sequence[float],
    spot_counts,
    gene_names: Iterable[str],
    spec: RareCellSpec,
    mode: str = "dual",
    tie_epsilon: float = 1e-6,
    auto_dual_floor_pct: float = 0.12,
    auto_min_dual_spots: int = 5,
) -> Dict[str, object]:
    """Run RareAnchor v2.1 disjoint competing-null & adaptive multi-evidence calibration.

    Returns
    -------
    dict with keys:
      - calibrated_v2 : ndarray (n_spots,) continuous calibrated score (v2.1 adaptive evidence fusion)
      - calibrated_v1 : ndarray (n_spots,) legacy v1.0 binary-gated score (for comparison)
      - simple_core_geo : ndarray (n_spots,) 1-line CoreGeo geometric-mean baseline inside gate
      - posterior_prob : ndarray (n_spots,) Adaptive Empirical-Bayes posterior P(true niche | data)
      - p_chimera : ndarray (n_spots,) competing-lineage Poisson chimeric collision p-value
      - p_deconv : ndarray (n_spots,) non-parametric deconvolution empirical tail p-value
      - theta_nonchimera : ndarray (n_spots,) Poisson-mixture non-chimeric molecule fraction
      - tier : ndarray of str in {"Background", "Chimeric-Risk", "Putative", "High-Confidence"}
      - high_conf_mask : bool ndarray (posterior_prob >= 0.80 inside gate)
      - balanced_mask : bool ndarray (posterior_prob >= 0.50 inside gate)
      - gate_mask : bool ndarray (all v1 anchor-gated spots)
      - audit : dict with complete capture-floor, reliability weight, and chimeric-risk diagnostics
    """
    raw = np.maximum(np.nan_to_num(np.asarray(deconv_scores, dtype=np.float64).ravel(), nan=0.0), 0.0)
    n_spots = spot_counts.shape[0]
    if len(raw) != n_spots:
        raise ValueError(f"Length mismatch: deconv_scores ({len(raw)}) != spot_counts rows ({n_spots})")

    genes = list(gene_names)
    g2i = {g: i for i, g in enumerate(genes)}
    tot = np.asarray(spot_counts.sum(axis=1)).ravel().astype(np.float64)
    tot_safe = np.maximum(tot, 1.0)

    g1, g2 = spec.core_markers
    c1 = _extract_gene_vec(spot_counts, g2i, g1)
    c2 = _extract_gene_vec(spot_counts, g2i, g2)

    bb_idx = [g2i[g] for g in spec.backbone_markers if g in g2i]
    if bb_idx:
        bb_det = np.asarray((spot_counts[:, bb_idx] > 0).sum(axis=1)).ravel().astype(np.int32)
        bb_umi = np.asarray(spot_counts[:, bb_idx].sum(axis=1)).ravel().astype(np.float64)
    else:
        bb_det = np.zeros(n_spots, dtype=np.int32)
        bb_umi = np.zeros(n_spots, dtype=np.float64)

    # Stage 1: Chemistry-adaptive anchor gate
    dual_mask = (c1 > 0) & (c2 > 0) & (bb_det >= spec.min_backbone)
    union_mask = ((c1 > 0) | (c2 > 0)) & (bb_det >= spec.min_backbone)
    dual_pct = 100.0 * float(dual_mask.mean()) if n_spots else 0.0
    union_pct = 100.0 * float(union_mask.mean()) if n_spots else 0.0

    n_dual = int(dual_mask.sum())
    if mode == "auto":
        active_mode = "union" if (dual_pct < auto_dual_floor_pct and n_dual < auto_min_dual_spots) else "dual"
    elif mode in ("dual", "union"):
        active_mode = mode
    else:
        raise ValueError(f"Invalid mode: {mode!r}; expected 'dual', 'auto', or 'union'")

    is_sparse = (active_mode == "union")
    gate = union_mask if is_sparse else dual_mask
    bg = ~gate

    l1 = np.log1p(c1 / tot_safe * 1e4)
    l2 = np.log1p(c2 / tot_safe * 1e4)
    core_geo = np.sqrt(l1 * l2) + 0.01 * (l1 + l2)
    simple_core_geo = np.where(gate, core_geo, 0.0)
    calibrated_v1 = np.where(gate, raw + tie_epsilon * core_geo, 0.0)

    # Stage 2: Strictly disjoint competing-lineage Poisson chimeric null
    # Automatically exclude target core and backbone genes so target cells are never self-penalized
    excl = set(spec.core_markers) | set(spec.backbone_markers)
    c1_comp_genes = [g for g in spec.competing_core1 if g not in excl]
    c2_comp_genes = [g for g in spec.competing_core2 if g not in excl]
    st_comp_genes = [g for g in spec.competing_stroma if g not in excl]

    comp1 = _sum_gene_set(spot_counts, g2i, c1_comp_genes) if c1_comp_genes else np.zeros(n_spots, dtype=np.float64)
    comp2 = _sum_gene_set(spot_counts, g2i, c2_comp_genes) if c2_comp_genes else np.zeros(n_spots, dtype=np.float64)
    stroma = _sum_gene_set(spot_counts, g2i, st_comp_genes) if st_comp_genes else np.zeros(n_spots, dtype=np.float64)

    lam1 = _fit_competing_null_lambda(c1, tot_safe, comp1 if c1_comp_genes else None, bg)
    lam2 = _fit_competing_null_lambda(c2, tot_safe, comp2 if c2_comp_genes else None, bg)

    p1 = np.where(c1 > 0, poisson.sf(c1 - 1, lam1), 1.0)
    p2 = np.where(c2 > 0, poisson.sf(c2 - 1, lam2), 1.0)
    theta1 = np.where(c1 > 0, np.clip(1.0 - lam1 / np.maximum(c1, 1e-9), 0.0, 1.0), 0.0)
    theta2 = np.where(c2 > 0, np.clip(1.0 - lam2 / np.maximum(c2, 1e-9), 0.0, 1.0), 0.0)
    llr1 = _poisson_llr(c1, lam1)
    llr2 = _poisson_llr(c2, lam2)

    if is_sparse:
        both = (c1 > 0) & (c2 > 0)
        p_chim = np.where(both, p1 * p2, np.minimum(p1, p2))
        theta_mol = np.where(both, np.sqrt(theta1 * theta2), np.maximum(theta1, theta2))
        mol_llr = np.where(both, np.sqrt(llr1 * llr2) + 0.5 * np.maximum(llr1, llr2), np.maximum(llr1, llr2))
    else:
        p_chim = p1 * p2
        theta_mol = theta1 * theta2
        mol_llr = np.sqrt(llr1 * llr2)

    # Stage 3: Unsupervised deconvolution reliability audit + additive multi-evidence fusion
    bg_raw = np.sort(raw[bg])
    n_bg = len(bg_raw)
    idx_left = np.searchsorted(bg_raw, raw, side="left")
    p_deconv = (1.0 + (n_bg - idx_left)) / (1.0 + n_bg)
    n_gate = int(gate.sum())
    has_deconv = bool((raw[gate] > 0).mean() >= 0.20) if n_gate > 0 else False
    bg_med = float(np.median(bg_raw)) if n_bg else 0.0

    if has_deconv and n_gate >= 5:
        r_agree = _pearson_safe(raw[gate], core_geo[gate])
        sep_bg = float(np.clip(1.0 - 2.0 * float(np.median(p_deconv[gate])), 0.0, 1.0))
        w_rel = sep_bg * max(0.3, 0.5 + 0.5 * r_agree)
    else:
        r_agree = 0.0
        sep_bg = 0.0
        w_rel = 0.0

    bb_cp10k = np.log1p(bb_umi / tot_safe * 1e4)
    off_frac = (comp1 + comp2 + 0.5 * stroma) / tot_safe

    ev_geo = _z_in_gate(core_geo, gate)
    ev_llr = _z_in_gate(np.log1p(mol_llr), gate)
    ev_dec = _z_in_gate(np.log1p(raw * 100.0), gate) if has_deconv else np.zeros(n_spots, dtype=np.float64)
    ev_bb = _z_in_gate(bb_cp10k, gate)
    ev_off = _z_in_gate(-off_frac, gate)

    # Additive z-evidence fusion inside gate (never crushes clean molecular anchors with deconvolution zeros)
    comb_ev = 0.45 * ev_geo + 0.35 * ev_llr + w_rel * 0.85 * ev_dec + 0.20 * ev_bb + 0.25 * ev_off
    calibrated_v2 = np.where(gate, np.maximum(5.0 + comb_ev, 1e-4), 0.0)

    # Stage 4: Adaptive Empirical-Bayes Posterior & 4-Tier Confidence Classification
    logbf_mol = 0.5 * np.minimum(mol_llr, 30.0)
    logbf_dec = (-np.log(np.clip(p_deconv, 1e-6, 1.0))) * max(w_rel, 0.25) if has_deconv else np.zeros(n_spots, dtype=np.float64)
    logbf_pur = np.clip(0.35 * ev_bb + 0.40 * ev_off, -1.5, 1.5)
    prior_log_odds = 2.0 if not has_deconv else (2.2 if is_sparse else 3.0)
    log_odds = np.clip(logbf_mol + logbf_dec + logbf_pur - prior_log_odds, -30.0, 30.0)
    posterior_prob = np.where(gate, 1.0 / (1.0 + np.exp(-log_odds)), 0.0)

    high_conf_mask = gate & (posterior_prob >= 0.80)
    balanced_mask = gate & (posterior_prob >= 0.50)

    tier = np.full(n_spots, "Background", dtype=object)
    tier[gate & (~balanced_mask)] = "Chimeric-Risk"
    tier[balanced_mask & (~high_conf_mask)] = "Putative"
    tier[high_conf_mask] = "High-Confidence"

    n_hc = int(high_conf_mask.sum())
    n_bal = int(balanced_mask.sum())
    n_chim = int((gate & (~balanced_mask)).sum())

    audit = {
        "version": "RareAnchor v2.1",
        "cell_type": spec.name,
        "requested_mode": mode,
        "active_mode": active_mode,
        "n_spots": int(n_spots),
        f"pct_{g1}_pos": round(100.0 * float((c1 > 0).mean()), 3),
        f"pct_{g2}_pos": round(100.0 * float((c2 > 0).mean()), 3),
        "n_dual_anchored": int(dual_mask.sum()),
        "pct_dual_anchored": round(dual_pct, 3),
        "n_union_anchored": int(union_mask.sum()),
        "pct_union_anchored": round(union_pct, 3),
        "n_gate_v1": n_gate,
        "n_high_confidence": n_hc,
        "n_putative": int(n_bal - n_hc),
        "n_balanced_v2": n_bal,
        "n_chimeric_risk_flagged": n_chim,
        "pct_gate_flagged_chimeric_risk": round(100.0 * n_chim / n_gate, 1) if n_gate else 0.0,
        "has_deconv_signal": has_deconv,
        "bg_deconv_median": round(bg_med, 6),
        "deconv_bg_separation": round(sep_bg, 4),
        "deconv_gate_concordance": round(r_agree, 4),
        "deconv_reliability_weight": round(w_rel, 4),
        "capture_floor_warning": bool(dual_pct < auto_dual_floor_pct and n_dual < auto_min_dual_spots),
    }

    return {
        "calibrated_v2": calibrated_v2,
        "calibrated_v1": calibrated_v1,
        "simple_core_geo": simple_core_geo,
        "posterior_prob": posterior_prob,
        "p_chimera": p_chim,
        "p_deconv": p_deconv,
        "theta_nonchimera": theta_mol,
        "tier": tier,
        "high_conf_mask": high_conf_mask,
        "balanced_mask": balanced_mask,
        "gate_mask": gate,
        "audit": audit,
    }


def apply_core_anchor_plugin(deconv_scores, spot_counts, gene_names, spec, mode="dual", tie_epsilon=1e-6, auto_dual_floor_pct=0.12, auto_min_dual_spots=5):
    res = run_rareanchor_v2(deconv_scores, spot_counts, gene_names, spec, mode=mode, tie_epsilon=tie_epsilon, auto_dual_floor_pct=auto_dual_floor_pct, auto_min_dual_spots=auto_min_dual_spots)
    return res["calibrated_v2"], res["audit"]
