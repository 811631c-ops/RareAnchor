"""Quickstart demo for RareAnchor v2.1 on public GSE311609_L5 (683 spots)."""
import hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.io import mmread
from sklearn.metrics import average_precision_score
from rareanchor import PRESET_SPECS, run_rareanchor_v2

HERE = Path(__file__).resolve().parent
assert hashlib.sha256((HERE / "rareanchor/rareanchor.py").read_bytes()).hexdigest() == "4cfde1dda34e77586051535a335b580ce0a5ffd73c6fcec83688b556f52baef1"
meta = pd.read_csv(HERE / "example_data/spot_meta.csv")
deconv = pd.read_csv(HERE / "example_data/deconv_card_example.csv")
genes = pd.read_csv(HERE / "example_data/genes.csv")["gene"].tolist()
with open(HERE / "example_data/spatial_counts.mtx", "rb") as _fh:
    mat = mmread(_fh).T.tocsr()
y_t2 = (meta["LEC_t2"].values > 0).astype(int)
y_t1 = (meta["LEC_t1"].values > 0).astype(int)
raw = np.nan_to_num(deconv["CARD_LEC"].values.astype(float), nan=0.0)

res_solo = run_rareanchor_v2(np.zeros(len(meta)), mat, genes, PRESET_SPECS["LEC"], mode="dual")
res_hyb = run_rareanchor_v2(raw, mat, genes, PRESET_SPECS["LEC"], mode="dual")

print("GSE311609_L5 LEC (683 spots, true T2 =", int(y_t2.sum()), ")")
print(f"  RAW CARD        : AP = {average_precision_score(y_t2, raw):.3f}")
print(f"  Simple_CoreGeo  : AP = {average_precision_score(y_t2, res_solo['simple_core_geo']):.3f}")
for name, r in [("Standalone (0)", res_solo), ("+CARD Hybrid", res_hyb)]:
    hc = r["high_conf_mask"]
    ap = average_precision_score(y_t2, r["calibrated_v2"])
    prec = 100.0 * y_t2[hc].mean() if hc.sum() else 0.0
    zfp = 100.0 * (y_t1[hc] == 0).mean() if hc.sum() else 0.0
    print(f"  {name:16s}: AP = {ap:.3f} | HC n={int(hc.sum()):2d} | T2 Prec={prec:.1f}% | 0-T1 FP={zfp:.1f}%")
