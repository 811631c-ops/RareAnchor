import hashlib, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.io import mmread
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from rareanchor import PRESET_SPECS, run_rareanchor_v2

def test_frozen_sha_and_dual_mode():
    assert hashlib.sha256((ROOT / "rareanchor/rareanchor.py").read_bytes()).hexdigest() == "4cfde1dda34e77586051535a335b580ce0a5ffd73c6fcec83688b556f52baef1"
    meta = pd.read_csv(ROOT / "example_data/spot_meta.csv")
    deconv = pd.read_csv(ROOT / "example_data/deconv_card_example.csv")
    genes = pd.read_csv(ROOT / "example_data/genes.csv")["gene"].tolist()
    with open(ROOT / "example_data/spatial_counts.mtx", "rb") as _fh:
        mat = mmread(_fh).T.tocsr()
    res = run_rareanchor_v2(deconv["CARD_LEC"].fillna(0).values, mat, genes, PRESET_SPECS["LEC"], mode="dual")
    assert len(res["calibrated_v2"]) == len(meta)
    assert res["high_conf_mask"].sum() > 0
    assert np.isfinite(res["calibrated_v2"]).all()
if __name__ == "__main__":
    test_frozen_sha_and_dual_mode(); print("SMOKE TEST PASS")
