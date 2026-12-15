from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
RESULTS = ROOT / "results"
CALIB = RESULTS / "calibracao"

import os
# Normalização da força de infecção: SEIRMOZ_NORM=total (denominador N̂_m) ou idade (N̂_mh, convenção padrão, especificação principal v2).
NORM = os.environ.get("SEIRMOZ_NORM", "total")
assert NORM in ("total", "idade"), NORM
SUF = "" if NORM == "total" else "_idade"
OUT_CONTROLO = RESULTS / ("controlo" if NORM == "total" else "controlo_idade")


def aplicar_norm():
    """Aplica a normalização escolhida aos módulos de calibração e do modelo (chamar após os imports)."""
    from . import calibration, model
    calibration.set_norm(NORM); model.set_norm(NORM)
