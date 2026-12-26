import json

import numpy as np
import pytest

from puntociego import datos, mapa


def test_mapa_de_pantheonplus():
    m = mapa.mapa(datos.pantheonplus())
    json.dumps(m, allow_nan=False)  # el JSON debe poder leerlo un navegador
    cerca = next(e for e in m["errores"] if e["error"] == "desfase z<0.1")
    assert cerca["amplitud_necesaria"] == pytest.approx(0.037, abs=0.002)  # fase 0
    assert cerca["margen"] is None
    assert all(np.isfinite(e["huella"]) for e in m["errores"])
    assert "| desfase z<0.1 | mag | — |" in mapa.markdown(m)
