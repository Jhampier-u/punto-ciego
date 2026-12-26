import numpy as np
import pytest

from puntociego import datos
from puntociego.ajuste import Problema
from puntociego.ceguera import Ceguera, potencia
from puntociego.simulacion import simula

UNIVERSOS = 100


def test_formulas_frente_a_universos_simulados():
    sn = datos.dovekie()
    c = Ceguera(Problema(sn=sn, bao=datos.desi_dr2(), cmb=True))
    forma = (sn.z_hd < 0.1).astype(float)
    a = c.amplitud_necesaria(forma)
    nulo, malo = (simula(c, forma, x, UNIVERSOS, semilla=7) for x in (0.0, a))

    for s, esperada in ((nulo, 0.05), (malo, potencia(c.huella(forma, a)))):
        detecta = np.mean(np.abs(s.deteccion) > 1.96)
        error = np.sqrt(esperada * (1 - esperada) / UNIVERSOS)
        assert abs(detecta - esperada) < 3.5 * error
    assert nulo.mejora.min() > -1e-6  # w0waCDM contiene a LCDM
    # el mismo ruido en ambos: la diferencia es lo que fabrica el error
    diferencia = malo.mejora - nulo.mejora
    error = diferencia.std() / np.sqrt(UNIVERSOS)
    assert diferencia.mean() == pytest.approx(c.senal, abs=3.5 * error)
