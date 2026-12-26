import numpy as np
import pytest

from puntociego import datos
from puntociego.ajuste import Problema, sigmas


@pytest.fixture(scope="module")
def problema():
    return Problema(bao=datos.desi_dr2(), cmb=True)


def test_recupera_parametros_de_datos_sin_ruido(problema):
    x = {"om": 0.32, "h": 0.67, "wb": 0.0222, "m": 0.0, "w0": -0.9, "wa": -0.3}
    a = problema.ajusta(True, y=problema.modelo(x))
    assert a.chi2 < 1e-6
    for k in ("om", "h", "wb", "w0", "wa"):
        assert a.parametros[k] == pytest.approx(x[k], abs=1e-3)


def test_el_proyector_anula_los_parametros_y_da_el_chi2(problema):
    a = problema.ajusta(True)
    lin = problema.linealiza(a)
    x = problema.jacobiano(a.parametros, a.libres)
    escala = np.abs(problema.precision @ x).max(0)
    assert np.all(np.abs(lin.proyector @ x) < 1e-6 * escala)
    r = problema.y - lin.prediccion
    assert r @ lin.proyector @ r == pytest.approx(a.chi2, rel=1e-4)


def test_exige_algun_dato():
    with pytest.raises(ValueError, match="supernovas o BAO"):
        Problema(cmb=True)


@pytest.mark.parametrize("dchi2,publicado", [(10.7, 2.8), (17.4, 3.8), (21.0, 4.2), (4.9, 1.7)])
def test_sigmas_reproduce_la_tabla_de_desi(dchi2, publicado):
    assert sigmas(dchi2) == pytest.approx(publicado, abs=0.05)
