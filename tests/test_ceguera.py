import numpy as np
import pytest

from puntociego import datos, defectos
from puntociego.ajuste import Problema
from puntociego.ceguera import Ceguera, potencia


@pytest.fixture(scope="module")
def c():
    return Ceguera(Problema(sn=datos.dovekie(), bao=datos.desi_dr2(), cmb=True))


def test_potencia():
    assert potencia(0) == pytest.approx(0.05)
    assert potencia(1.96) == pytest.approx(0.5, abs=0.001)


def test_un_desfase_global_no_fabrica_ni_deja_huella(c):
    g = np.ones(1820)  # lo absorbe la magnitud absoluta
    assert c.fabricacion(g) == pytest.approx(0, abs=1e-3)
    assert c.huella(g) == pytest.approx(0, abs=0.05)


def test_los_errores_publicados_no_superan_su_cota(c):
    # Con V V' dentro de la covarianza, un error de norma a aporta a chi2 como mucho a^2
    v = np.hstack(list(datos.patrones_des().values()))
    g = c.peor_direccion(v)
    assert 0 < c.fabricacion(g) + c.huella(g) ** 2 <= 1.0


GENERICOS = [
    "desfase z<0.05",
    "desfase z<0.1",
    "desfase z>0.3",
    "desfase z>0.6",
    "deriva lineal",
    "deriva logaritmica",
]


@pytest.mark.parametrize("nombre", GENERICOS)
def test_lineal_frente_a_exacto_genericos(c, nombre):
    d = next(d for d in defectos.genericos(c.problema.sn) if d.nombre == nombre)
    g = d.patrones[:, 0]
    a = c.amplitud_necesaria(g)
    for signo in (1, -1):
        assert c.fabricacion_exacta(g, signo * a) == pytest.approx(c.senal, rel=0.05)


def test_fuera_de_la_zona_lineal_se_recalcula(c):
    g = datos.patrones_des()["SCONE"][:, 0]
    a, huella, lineal = c.necesaria(g)
    assert not lineal
    assert a < c.amplitud_necesaria(g)
    exactas = [c.fabricacion_exacta(g, signo * a) for signo in (1, -1)]
    assert max(exactas) == pytest.approx(c.senal, rel=0.01)
    assert huella > 10


def test_lineal_frente_a_exacto_publicados(c):
    # a 3 margenes; 0.01 en chi2 es despreciable frente a una senal de 10.7
    for d in defectos.publicados():
        g = c.peor_direccion(d.patrones)
        exacta = c.fabricacion_exacta(g, 3.0)
        assert exacta == pytest.approx(c.fabricacion(g, 3.0), rel=0.05, abs=0.01), d.nombre
