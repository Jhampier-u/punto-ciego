"""Solo universos simulados: ninguna prueba contrasta los datos reales."""

import numpy as np
import pytest

from puntociego import datos, defectos
from puntociego.ajuste import Problema
from puntociego.ceguera import Ceguera
from puntociego.contraste import Familia, Forma, decide

UNIVERSOS = 100


@pytest.fixture(scope="module")
def familia():
    sn = datos.dovekie()
    c = Ceguera(Problema(sn=sn, bao=datos.desi_dr2(), cmb=True))
    formas = [Forma(d.nombre, d.unidad, d.patrones[:, 0]) for d in defectos.genericos(sn)]
    return Familia(c, formas)


def test_falsas_alarmas_y_descartes_en_universos_sin_error(familia):
    c, azar = familia.c, np.random.default_rng(12)
    ruido = azar.normal(size=(UNIVERSOS, len(c.universo)))
    s = np.array([familia.estadisticos(c.universo + c.problema.colorea(r)) for r in ruido])
    alarmas = np.mean(np.abs(s).max(axis=1) > familia.umbral)
    assert alarmas < 0.05 + 3.5 * np.sqrt(0.05 * 0.95 / UNIVERSOS)
    assert np.abs(s.std(axis=0) - 1).max() < 3.5 / np.sqrt(2 * UNIVERSOS)

    limite = s * np.sign(familia.necesarias) + 1.96
    descartado = (limite < np.abs(familia.necesarias) * familia.huellas).mean(axis=0)
    p = familia.descartes()
    assert np.all(np.abs(descartado - p) < 3.5 * np.sqrt(p * (1 - p) / UNIVERSOS) + 1e-3)


def test_recupera_un_error_conocido_y_la_senal_falsa_desaparece(familia):
    i = [f.nombre for f in familia.formas].index("desfase z<0.1")
    a = familia.necesarias[i]
    y = familia.c.universo.copy()
    y[: len(familia.formas[i].patron)] += a * familia.formas[i].patron
    assert familia.estadisticos(y)[i] / familia.huellas[i] == pytest.approx(a, rel=0.05)
    assert familia.senal_restante(y, i) == pytest.approx(0, abs=0.05)


def test_una_senal_real_no_se_borra_del_todo(familia):
    i = [f.nombre for f in familia.formas].index("desfase z<0.1")
    assert 1 < familia.senal_restante(familia.esperado_si_real, i) < familia.c.senal


def test_p_global(familia):
    assert familia.p_global(np.array([familia.umbral]))[0] == pytest.approx(0.05, abs=1e-4)
    assert familia.p_global(np.array([0.0]))[0] == pytest.approx(1)


@pytest.mark.parametrize(
    ("amplitud", "necesaria", "p", "decision"),
    [
        (5.0, 4.0, 0.01, "detectado"),
        (5.0, -4.0, 0.01, "detectado en sentido contrario"),
        (1.0, 4.0, 0.5, "descartado"),
        (1.0, -4.0, 0.5, "descartado"),
        (3.0, 4.0, 0.2, "no concluyente"),
        (-3.0, -4.0, 0.2, "no concluyente"),
    ],
)
def test_regla_de_decision(amplitud, necesaria, p, decision):
    assert decide(amplitud, 1.0, necesaria, p) == decision
