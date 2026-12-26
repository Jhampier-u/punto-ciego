import numpy as np
import pytest

from puntociego import datos, defectos
from puntociego.ajuste import Problema
from puntociego.ceguera import Ceguera
from puntociego.peorcaso import margen_minimo, peor_caso


@pytest.fixture
def pequeno():
    azar = np.random.default_rng(1)
    q, a = azar.normal(size=(12, 2)), azar.normal(size=(12, 12))
    return q @ q.T, a @ a.T, np.repeat([0, 1, 2, 3], 3)


@pytest.fixture(scope="module")
def en_z():
    c = Ceguera(Problema(sn=datos.dovekie(), bao=datos.desi_dr2(), cmb=True))
    f, h = c.matrices(defectos.libres_en_z(c.problema.sn.z_hd))
    return c.senal, f, h, np.arange(defectos.TRAMOS)


def test_un_solo_grupo_es_un_autovalor(pequeno):
    f, h, _ = pequeno
    r = peor_caso(f, h, np.zeros(12, int), 2.0)
    assert r.fabricacion == pytest.approx(4 * np.linalg.eigvalsh(f)[-1], rel=1e-3)


def test_cumple_los_limites_y_la_cota_cierra(pequeno):
    f, h, grupos = pequeno
    r = peor_caso(f, h, grupos, 1.5, 2.0)
    assert np.sqrt(np.bincount(grupos, r.coeficientes**2)).max() <= 1.5
    assert r.huella <= 2.0
    assert r.fabricacion <= r.cota <= r.fabricacion * 1.005


def test_ningun_error_al_azar_supera_la_cota(pequeno):
    f, h, grupos = pequeno
    cota = peor_caso(f, h, grupos, 1.5, 2.0).cota
    for c in np.random.default_rng(2).normal(size=(5000, 12)):
        norma = np.sqrt(np.bincount(grupos, c**2)).max()
        c = c / max(norma / 1.5, np.sqrt(c @ h @ c) / 2.0)  # lo lleva justo al limite
        assert c @ f @ c <= cota


def test_margen_imposible(pequeno):
    f, h, grupos = pequeno
    tope = peor_caso(f, h, grupos, 1000.0, 2.0).cota
    assert margen_minimo(f, h, grupos, 2 * tope, 2.0) is None


def test_sin_limite_de_huella_es_un_escalon(en_z):
    # Samsing y Linder (2010): con cotas uniformes, el peor error es un escalon
    _, f, h, grupos = en_z
    c = peor_caso(f, h, grupos, 0.02).coeficientes
    assert np.abs(c).min() > 0.95 * 0.02
    assert np.count_nonzero(np.diff(np.sign(c))) == 1


def test_margen_minimo_fabrica_la_senal(en_z):
    senal, f, h, grupos = en_z
    margen = margen_minimo(f, h, grupos, senal, 1.96, 0.01)
    r = peor_caso(f, h, grupos, margen, 1.96)
    assert r.fabricacion == pytest.approx(senal, rel=0.005)
    assert r.huella <= 1.96
