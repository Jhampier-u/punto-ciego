import json

import numpy as np
import pytest

from puntociego.verifica import diferencias
from puntociego.web import DESTINO, _media_por_tramo, _redondea, resumen


@pytest.fixture(scope="module")
def r():
    return resumen()


def test_redondeo_sin_cero_negativo():
    assert str(_redondea(np.array([-0.0, 1 / 3]))) == "[0.0, 0.333333333]"


def test_media_por_tramo_no_depende_del_orden():
    z = np.linspace(0.01, 1, 240)
    azar = np.random.default_rng(0).permutation(240)
    a = _media_por_tramo(z, z[:, None])
    b = _media_por_tramo(z[azar], z[azar][:, None])
    np.testing.assert_allclose(a[1], b[1])
    assert np.all(np.diff(a[0]) > 0)


def test_cada_error_fabrica_la_senal_con_la_amplitud_necesaria(r):
    for i, f in enumerate(r["formas"]):
        assert f["necesaria"] ** 2 * r["fabrica"][i][i] == pytest.approx(r["senal"], rel=1e-6)


def test_no_se_publica_ninguna_supernova_suelta(r):
    assert len(r["z"]) < 30 < r["supernovas"]
    assert len(json.dumps(r)) < 100_000


def test_el_fichero_de_la_web_esta_al_dia(r):
    assert diferencias(r, json.loads(DESTINO.read_text(encoding="utf-8"))) == []
