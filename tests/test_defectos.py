import numpy as np
import pytest

from puntociego import datos, defectos


def test_catalogo_publicado():
    lista = defectos.publicados()
    assert len(lista) == 25  # 24 fuentes y su union
    assert all(len(d.patrones) == 1820 and d.margen == 1.0 for d in lista)


def test_margen_implicito_recupera_un_desfase_conocido():
    g = np.array([1.0, 1.0, 0.0, 0.0, 0.0])
    peso = np.array([1.0, 2.0, 1.0, 3.0, 1.0])
    fuentes = np.column_stack([0.03 * g + 5, 0.04 * g])  # la constante no cuenta
    assert defectos.margen_implicito(g, peso, fuentes) == pytest.approx(0.05)


def test_genericos_sin_margen_en_pantheonplus():
    lista = defectos.genericos(datos.pantheonplus())
    assert all(d.margen is None for d in lista)
    assert {"desfase z<0.1", "deriva lineal"} <= {d.nombre for d in lista}
