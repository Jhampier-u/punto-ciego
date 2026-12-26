import numpy as np
import pytest

from puntociego import datos


def test_rechaza_fichero_alterado(tmp_path, monkeypatch):
    monkeypatch.setenv("PUNTOCIEGO_DATOS", str(tmp_path))
    (tmp_path / "bao_mean.txt").write_text("datos falsos")
    with pytest.raises(datos.DatosCorruptos, match="bao_mean"):
        datos.ruta("bao_mean.txt")


def test_descarga_corrupta_no_deja_fichero_final(tmp_path, monkeypatch):
    monkeypatch.setenv("PUNTOCIEGO_DATOS", str(tmp_path))
    monkeypatch.setattr(
        datos.urllib.request, "urlretrieve", lambda url, destino: destino.write_text("roto")
    )
    with pytest.raises(datos.DatosCorruptos):
        datos.ruta("bao_mean.txt")
    assert not (tmp_path / "bao_mean.txt").exists()


@pytest.mark.parametrize("carga,n", [(datos.pantheonplus, 1590), (datos.dovekie, 1820)])
def test_catalogos(carga, n):
    s = carga()
    assert len(s) == len(s.ids) == len(s.z_hd) == n
    assert s.precision.shape == (n, n)
    np.testing.assert_array_equal(s.precision, s.precision.T)
    np.linalg.cholesky(s.precision)  # falla si no es definida positiva
    assert np.corrcoef(np.log(s.z_hd), s.mu)[0, 1] > 0.98


def test_desi_tiene_trece_medidas():
    b = datos.desi_dr2()
    assert len(b.valores) == len(b.tipos) == 13
    assert set(b.tipos) == {"DV_over_rs", "DM_over_rs", "DH_over_rs"}
