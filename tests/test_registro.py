"""El cierre se prueba en un repositorio de mentira; aqui no se abren los datos reales."""

import json
import subprocess

import numpy as np
import pytest

from puntociego import datos, registro
from puntociego.contraste import Familia, Forma, analiza
from puntociego.informe import _ceguera
from puntociego.registro import (
    CONGELADO,
    ETIQUETA,
    Cerrado,
    comprueba_cierre,
    conclusion,
    markdown_resultado,
)


def git(raiz, *orden):
    identidad = ["-c", "user.name=prueba", "-c", "user.email=prueba@example.com"]
    subprocess.run(["git", "-C", str(raiz), *identidad, *orden], check=True, capture_output=True)


@pytest.fixture
def repo(tmp_path):
    (tmp_path / "src").mkdir()
    (tmp_path / "resultados").mkdir()
    for ruta in CONGELADO:
        destino = tmp_path / ("src/a.py" if ruta == "src" else ruta)
        destino.write_text("1\n")
    git(tmp_path, "init")
    git(tmp_path, "add", ".")
    git(tmp_path, "commit", "-m", "registro")
    return tmp_path


def test_sin_etiqueta_no_se_abre(repo):
    with pytest.raises(Cerrado, match="falta la etiqueta"):
        comprueba_cierre(repo)


def test_con_etiqueta_y_sin_cambios_se_abre(repo):
    git(repo, "tag", "-a", ETIQUETA, "-m", "registro")
    assert len(comprueba_cierre(repo)) == 40


@pytest.mark.parametrize("ruta", ["src/a.py", "src/nuevo.py", "resultados/registro.json"])
def test_con_cambios_no_se_abre(repo, ruta):
    git(repo, "tag", "-a", ETIQUETA, "-m", "registro")
    (repo / ruta).write_text("2\n")
    with pytest.raises(Cerrado):
        comprueba_cierre(repo)


def test_no_se_abre_dos_veces(repo):
    git(repo, "tag", "-a", ETIQUETA, "-m", "registro")
    (repo / "resultados/datos_reales.json").write_text("{}")
    with pytest.raises(Cerrado, match="ya se abrieron"):
        comprueba_cierre(repo)


def test_coincide_tolera_redondeo_pero_no_cambios():
    assert registro.coincide({"a": [1.0, "x"]}, {"a": [1.0 + 1e-9, "x"]})
    assert not registro.coincide({"a": [1.0, "x"]}, {"a": [1.1, "x"]})
    assert not registro.coincide({"a": [1.0]}, {"a": [1.0, 2.0]})


def test_conclusion_cubre_todos_los_resultados():
    def filas(*decisiones):
        return [
            {"forma": f"f{i}", "decision": d, "p_global_ruido_real": 0.01}
            for i, d in enumerate(decisiones)
        ]

    nada = conclusion(filas("descartado", "no concluyente"))
    assert "No se detecta ningún error" in nada
    assert "separado, con el tamaño que fabricaría toda la señal: f0" in nada
    assert "puntos ciegos" in nada
    algo = conclusion(filas("detectado", "detectado en sentido contrario"))
    assert "hacia la señal observada: f0" in algo
    assert "tapa la señal en vez de crearla: f1" in algo
    assert "No se detecta" not in algo
    assert "frágil" not in algo
    fragil = conclusion([{"forma": "f", "decision": "detectado", "p_global_ruido_real": 0.2}])
    assert "frágil, que no se mantiene con el ruido real: f" in fragil


def test_ensayo_del_informe_con_un_universo_simulado():
    c = _ceguera(False)
    familia = Familia(c, [Forma("cerca", "mag", (datos.dovekie().z_hd < 0.1).astype(float))])
    ruido = np.random.default_rng(3).normal(size=len(c.universo))
    filas = analiza(familia, c.universo + c.problema.colorea(ruido))
    r = {"commit": "0" * 40, "conclusion": conclusion(filas), "familias": {"principal": filas}}
    json.dumps(r, allow_nan=False)
    assert "| cerca | " in markdown_resultado(r)
