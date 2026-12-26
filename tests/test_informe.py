from puntociego import informe


def test_markdown():
    caso = {
        "catalogo": "fuentes de DES",
        "unidad": "mag",
        "huella_limitada": True,
        "margenes_probados": [1.0],
        "senal_maxima": [2.0],
        "margen_minimo": None,
    }
    posible = caso | {"margen_minimo": 0.02, "exacta": [10.0, 11.0], "deteccion": 0.5}
    posible["veces_implicito"] = 2.9
    simulacion = {
        "error": False,
        "ruido": "gaussiano",
        "universos": 10,
        "detecta": 0.06,
        "detecta_formula": 0.05,
        "mejora_media": 2.1,
        "mejora_media_formula": 2.0,
        "supera_senal": 0.0,
        "supera_senal_formula": 0.005,
        "supera_sin_detectar": 0.0,
    }
    busqueda = {"muestra": "prueba", "senal": 10.7, "casos": [caso, posible]}
    texto = informe.markdown([busqueda], [simulacion])
    assert "| ≤ 50 % | 1: 2.0 | imposible | — | — | — |" in texto
    assert "| 0.02 mag | 2.9 veces | 10.00 / 11.00 | 50 % |" in texto
    assert "| 6.0 % (5.0 %) | 2.10 (2.00) |" in texto
