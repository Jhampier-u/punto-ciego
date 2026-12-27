from puntociego.verifica import diferencias


def test_acepta_redondeo_y_huellas_distintas():
    a = {"x": [1.0, {"sha256": "a", "y": 2.0}], "decision": "descartado"}
    b = {"x": [1.0 + 1e-6, {"sha256": "b", "y": 2.0}], "decision": "descartado"}
    assert diferencias(a, b) == []


def test_senala_donde_cambia_algo():
    assert diferencias({"x": [1.0, 2.0]}, {"x": [1.0, 2.1]}) == ["/x/1: 2.0 frente a 2.1"]
    assert diferencias({"d": "descartado"}, {"d": "detectado"}) == [
        "/d: descartado frente a detectado"
    ]
    assert diferencias({"x": [1.0]}, {"x": [1.0, 2.0]}) == ["/x: longitud distinta"]
    assert diferencias({"x": 1.0}, {"y": 1.0}) == [": claves distintas"]
