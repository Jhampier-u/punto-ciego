"""Resume el analisis en un JSON pequeno para la web. No copia ningun catalogo."""

import json
from pathlib import Path

import numpy as np

from .ceguera import potencia
from .registro import SALIDA, familias

DESTINO = Path("web/public/datos.json")
TRAMOS_CURVA = 24
CASOS = 6  # combinaciones al azar para que la web compruebe sus formulas


def _redondea(x):
    """Nueve cifras, y nunca -0.0: el fichero no debe depender del ordenador."""
    if isinstance(x, dict):
        return {k: _redondea(v) for k, v in x.items()}
    if isinstance(x, list | tuple | np.ndarray):
        return [_redondea(v) for v in x]
    if isinstance(x, float | np.floating):
        return float(f"{x:.9g}") + 0.0
    return x


def _media_por_tramo(z: np.ndarray, columnas: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Media de cada columna en tramos de z con el mismo numero de supernovas."""
    orden = np.argsort(z, kind="stable")
    tramos = np.array_split(orden, TRAMOS_CURVA)
    return (
        np.array([np.median(z[t]) for t in tramos]),
        np.array([columnas[t].mean(axis=0) for t in tramos]),
    )


def resumen() -> dict:
    todas = familias()
    c = todas["principal"].c
    reales = json.loads((SALIDA / "datos_reales.json").read_text(encoding="utf-8"))
    mapas = json.loads((SALIDA / "mapa.json").read_text(encoding="utf-8"))
    lineal = {e["error"]: e["lineal"] for e in mapas[0]["errores"]}

    formas, patrones = [], []
    for nombre, familia in todas.items():
        for forma, real in zip(familia.formas, reales["familias"][nombre], strict=True):
            assert forma.nombre == real["forma"]
            patrones.append(forma.patron)
            campos = ("unidad", "necesaria", "amplitud", "error", "sigmas", "p_global", "decision")
            formas.append(
                {
                    "nombre": forma.nombre,
                    "familia": nombre,
                    "lineal": lineal.get(forma.nombre, True),
                }
                | {k: real[k] for k in campos}
            )
    g = np.column_stack(patrones)
    fabrica, delata = c.matrices(g)

    p = c.problema
    n = len(p.sn)
    diferencia = p.modelo(p.ajusta(True).parametros) - p.modelo(p.ajusta(False).parametros)
    z, curvas = _media_por_tramo(p.sn.z_hd, np.column_stack([g, diferencia[:n]]))

    azar = np.random.default_rng(5)
    necesarias = np.array([f["necesaria"] for f in formas])
    casos = []
    for _ in range(CASOS):
        a = azar.uniform(-0.3, 0.3, len(formas)) * np.abs(necesarias)
        huella = float(np.sqrt(a @ delata @ a))
        casos.append(
            {
                "amplitudes": a,
                "fabricacion": float(a @ fabrica @ a),
                "huella": huella,
                "deteccion": potencia(huella),
            }
        )
    return _redondea(
        {
            "senal": c.senal,
            "supernovas": n,
            "registro": reales["commit"],
            "umbrales": {k: f.umbral for k, f in todas.items()},
            "formas": formas,
            "fabrica": fabrica,
            "delata": delata,
            "z": z,
            "curvas": curvas[:, :-1],
            "curva_senal": curvas[:, -1],
            "casos": casos,
        }
    )


def principal() -> None:
    DESTINO.parent.mkdir(parents=True, exist_ok=True)
    texto = json.dumps(resumen(), ensure_ascii=False, separators=(",", ":")) + "\n"
    DESTINO.write_text(texto, encoding="utf-8", newline="\n")
    print("escrito", DESTINO)
