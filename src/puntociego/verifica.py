"""Repite los calculos publicados y los compara, sin escribir nada.

No es un analisis nuevo de los datos reales: usa las mismas formas, umbrales y reglas.
"""

import json
import math
import subprocess

from .contraste import analiza
from .registro import SALIDA, conclusion, familias, registro

# sha256: distingue 0.0 de -0.0, que cambia con el numero de hilos (docs/fase-4/resultados.md).
# reparto: detalle interno del optimizador; se comparan el margen, la cota y la huella.
IGNORADOS = {"sha256", "commit", "reparto"}
TOLERANCIA = 2e-3
GENERADOS = ("mapa", "peor_caso")


def diferencias(nuevo, previo, ruta: str = "") -> list[str]:
    """Rutas en las que dos resultados no coinciden dentro de la tolerancia."""
    if isinstance(nuevo, dict) and isinstance(previo, dict):
        if nuevo.keys() != previo.keys():
            return [f"{ruta}: claves distintas"]
        return [
            d
            for k in nuevo
            if k not in IGNORADOS
            for d in diferencias(nuevo[k], previo[k], f"{ruta}/{k}")
        ]
    if isinstance(nuevo, list) and isinstance(previo, list):
        if len(nuevo) != len(previo):
            return [f"{ruta}: longitud distinta"]
        return [
            d
            for i, (a, b) in enumerate(zip(nuevo, previo, strict=True))
            for d in diferencias(a, b, f"{ruta}/{i}")
        ]
    if isinstance(nuevo, float) and isinstance(previo, float):
        iguales = math.isclose(nuevo, previo, rel_tol=TOLERANCIA, abs_tol=1e-5)
    else:
        iguales = nuevo == previo
    return [] if iguales else [f"{ruta}: {nuevo} frente a {previo}"]


def _lee(nombre: str) -> dict:
    return json.loads((SALIDA / f"{nombre}.json").read_text(encoding="utf-8"))


def _publicado(nombre: str) -> dict:
    """La version guardada en git, aunque se haya regenerado el fichero."""
    ruta = f"HEAD:{SALIDA.as_posix()}/{nombre}.json"
    orden = ["git", "show", ruta]
    return json.loads(subprocess.run(orden, capture_output=True, check=True).stdout)


def principal() -> None:
    fallos = {n: diferencias(_lee(n), _publicado(n)) for n in GENERADOS}
    todas = familias()
    fallos["registro"] = diferencias(registro(todas), _publicado("registro"))
    filas = {n: analiza(f, f.c.problema.y, con_senal=n == "principal") for n, f in todas.items()}
    repetido = {"commit": "", "conclusion": conclusion(filas["principal"]), "familias": filas}
    fallos["datos_reales"] = diferencias(repetido, _publicado("datos_reales"))
    for nombre, lista in fallos.items():
        print(f"{nombre}: {'coincide' if not lista else f'{len(lista)} diferencias'}")
        for d in lista[:20]:
            print("  ", d)
    if any(fallos.values()):
        raise SystemExit("los resultados publicados no se reproducen")
