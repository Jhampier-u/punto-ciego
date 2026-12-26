"""Mapa de ceguera: una fila por error, en JSON y en Markdown."""

import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from . import datos, defectos
from .ajuste import Problema
from .ceguera import Ceguera, potencia
from .datos import Supernovas
from .defectos import Defecto

SALIDA = Path("resultados")
CABECERA = (
    "| Error | Unidad | Margen 1σ | Señal con 1 margen | Amplitud necesaria "
    "| Márgenes necesarios | Huella (σ) | Se detecta |"
)


def fila(c: Ceguera, d: Defecto) -> dict:
    g = c.peor_direccion(d.patrones)
    a, h, lineal = c.necesaria(g)
    return {
        "error": d.nombre,
        "unidad": d.unidad,
        "origen": d.origen,
        "margen": d.margen,
        "fabricacion_con_1_margen": None if d.margen is None else c.fabricacion(g, d.margen),
        "amplitud_necesaria": a,
        "margenes_necesarios": None if d.margen is None else a / d.margen,
        "huella": h,
        "deteccion": potencia(h),
        "lineal": lineal,
    }


def mapa(sn: Supernovas) -> dict:
    c = Ceguera(Problema(sn=sn, bao=datos.desi_dr2(), cmb=True))
    lista = defectos.genericos(sn)
    if sn.nombre.startswith("dovekie"):
        lista = defectos.publicados() + lista
    return {"muestra": sn.nombre, "senal": c.senal, "errores": [fila(c, d) for d in lista]}


def markdown(m: dict) -> str:
    def num(x, formato):
        return "—" if x is None else format(x, formato)

    lineas = [
        f"## {m['muestra']} (señal observada: Δχ² = {m['senal']:.2f})",
        "",
        CABECERA,
        "|" + "---|" * CABECERA.count(" |"),
    ]
    for e in m["errores"]:
        lineas.append(
            f"| {e['error']}{'' if e['lineal'] else ' *'} | {e['unidad']} | {num(e['margen'], '.3g')} "
            f"| {num(e['fabricacion_con_1_margen'], '.3f')} | {e['amplitud_necesaria']:.3g} "
            f"| {num(e['margenes_necesarios'], '.1f')} | {e['huella']:.1f} "
            f"| {100 * e['deteccion']:.0f} % |"
        )
    return "\n".join(lineas) + "\n"


def principal() -> None:
    datos.patrones_des()  # deja descargados los ficheros antes de repartir el trabajo
    muestras = [datos.dovekie(), datos.dovekie(solo_estadistica=True), datos.pantheonplus()]
    with ProcessPoolExecutor(len(muestras)) as grupo:
        mapas = list(grupo.map(mapa, muestras))
    SALIDA.mkdir(exist_ok=True)
    texto = "# Mapa de ceguera\n\nGenerado por `puntociego-mapa`; no editar a mano.\n"
    texto += "El asterisco marca los errores recalculados con el ajuste exacto.\n\n"
    texto += "\n".join(markdown(m) for m in mapas)
    (SALIDA / "mapa.md").write_text(texto, encoding="utf-8", newline="\n")
    (SALIDA / "mapa.json").write_text(
        json.dumps(mapas, indent=1, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n"
    )
    print("escrito", SALIDA / "mapa.md", "y", SALIDA / "mapa.json")
