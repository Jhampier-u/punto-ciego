"""Informe del peor caso: busqueda y simulaciones, en JSON y en Markdown."""

import json
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.stats import chi2, ncx2, norm

from . import datos, defectos
from .ajuste import Problema
from .ceguera import Ceguera, potencia
from .mapa import SALIDA
from .peorcaso import margen_minimo, peor_caso
from .simulacion import simula

FALSA_ALARMA = 0.05
UMBRAL = float(norm.isf(FALSA_ALARMA / 2))
HUELLA_MAX = UMBRAL  # con esta huella, el error se detecta la mitad de las veces
UNIVERSOS = 1000
SEMILLA = 20261226
COLAS = 5  # grados de libertad de la t de Student
CABECERA_BUSQUEDA = (
    "| Catálogo | Detección | Señal máxima con cada margen | Margen que fabrica la señal "
    "| Frente al implícito | Exacta (±) | Se detecta |"
)
CABECERA_SIMULACION = (
    "| Error | Ruido | Se detecta | Mejora media en χ² | Supera la señal observada "
    "| La supera sin detectarse |"
)


def _ceguera(solo_estadistica: bool) -> Ceguera:
    sn = datos.dovekie(solo_estadistica)
    return Ceguera(Problema(sn=sn, bao=datos.desi_dr2(), cmb=True))


def _implicito(g: np.ndarray) -> float:
    """Cuantas veces cabe g en lo que ya permiten los errores publicados (1 sigma)."""
    peso = np.diag(datos.dovekie(solo_estadistica=True).precision)
    return defectos.margen_implicito(g, peso, np.hstack(list(datos.patrones_des().values())))


def _catalogos(z: np.ndarray) -> dict:
    fuentes = datos.patrones_des()
    juntas = np.hstack(list(fuentes.values()))
    grupos = np.repeat(np.arange(len(fuentes)), [v.shape[1] for v in fuentes.values()])
    libres = defectos.libres_en_z(z)
    return {
        "fuentes de DES": (juntas, grupos, 1.0, "márgenes por fuente", list(fuentes)),
        "cualquier error en z": (libres, np.arange(libres.shape[1]), 0.01, "mag", None),
    }


def busca(solo_estadistica: bool) -> dict:
    c = _ceguera(solo_estadistica)
    casos = []
    for nombre, (patrones, grupos, paso, unidad, fuentes) in _catalogos(c.problema.sn.z_hd).items():
        f, h = c.matrices(patrones)
        for limite in (HUELLA_MAX, np.inf):
            maximos = [peor_caso(f, h, grupos, k * paso, limite).cota for k in (1, 2, 3)]
            margen = margen_minimo(f, h, grupos, c.senal, limite, paso)
            caso = {
                "catalogo": nombre,
                "unidad": unidad,
                "huella_limitada": bool(np.isfinite(limite)),
                "margenes_probados": [k * paso for k in (1, 2, 3)],
                "senal_maxima": maximos,
                "margen_minimo": margen,
            }
            if margen is not None:
                r = peor_caso(f, h, grupos, margen, limite)
                g = patrones @ r.coeficientes
                uso = np.sqrt(np.bincount(grupos, r.coeficientes**2))
                caso |= {
                    "fabricacion": r.fabricacion,
                    "cota": r.cota,
                    "exacta": [c.fabricacion_exacta(g, s) for s in (1, -1)],
                    "huella": r.huella,
                    "deteccion": potencia(r.huella, FALSA_ALARMA),
                    "veces_implicito": None if fuentes else 1 / _implicito(g),
                    "reparto": dict(zip(fuentes, uso.tolist(), strict=True))
                    if fuentes
                    else r.coeficientes.tolist(),
                }
            casos.append(caso)
    z = c.problema.sn.z_hd
    bordes = np.quantile(z, np.linspace(0, 1, defectos.TRAMOS + 1)).tolist()
    return {"muestra": c.problema.sn.nombre, "senal": c.senal, "bordes_z": bordes, "casos": casos}


def comprueba(busqueda: dict) -> list[dict]:
    """Simula universos sin error y con el peor error en z que pasa inadvertido."""
    c = _ceguera(False)
    caso = next(
        x
        for x in busqueda["casos"]
        if x["catalogo"] == "cualquier error en z" and x["huella_limitada"]
    )
    forma = defectos.libres_en_z(c.problema.sn.z_hd) @ np.array(caso["reparto"])
    filas = []
    for i, (amplitud, grados) in enumerate([(0, None), (1, None), (0, COLAS), (1, COLAS)]):
        s = simula(c, forma, amplitud, UNIVERSOS, SEMILLA + i, grados)
        fabricada = c.fabricacion(forma, amplitud)
        supera = ncx2.sf(c.senal, 2, fabricada) if amplitud else chi2.sf(c.senal, 2)
        detectado = np.abs(s.deteccion) > UMBRAL
        filas.append(
            {
                "error": bool(amplitud),
                "ruido": "gaussiano" if grados is None else f"t de Student ({grados})",
                "universos": UNIVERSOS,
                "detecta": float(detectado.mean()),
                "detecta_formula": potencia(c.huella(forma, amplitud), FALSA_ALARMA),
                "mejora_media": float(s.mejora.mean()),
                "mejora_media_formula": 2 + fabricada,
                "supera_senal": float((s.mejora >= c.senal).mean()),
                "supera_senal_formula": float(supera),
                "supera_sin_detectar": float(((s.mejora >= c.senal) & ~detectado).mean()),
            }
        )
    return filas


def markdown(busquedas: list[dict], simulaciones: list[dict]) -> str:
    t = [
        "# Peor caso",
        "",
        "Generado por `puntociego-peor`; no editar a mano.",
        "",
        "La señal máxima es una cota de la aproximación lineal: nada dentro del margen la supera.",
    ]
    for b in busquedas:
        t += [
            "",
            f"## {b['muestra']} (señal observada: Δχ² = {b['senal']:.2f})",
            "",
            CABECERA_BUSQUEDA,
            "|" + "---|" * CABECERA_BUSQUEDA.count(" |"),
        ]
        for x in b["casos"]:
            maximos = "; ".join(
                f"{m:g}: {s:.1f}"
                for m, s in zip(x["margenes_probados"], x["senal_maxima"], strict=True)
            )
            fila = f"| {x['catalogo']} | {'≤ 50 %' if x['huella_limitada'] else 'libre'} "
            fila += f"| {maximos} "
            if x["margen_minimo"] is None:
                fila += "| imposible | — | — | — |"
            else:
                exacta = " / ".join(f"{e:.2f}" for e in x["exacta"])
                veces = x["veces_implicito"]
                fila += f"| {x['margen_minimo']:.3g} {x['unidad']} "
                fila += f"| {'—' if veces is None else f'{veces:.1f} veces'} | {exacta} "
                fila += f"| {100 * x['deteccion']:.0f} % |"
            t.append(fila)
    t += [
        "",
        f"## Simulaciones ({simulaciones[0]['universos']} universos por fila)",
        "",
        "Cada celda: simulado (fórmula).",
        "",
        CABECERA_SIMULACION,
        "|" + "---|" * CABECERA_SIMULACION.count(" |"),
    ]
    for s in simulaciones:
        t.append(
            f"| {'peor caso' if s['error'] else 'ninguno'} | {s['ruido']} "
            f"| {100 * s['detecta']:.1f} % ({100 * s['detecta_formula']:.1f} %) "
            f"| {s['mejora_media']:.2f} ({s['mejora_media_formula']:.2f}) "
            f"| {100 * s['supera_senal']:.1f} % ({100 * s['supera_senal_formula']:.1f} %) "
            f"| {100 * s['supera_sin_detectar']:.1f} % |"
        )
    return "\n".join(t) + "\n"


def principal() -> None:
    datos.patrones_des()  # deja descargados los ficheros antes de repartir el trabajo
    with ProcessPoolExecutor(2) as grupo:
        busquedas = list(grupo.map(busca, (False, True)))
    simulaciones = comprueba(busquedas[0])
    SALIDA.mkdir(exist_ok=True)
    (SALIDA / "peor_caso.md").write_text(
        markdown(busquedas, simulaciones), encoding="utf-8", newline="\n"
    )
    (SALIDA / "peor_caso.json").write_text(
        json.dumps(
            {"busquedas": busquedas, "simulaciones": simulaciones}, indent=1, ensure_ascii=False
        )
        + "\n",
        encoding="utf-8",
        newline="\n",
    )
    print("escrito", SALIDA / "peor_caso.md", "y", SALIDA / "peor_caso.json")
