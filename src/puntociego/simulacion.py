"""Universos simulados: comprueban las formulas con ajustes no lineales completos."""

import os
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass

import numpy as np
from threadpoolctl import threadpool_limits

from .ceguera import Ceguera

TANDA = 25
_comun = {}  # lo que comparten todas las tandas de un proceso


@dataclass(frozen=True)
class Simulacion:
    mejora: np.ndarray  # chi2(LCDM) - chi2(w0waCDM) en cada universo
    deteccion: np.ndarray  # estadistico del detector; N(0, 1) si no hay error


def _prepara(problema, media, filtro, grados):
    threadpool_limits(1)  # ya hay varios procesos a la vez
    _comun.update(problema=problema, media=media, filtro=filtro, grados=grados)


def _tanda(cuantos, semilla):
    p, grados = _comun["problema"], _comun["grados"]
    n = len(p.sn)
    azar = np.random.default_rng(semilla)
    salida = []
    for _ in range(cuantos):
        ruido = azar.normal(size=len(p.y))
        if grados is not None:  # colas pesadas en las supernovas, con la misma varianza
            ruido[:n] = azar.standard_t(grados, size=n) * np.sqrt(1 - 2 / grados)
        y = _comun["media"] + p.colorea(ruido)
        lcdm, w0wa = p.ajusta(False, y), p.ajusta(True, y)
        residuo = y - p.modelo(w0wa.parametros)
        salida.append((lcdm.chi2 - w0wa.chi2, _comun["filtro"] @ residuo))
    return salida


def simula(
    c: Ceguera,
    forma: np.ndarray,
    amplitud: float,
    cuantos: int,
    semilla: int,
    grados: float | None = None,
) -> Simulacion:
    """Universos LCDM con el error amplitud * forma, y un detector que conoce la forma.

    El resultado depende de la semilla, no del numero de procesos.
    """
    p, n = c.problema, len(forma)
    g = np.zeros(len(p.y))
    g[:n] = forma
    filtro = p.precision @ g / c.huella(forma)
    tandas = [min(TANDA, cuantos - i) for i in range(0, cuantos, TANDA)]
    semillas = np.random.SeedSequence(semilla).spawn(len(tandas))
    procesos = min(8, os.cpu_count() or 1, len(tandas))
    comun = (p, c.universo + amplitud * g, filtro, grados)
    with ProcessPoolExecutor(procesos, initializer=_prepara, initargs=comun) as grupo:
        r = np.vstack(list(grupo.map(_tanda, tandas, semillas)))
    return Simulacion(r[:, 0], r[:, 1])
