"""Catalogo de errores: que patron deja cada uno en las distancias de las supernovas."""

from dataclasses import dataclass, field

import numpy as np

from . import datos
from .datos import Supernovas

MIN_CARTOGRAFIADO = 20  # supernovas necesarias para estudiar un cartografiado por separado
TRAMOS = 20  # divisiones en z para buscar errores de forma libre


@dataclass(frozen=True)
class Defecto:
    """La amplitud mide cuantas columnas unidad se suman (norma del vector de coeficientes)."""

    nombre: str
    unidad: str  # que significa amplitud = 1
    patrones: np.ndarray = field(repr=False)  # supernovas x componentes, en mag
    margen: float | None  # amplitud de 1 sigma; None si no hay valor publicado
    origen: str  # "publicado", "implicito" o "sin margen"


def publicados() -> list[Defecto]:
    """Fuentes de DES. Sus patrones ya vienen escalados a 1 sigma."""
    fuentes = datos.patrones_des()
    lista = [Defecto(k, "sigma", v, 1.0, "publicado") for k, v in fuentes.items()]
    todas = np.hstack(list(fuentes.values()))
    return [*lista, Defecto("TODAS JUNTAS", "sigma", todas, 1.0, "publicado")]


def _formas(sn: Supernovas) -> dict[str, tuple[str, np.ndarray]]:
    z = sn.z_hd
    formas = {
        "desfase z<0.05": ("mag", z < 0.05),
        "desfase z<0.1": ("mag", z < 0.1),
        "desfase z>0.3": ("mag", z > 0.3),
        "desfase z>0.6": ("mag", z > 0.6),
        "deriva lineal": ("mag por unidad de z", z),
        "deriva logaritmica": ("mag por unidad de ln(1+z)", np.log1p(z)),
    }
    for c, cuantas in zip(*np.unique(sn.cartografiado, return_counts=True), strict=True):
        if MIN_CARTOGRAFIADO <= cuantas < len(sn):
            formas[f"desfase cartografiado {c}"] = ("mag", sn.cartografiado == c)
    return {k: (u, np.asarray(g, float)) for k, (u, g) in formas.items()}


def libres_en_z(z: np.ndarray, tramos: int = TRAMOS) -> np.ndarray:
    """Columnas para cualquier error que dependa solo de z: un valor por tramo.

    Los tramos tienen el mismo numero de supernovas.
    """
    bordes = np.quantile(z, np.linspace(0, 1, tramos + 1))
    return np.eye(tramos)[np.clip(np.searchsorted(bordes, z, side="right") - 1, 0, tramos - 1)]


def margen_implicito(g: np.ndarray, peso: np.ndarray, fuentes: np.ndarray) -> float:
    """Amplitud de g (1 sigma) que ya permiten los errores publicados.

    Es la dispersion que causan las fuentes en la amplitud ajustada de g,
    con una constante libre y pesos estadisticos.
    """
    centrado = g - np.average(g, weights=peso)
    estimador = peso * centrado / np.sum(peso * centrado**2)
    return float(np.linalg.norm(estimador @ fuentes))


def genericos(sn: Supernovas) -> list[Defecto]:
    """Formas simples. Solo DES-Dovekie tiene aqui margenes para comparar."""
    if not sn.nombre.startswith("dovekie"):
        return [Defecto(k, u, g[:, None], None, "sin margen") for k, (u, g) in _formas(sn).items()]
    peso = np.diag(datos.dovekie(solo_estadistica=True).precision)
    fuentes = np.hstack(list(datos.patrones_des().values()))
    return [
        Defecto(k, u, g[:, None], margen_implicito(g, peso, fuentes), "implicito")
        for k, (u, g) in _formas(sn).items()
    ]
