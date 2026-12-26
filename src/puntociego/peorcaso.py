"""El peor error posible: el que mas senal fabrica sin pasarse de los margenes ni delatarse.

w0waCDM solo anade dos parametros, asi que la fabricacion es |Q'c|^2, con Q de dos columnas.
Fijada una direccion en ese plano, queda un problema convexo que se resuelve con una cota
demostrable. Recorrer las direcciones da el maximo global y una cota superior de su valor.
"""

from dataclasses import dataclass, field

import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import brentq

TOLERANCIA = 1e-4  # error relativo admitido en cada problema convexo
DIRECCIONES = 36
TOPE = 1000.0  # veces la escala a partir de las cuales se da por imposible


class SinConverger(RuntimeError):
    """El optimizador no alcanzo la tolerancia."""


@dataclass(frozen=True)
class PeorCaso:
    fabricacion: float
    cota: float  # ningun error permitido fabrica mas que esto (aproximacion lineal)
    huella: float
    coeficientes: np.ndarray = field(repr=False)


def _maximo_lineal(q: np.ndarray, h: np.ndarray | None, grupos: np.ndarray, n: int):
    """Maximiza q'u con |u_k| <= 1 en cada grupo y u'hu <= 1. Devuelve u y una cota.

    Minimiza el dual con una barrera logaritmica. Cada u que produce cumple las
    restricciones, y la distancia entre q'u y el dual acota lo que falta.
    """
    escala = np.linalg.norm(q)
    q = q / escala
    pertenece = np.zeros((len(q), n))
    pertenece[np.arange(len(q)), grupos] = 1

    def resuelve(peso):
        m = np.diag(peso[:n][grupos])
        if h is not None:
            m = m + peso[n] * h
        factor = cho_factor(m, check_finite=False)
        return factor, cho_solve(factor, q, check_finite=False)

    def objetivo(peso, u, barrera):
        return (q @ u + peso.sum()) / 2 - barrera * np.log(peso).sum()

    peso = np.ones(n + (h is not None))
    barrera = 1.0
    factor, u = resuelve(peso)
    for _ in range(500):
        w = pertenece * u[:, None]
        if h is not None:
            w = np.column_stack([w, h @ u])
        uso = w.T @ u  # cuanto se gasta de cada restriccion; el limite es 1
        gradiente = (1 - uso) / 2 - barrera / peso
        hessiana = w.T @ cho_solve(factor, w, check_finite=False) + np.diag(barrera / peso**2)
        paso = -np.linalg.solve(hessiana, gradiente)
        descenso = -gradiente @ paso
        if descenso < 1e-6 * barrera * len(peso) and uso.max() < 1:
            dual = (q @ u + peso.sum()) / 2
            if dual - q @ u <= TOLERANCIA * dual:
                return u, dual * escala
            barrera /= 10
            continue
        s = min(1.0, 0.95 / max((-paso / peso).max(), 1e-300))
        antes = objetivo(peso, u, barrera)
        while True:
            factor, u = resuelve(peso + s * paso)
            limite = antes - 1e-4 * s * descenso + 1e-14 * abs(antes)
            if objetivo(peso + s * paso, u, barrera) <= limite:
                break
            s /= 2
            if s < 1e-12:
                raise SinConverger("el paso se ha hecho nulo")
        peso = peso + s * paso
    raise SinConverger("demasiadas iteraciones")


def peor_caso(
    fabrica: np.ndarray,
    delata: np.ndarray,
    grupos: np.ndarray,
    margen: float,
    huella: float = np.inf,
    direcciones: int = DIRECCIONES,
) -> PeorCaso:
    """Peor combinacion con norma <= margen en cada grupo y huella limitada.

    grupos[i] es el numero (desde 0) del grupo al que pertenece la columna i.
    """
    n = int(grupos.max()) + 1
    e, v = np.linalg.eigh(fabrica)
    q = margen * v[:, -2:] * np.sqrt(np.maximum(e[-2:], 0))
    h = None if np.isinf(huella) else delata * (margen / huella) ** 2
    mejor, u_mejor, cota = -1.0, None, 0.0
    for angulo in np.arange(direcciones) * np.pi / direcciones:
        direccion = np.array([np.cos(angulo), np.sin(angulo)])
        u, dual = _maximo_lineal(q @ direccion, h, grupos, n)
        cota = max(cota, dual)
        if np.sum((q.T @ u) ** 2) > mejor:
            mejor, u_mejor = np.sum((q.T @ u) ** 2), u
    for _ in range(20):  # refina la direccion
        w = q.T @ u_mejor
        u, _ = _maximo_lineal(q @ (w / np.linalg.norm(w)), h, grupos, n)
        nuevo = np.sum((q.T @ u) ** 2)
        if nuevo <= mejor * (1 + 1e-6):
            break
        mejor, u_mejor = nuevo, u
    c = margen * u_mejor
    # entre dos direcciones vecinas el maximo crece como mucho 1/cos(medio paso)
    cota = (cota / np.cos(np.pi / 2 / direcciones)) ** 2
    return PeorCaso(float(mejor), float(cota), float(np.sqrt(max(c @ delata @ c, 0))), c)


def margen_minimo(
    fabrica: np.ndarray,
    delata: np.ndarray,
    grupos: np.ndarray,
    senal: float,
    huella: float = np.inf,
    escala: float = 1.0,
) -> float | None:
    """Menor margen con el que se puede fabricar la senal; None si es imposible."""

    def falta(log_margen):
        margen = np.exp(log_margen)
        r = peor_caso(fabrica, delata, grupos, margen, huella, direcciones=8)
        return np.log(r.fabricacion / senal)

    bajo, alto = np.log(escala / TOPE), np.log(escala * TOPE)
    if falta(alto) < 0:
        return None
    return float(np.exp(brentq(falta, bajo, alto, xtol=1e-4)))
