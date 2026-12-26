"""Cuanta senal falsa fabrica un error y con que facilidad se detectaria."""

from dataclasses import replace

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq
from scipy.stats import norm

from .ajuste import Problema


def potencia(huella: float, falsa_alarma: float = 0.05) -> float:
    """Probabilidad de detectar un error de forma conocida (prueba de dos colas)."""
    u = norm.isf(falsa_alarma / 2)
    return float(norm.sf(u - huella) + norm.cdf(-u - huella))


class Ceguera:
    """Supone un universo LCDM: toda preferencia por w0waCDM es falsa.

    Los dos modelos se linealizan en el mismo punto, el mejor ajuste LCDM.
    """

    def __init__(self, problema: Problema):
        if problema.sn is None:
            raise ValueError("hacen falta supernovas")
        self.problema = problema
        nulo = problema.ajusta(False)
        self.senal = nulo.chi2 - problema.ajusta(True).chi2  # la observada
        lcdm = problema.linealiza(nulo)
        w0wa = problema.linealiza(replace(nulo, libres=problema.libres(True)))
        n = len(problema.sn)
        self.universo = lcdm.prediccion
        self._fabrica = (lcdm.proyector - w0wa.proyector)[:n, :n]
        self._delata = w0wa.proyector[:n, :n]

    def matrices(self, patrones: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Fabricacion y huella al cuadrado, como formas cuadraticas de los coeficientes."""
        f = patrones.T @ self._fabrica @ patrones
        h = patrones.T @ self._delata @ patrones
        return (f + f.T) / 2, (h + h.T) / 2

    def peor_direccion(self, patrones: np.ndarray) -> np.ndarray:
        """Combinacion de norma 1 de las columnas que mas senal fabrica."""
        m = patrones.T @ self._fabrica @ patrones
        ultimo = len(m) - 1
        _, u = eigh((m + m.T) / 2, subset_by_index=(ultimo, ultimo))
        return patrones @ u[:, 0]

    def fabricacion(self, g: np.ndarray, amplitud: float = 1.0) -> float:
        """Aumento medio de la mejora en chi2 de w0waCDM."""
        return float(amplitud**2 * (g @ self._fabrica @ g))

    def huella(self, g: np.ndarray, amplitud: float = 1.0) -> float:
        """Sigmas a las que lo veria la mejor prueba posible, con w0waCDM libre."""
        return float(abs(amplitud) * np.sqrt(max(g @ self._delata @ g, 0.0)))

    def amplitud_necesaria(self, g: np.ndarray) -> float:
        """Amplitud que fabrica, en promedio, toda la senal observada."""
        f = self.fabricacion(g)
        return float(np.sqrt(self.senal / f)) if f > 0 else float("inf")

    def _exacta(self, g: np.ndarray, amplitud: float) -> tuple[float, float]:
        y = self.universo.copy()
        y[: len(g)] += amplitud * g
        w0wa = self.problema.ajusta(True, y).chi2
        return self.problema.ajusta(False, y).chi2 - w0wa, float(np.sqrt(max(w0wa, 0.0)))

    def fabricacion_exacta(self, g: np.ndarray, amplitud: float = 1.0) -> float:
        """Lo mismo con ajustes no lineales, para comprobar la aproximacion."""
        return self._exacta(g, amplitud)[0]

    def necesaria(self, g: np.ndarray, tolerancia: float = 0.05) -> tuple[float, float, bool]:
        """Amplitud que fabrica toda la senal, su huella y si vale la aproximacion lineal.

        Si no vale, se recalcula con ajustes exactos y se toma el signo que necesita menos.
        """
        a = self.amplitud_necesaria(g)
        exactas = {signo: self.fabricacion_exacta(g, signo * a) for signo in (1, -1)}
        if all(abs(x / self.senal - 1) <= tolerancia for x in exactas.values()):
            return a, self.huella(g, a), True
        signo = max(exactas, key=exactas.get)
        if exactas[signo] < self.senal:
            raise ValueError("ningun signo alcanza la senal con la amplitud lineal")
        exacta = brentq(
            lambda x: self.fabricacion_exacta(g, signo * x) - self.senal, 0, a, rtol=1e-3
        )
        return exacta, self._exacta(g, signo * exacta)[1], False
