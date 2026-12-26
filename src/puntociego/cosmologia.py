"""Distancias, BAO y CMB comprimido en un universo plano w0waCDM. Funciones puras."""

from dataclasses import dataclass

import numpy as np

C_KMS = 299792.458
OMEGA_GAMMA = 2.4728e-5  # densidad de fotones * h^2 para T = 2.7255 K
N_UR = 2.0308  # neutrinos sin masa; se suma uno de 0.06 eV
M_NU = 0.06  # eV
OMEGA_NU = M_NU / 93.14
T_NU_EV = 1.676e-4  # temperatura de los neutrinos hoy, en eV
OMEGA_NU_REL = 0.2271 * 1.0132 * OMEGA_GAMMA  # un neutrino si no tuviera masa
Z_MAX = 2.6  # limite de la malla de distancias


@dataclass(frozen=True)
class Parametros:
    om: float  # densidad de materia total hoy
    h: float  # H0 / 100
    wb: float  # Omega_b h^2
    w0: float = -1.0
    wa: float = 0.0

    @property
    def wbc(self) -> float:
        """Bariones mas materia oscura fria, * h^2."""
        return self.om * self.h**2 - OMEGA_NU


def _neutrino_masivo(z):
    # ajuste de Komatsu et al. (2011), ec. 26
    y = 0.3173 * M_NU / (T_NU_EV * (1 + z))
    return OMEGA_NU_REL * (1 + z) ** 4 * (1 + y**1.83) ** (1 / 1.83)


def hubble(z, p: Parametros):
    """H(z) en km/s/Mpc."""
    z = np.asarray(z, float)
    rad = OMEGA_GAMMA * (1 + 0.2271 * N_UR)
    oscura = p.h**2 * (1 - p.om) - rad
    forma = (1 + z) ** (3 * (1 + p.w0 + p.wa)) * np.exp(-3 * p.wa * z / (1 + z))
    e2 = p.wbc * (1 + z) ** 3 + rad * (1 + z) ** 4 + _neutrino_masivo(z) + oscura * forma
    if np.any(e2 <= 0) or not np.all(np.isfinite(e2)):
        raise ValueError(f"H(z)^2 no positivo para {p}")
    return 100 * np.sqrt(e2)


_X4, _W4 = np.polynomial.legendre.leggauss(4)
_X64, _W64 = np.polynomial.legendre.leggauss(64)
_MALLA = np.concatenate([[0.0], np.geomspace(1e-3, Z_MAX, 600)])


def distancia_comovil(z, p: Parametros):
    """D_M(z) en Mpc para 0 <= z <= Z_MAX."""
    z = np.atleast_1d(np.asarray(z, float))
    if z.min() < 0 or z.max() > Z_MAX:
        raise ValueError(f"z fuera de [0, {Z_MAX}]")
    a, b = _MALLA[:-1], _MALLA[1:]
    nodos = 0.5 * (b - a)[:, None] * _X4 + 0.5 * (a + b)[:, None]
    tramos = (0.5 * (b - a)[:, None] * _W4 * C_KMS / hubble(nodos, p)).sum(1)
    tabla = np.concatenate([[0.0], np.cumsum(tramos)])
    # interpolacion cubica de Hermite: la derivada, C/H, es exacta
    i = np.clip(np.searchsorted(_MALLA, z) - 1, 0, len(_MALLA) - 2)
    paso = _MALLA[i + 1] - _MALLA[i]
    t = (z - _MALLA[i]) / paso
    g0 = C_KMS / hubble(_MALLA[i], p) * paso
    g1 = C_KMS / hubble(_MALLA[i + 1], p) * paso
    return (
        (1 + 2 * t) * (1 - t) ** 2 * tabla[i]
        + t * (1 - t) ** 2 * g0
        + t**2 * (3 - 2 * t) * tabla[i + 1]
        + t**2 * (t - 1) * g1
    )


def horizonte_sonido(p: Parametros) -> float:
    """r_d en Mpc: ec. 2 de DESI DR2 II (arXiv:2503.14738)."""
    return 147.05 * (p.wb / 0.02236) ** -0.13 * (p.wbc / 0.1432) ** -0.23


def bao(z, tipos, p: Parametros):
    """Cocientes de BAO; tipos usa los nombres de los ficheros de DESI."""
    z = np.asarray(z, float)
    dm = distancia_comovil(z, p)
    dh = C_KMS / hubble(z, p)
    dv = (z * dm**2 * dh) ** (1 / 3)
    tabla = {"DM_over_rs": dm, "DH_over_rs": dh, "DV_over_rs": dv}
    return np.array([tabla[t][i] for i, t in enumerate(tipos)]) / horizonte_sonido(p)


def _theta_star_sin_calibrar(p: Parametros) -> float:
    # redshift de recombinacion: Hu y Sugiyama (1996)
    g1 = 0.0783 * p.wb**-0.238 / (1 + 39.5 * p.wb**0.763)
    g2 = 0.560 / (1 + 21.1 * p.wb**1.81)
    zs = 1048 * (1 + 0.00124 * p.wb**-0.738) * (1 + g1 * p.wbc**g2)
    ln = np.log1p(zs)
    z = np.expm1(0.5 * ln * (_X64 + 1))
    distancia = (0.5 * ln * _W64 * (1 + z) * C_KMS / hubble(z, p)).sum()
    raiz = np.sqrt(1 / (1 + zs))
    s = 0.5 * raiz * (_X64 + 1)
    a = s**2
    cs = C_KMS / np.sqrt(3 * (1 + 0.75 * p.wb / OMEGA_GAMMA * a))
    horizonte = (0.5 * raiz * _W64 * 2 * s * cs / (a**2 * hubble(1 / a - 1, p))).sum()
    return horizonte / distancia


# La formula de z* tiene un sesgo pequeno: se ancla al valor de CAMB en este punto
_CALIBRACION = 0.01041249 / _theta_star_sin_calibrar(Parametros(0.3153, 0.6736, 0.02237))


def theta_star(p: Parametros) -> float:
    """Tamano angular del horizonte de sonido en la recombinacion (radianes)."""
    return _CALIBRACION * _theta_star_sin_calibrar(p)
