"""Modelo cosmologico y datos para la prueba de viabilidad.

Compara LCDM plano con w0waCDM plano usando supernovas + BAO + CMB comprimido.
Todos los residuos se apilan en un solo vector con covarianza por bloques.
"""
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

DATOS = Path(__file__).parent / "datos"
C = 299792.458  # km/s
OG = 2.4728e-5  # omega_gamma para T = 2.7255 K
NUR = 2.0308  # neutrinos sin masa efectivos (mas uno de 0.06 eV)
ONU = 0.06 / 93.14  # omega del neutrino masivo hoy

# Prior CMB comprimido (theta*, wb, wbc): DESI DR2 II, ecs. 35 y 36
CMB_MU = np.array([0.01041, 0.02223, 0.14208])
CMB_COV = 1e-9 * np.array([[0.006621, 0.12444, -1.1929],
                           [0.12444, 21.344, -94.001],
                           [-1.1929, -94.001, 1488.4]])

_xg, _wg = np.polynomial.legendre.leggauss(64)


def _nu_masivo(z):
    """Densidad (h^2) de un neutrino de 0.06 eV: ajuste de Komatsu et al. (2011)."""
    # rho_nu de una especie relativista = 0.2271*(Neff/3) * omega_gamma
    rel = 0.2271 * 1.0132 * OG
    y = 0.3173 * (0.06 / rel) / 94.0 / (1 + z) / 0.3173  # cociente masa/temperatura
    p = 1.83
    return rel * (1 + z) ** 4 * (1 + y ** p) ** (1 / p)


def E_h2(z, p, w):
    """(H/100)^2 para p = (Om, h, wb)."""
    om, h, _ = p
    w0, wa = w
    rad = OG * (1 + 0.22711 * NUR)
    wcb = om * h * h - ONU
    ode = h * h * (1 - om) - rad
    de = ode * (1 + z) ** (3 * (1 + w0 + wa)) * np.exp(-3 * wa * z / (1 + z))
    return wcb * (1 + z) ** 3 + rad * (1 + z) ** 4 + _nu_masivo(z) + de


def H(z, p, w):
    return 100 * np.sqrt(np.maximum(E_h2(z, p, w), 1e-12))


_ZMAX = 2.6
_ZG = np.concatenate([[0], np.geomspace(1e-3, _ZMAX, 600)])


def dm_tabla(p, w):
    """Distancia comovil acumulada en una malla (Gauss-Legendre por tramo)."""
    a, b = _ZG[:-1], _ZG[1:]
    x5, w5 = np.polynomial.legendre.leggauss(4)
    z = 0.5 * (b - a)[:, None] * x5 + 0.5 * (a + b)[:, None]
    s = (0.5 * (b - a)[:, None] * w5 * C / H(z, p, w)).sum(1)
    return np.concatenate([[0], np.cumsum(s)])


def dm(z, tabla, p, w):
    # interpolacion cubica de Hermite: la derivada C/H es conocida
    i = np.clip(np.searchsorted(_ZG, z) - 1, 0, len(_ZG) - 2)
    x0, x1 = _ZG[i], _ZG[i + 1]
    d = x1 - x0
    t = (z - x0) / d
    f0, f1 = tabla[i], tabla[i + 1]
    g0, g1 = C / H(x0, p, w) * d, C / H(x1, p, w) * d
    return ((1 + 2 * t) * (1 - t) ** 2 * f0 + t * (1 - t) ** 2 * g0
            + t * t * (3 - 2 * t) * f1 + t * t * (t - 1) * g1)


def rd(wb, wbc):
    return 147.05 * (wb / 0.02236) ** -0.13 * (wbc / 0.1432) ** -0.23


def theta_star(p, w):
    om, h, wb = p
    wm = om * h * h - ONU
    g1 = 0.0783 * wb ** -0.238 / (1 + 39.5 * wb ** 0.763)
    g2 = 0.560 / (1 + 21.1 * wb ** 1.81)
    zs = 1048 * (1 + 0.00124 * wb ** -0.738) * (1 + g1 * wm ** g2)
    # D_M(z*): integral en ln(1+z)
    L = np.log1p(zs)
    u = 0.5 * L * (_xg + 1)
    z = np.expm1(u)
    d = (0.5 * L * _wg * (1 + z) * C / H(z, p, w)).sum()
    # r*: integral en a de c_s / (a^2 H)
    a_s = 1 / (1 + zs)
    s = 0.5 * np.sqrt(a_s) * (_xg + 1)  # a = s^2
    a = s * s
    R = 0.75 * wb / OG * a
    cs = C / np.sqrt(3 * (1 + R))
    r = (0.5 * np.sqrt(a_s) * _wg * 2 * s * cs / (a * a * H(1 / a - 1, p, w))).sum()
    return r / d


# Hu-Sugiyama da z* con un sesgo pequeno: se ancla al valor de CAMB en este punto.
_CAL = 0.01041249 / theta_star((0.3153, 0.6736, 0.02237), (-1.0, 0.0))


class Datos:
    """Vector de datos apilado: [supernovas, BAO, CMB]."""

    def __init__(self, sn=None, bao=True, cmb=True):
        self.sn, self.bao, self.cmb = sn, bao, cmb
        bloques = []
        self.nsn = 0
        if sn:
            self._carga_sn(sn)
            bloques.append(self.Cinv_sn)
        y = [self.y_sn] if sn else []
        if bao:
            filas = [l.split() for l in open(DATOS / "bao_mean.txt") if l[0] != "#"]
            self.bz = np.array([float(f[0]) for f in filas])
            self.bq = [f[2] for f in filas]
            y.append(np.array([float(f[1]) for f in filas]))
            bloques.append(np.linalg.inv(np.loadtxt(DATOS / "bao_cov.txt")))
        if cmb:
            y.append(CMB_MU)
            bloques.append(np.linalg.inv(CMB_COV))
        self.y = np.concatenate(y)
        n = len(self.y)
        self.Cinv = np.zeros((n, n))
        i = 0
        for b in bloques:
            m = len(b)
            self.Cinv[i:i + m, i:i + m] = (b + b.T) / 2
            i += m
        self.L = np.linalg.cholesky(self.Cinv)  # Cinv = L L^T

    def _carga_sn(self, sn):
        if sn == "pantheon+":
            cab = open(DATOS / "pantheonplus.dat").readline().split()
            f = np.genfromtxt(DATOS / "pantheonplus.dat", skip_header=1, dtype=str)
            col = lambda k: f[:, cab.index(k)]
            z = col("zHD").astype(float)
            ok = z > 0.01
            c = np.loadtxt(DATOS / "pantheonplus.cov")
            n = int(c[0])
            cov = c[1:].reshape(n, n)[np.ix_(ok, ok)]
            self.zhd, self.zhel = z[ok], col("zHEL").astype(float)[ok]
            self.y_sn = col("m_b_corr").astype(float)[ok]
            self.survey = col("IDSURVEY").astype(int)[ok]
            self.nombre = col("CID")[ok]
            self.Cinv_sn = np.linalg.inv(cov)
        elif sn == "dovekie":
            f = np.genfromtxt(DATOS / "dovekie_hd.csv", delimiter=",", skip_header=1)
            self.survey = f[:, 1].astype(int)
            self.zhd, self.zhel, self.y_sn = f[:, 2], f[:, 3], f[:, 4]
            self.nombre = f[:, 0].astype(int).astype(str)
            self.probia = f[:, 8]
            d = np.load(DATOS / "dovekie_covinv.npz", allow_pickle=False)
            n = int(d["nsn"][0])
            m = np.zeros((n, n))
            m[np.triu_indices(n)] = d["cov"]
            self.Cinv_sn = m + np.triu(m, 1).T
        else:
            raise ValueError(sn)
        self.nsn = len(self.zhd)

    # parametros: [Om, h, wb*100, M, (w0, wa)]
    def modelo(self, x):
        p = (x[0], x[1], x[2] / 100)
        w = (x[4], x[5]) if len(x) == 6 else (-1.0, 0.0)
        sal = []
        tab = dm_tabla(p, w)
        if self.sn:
            d = dm(self.zhd, tab, p, w) * x[1]  # h fuera: degenerado con M
            sal.append(5 * np.log10((1 + self.zhel) * d) + x[3])
        if self.bao:
            r = rd(p[2], x[0] * x[1] ** 2 - ONU)
            D = dm(self.bz, tab, p, w)
            Dh = C / H(self.bz, p, w)
            m = {"DM_over_rs": D, "DH_over_rs": Dh,
                 "DV_over_rs": (self.bz * D * D * Dh) ** (1 / 3)}
            sal.append(np.array([m[q][i] for i, q in enumerate(self.bq)]) / r)
        if self.cmb:
            sal.append([_CAL * theta_star(p, w), p[2], x[0] * x[1] ** 2 - ONU])
        return np.concatenate(sal)

    def jac(self, x):
        x = np.asarray(x, float)
        pasos = np.array([1e-4, 1e-4, 1e-3, 1e-2, 1e-3, 1e-3])[:len(x)]
        J = np.empty((len(self.y), len(x)))
        for k, h in enumerate(pasos):
            e = np.zeros(len(x))
            e[k] = h
            J[:, k] = (self.modelo(x + e) - self.modelo(x - e)) / (2 * h)
        return J

    def ajusta(self, de, y=None, quita=(), x0=None):
        """chi2 minimo exacto (no lineal). `quita` elimina filas marginalizandolas."""
        y = self.y if y is None else y
        quita = np.asarray(quita, int)
        if len(quita):
            # borrar datos = usar la precision del complemento (Schur)
            k = np.setdiff1d(np.arange(len(y)), quita)
            A = self.Cinv
            S = A[np.ix_(k, k)] - A[np.ix_(k, quita)] @ np.linalg.solve(
                A[np.ix_(quita, quita)], A[np.ix_(quita, k)])
            L = np.linalg.cholesky((S + S.T) / 2)
        else:
            k, L = slice(None), self.L
        if x0 is None:
            m0 = 0.0
            if self.sn:
                x0 = np.array([0.31, 0.68, 2.23, 0.0])
                m0 = np.mean(self.y[:self.nsn] - self.modelo(x0)[:self.nsn])
            x0 = [0.31, 0.68, 2.23, m0] + ([-0.85, -0.5] if de else [])
        x0 = np.asarray(x0, float)
        libres = np.ones(len(x0), bool)
        libres[3] = bool(self.sn)
        libres[2] = self.cmb  # sin CMB, wb solo reescala r_d (degenerado con h)

        def lleno(u):
            x = x0.copy()
            x[libres] = u
            return x

        f = lambda u: L.T @ (y - self.modelo(lleno(u)))[k]
        g = lambda u: -(L.T @ self.jac(lleno(u))[k][:, libres])
        s = least_squares(f, x0[libres], jac=g, x_scale="jac", xtol=1e-11, ftol=1e-11)
        return 2 * s.cost, lleno(s.x), libres
