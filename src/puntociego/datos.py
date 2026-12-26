"""Descarga verificada y lectura de los datos publicos."""

import hashlib
import os
import urllib.request
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

_SN = "https://raw.githubusercontent.com/CobayaSampler/sn_data/61d96434cafc2770928322c38e5a750e686368ae"
_BAO = "https://raw.githubusercontent.com/CobayaSampler/bao_data/bb0c1c9009dc76d1391300e169e8df38fd1096db"

# nombre local: (url, sha256)
ARCHIVOS = {
    "pantheonplus.dat": (
        f"{_SN}/PantheonPlus/Pantheon+SH0ES.dat",
        "1cb0fc379ef066afdc2ffd1857681cc478024570d8a3eba284fb645775198cf8",
    ),
    "pantheonplus.cov": (
        f"{_SN}/PantheonPlus/Pantheon+SH0ES_STAT+SYS.cov",
        "abf806d966485e64afdb359c87bffc0ecc00d05eff0a31ced66f247385df0fdc",
    ),
    "dovekie_hd.csv": (
        f"{_SN}/DES-Dovekie/DES-Dovekie_HD.csv",
        "c614821f2108f97279b753d1376b4200006ab0e95ab218d081db733fe7afd372",
    ),
    "dovekie_covinv.npz": (
        f"{_SN}/DES-Dovekie/covtot_inv_000.npz",
        "ffd3124b32148b1372bd95fda9299269f0352a9f8eee02d416c610e38495463b",
    ),
    "bao_mean.txt": (
        f"{_BAO}/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_mean.txt",
        "9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585",
    ),
    "bao_cov.txt": (
        f"{_BAO}/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_cov.txt",
        "252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509",
    ),
}

# Prior comprimido (theta*, wb, wbc): DESI DR2 II, ecs. 35 y 36
CMB_MEDIA = np.array([0.01041, 0.02223, 0.14208])
CMB_COV = 1e-9 * np.array(
    [[0.006621, 0.12444, -1.1929], [0.12444, 21.344, -94.001], [-1.1929, -94.001, 1488.4]]
)


class DatosCorruptos(RuntimeError):
    """El fichero no coincide con la suma de verificacion esperada."""


def carpeta() -> Path:
    return Path(os.environ.get("PUNTOCIEGO_DATOS", "datos"))


def verifica(ruta: Path, sha256: str) -> None:
    real = hashlib.sha256(ruta.read_bytes()).hexdigest()
    if real != sha256:
        raise DatosCorruptos(f"{ruta}: se esperaba {sha256} y es {real}")


def ruta(nombre: str) -> Path:
    """Ruta local de un fichero; lo descarga si falta y siempre lo verifica."""
    url, sha = ARCHIVOS[nombre]
    destino = carpeta() / nombre
    if not destino.exists():
        destino.parent.mkdir(parents=True, exist_ok=True)
        parcial = destino.with_name(destino.name + ".parcial")
        urllib.request.urlretrieve(url, parcial)
        verifica(parcial, sha)
        parcial.replace(destino)
    verifica(destino, sha)
    return destino


@dataclass(frozen=True)
class Supernovas:
    nombre: str
    ids: np.ndarray
    z_hd: np.ndarray  # corregido al sistema del CMB y velocidades peculiares
    z_hel: np.ndarray
    mu: np.ndarray  # modulo de distancia salvo una constante
    cartografiado: np.ndarray
    precision: np.ndarray = field(repr=False)  # inversa de la covarianza total

    def __len__(self) -> int:
        return len(self.mu)


@dataclass(frozen=True)
class Bao:
    z: np.ndarray
    tipos: tuple[str, ...]
    valores: np.ndarray
    precision: np.ndarray


def _simetrica(m):
    return (m + m.T) / 2


def pantheonplus() -> Supernovas:
    fichero = ruta("pantheonplus.dat")
    with open(fichero, encoding="utf-8") as f:
        cabecera = f.readline().split()
    filas = np.genfromtxt(fichero, skip_header=1, dtype=str, encoding="utf-8")

    def columna(k, tipo=float):
        return filas[:, cabecera.index(k)].astype(tipo)

    z = columna("zHD")
    ok = z > 0.01  # mismo corte que Cobaya y DESI
    plano = np.loadtxt(ruta("pantheonplus.cov"))
    n = int(plano[0])
    cov = plano[1:].reshape(n, n)[np.ix_(ok, ok)]
    return Supernovas(
        "pantheon+",
        columna("CID", str)[ok],
        z[ok],
        columna("zHEL")[ok],
        columna("m_b_corr")[ok],
        columna("IDSURVEY", int)[ok],
        _simetrica(np.linalg.inv(cov)),
    )


def dovekie() -> Supernovas:
    t = np.genfromtxt(ruta("dovekie_hd.csv"), delimiter=",", names=True)
    with np.load(ruta("dovekie_covinv.npz"), allow_pickle=False) as f:
        n = int(f["nsn"][0])
        precision = np.zeros((n, n))
        precision[np.triu_indices(n)] = f["cov"]  # pese al nombre, es la inversa
    precision += np.triu(precision, 1).T
    if n != len(t):
        raise DatosCorruptos(f"{len(t)} supernovas y precision de {n}")
    return Supernovas(
        "dovekie",
        t["Index"].astype(int),
        t["zHD"],
        t["zHEL"],
        t["MU"],
        t["IDSURVEY"].astype(int),
        precision,
    )


def desi_dr2() -> Bao:
    with open(ruta("bao_mean.txt"), encoding="utf-8") as f:
        filas = [linea.split() for linea in f if not linea.startswith("#")]
    return Bao(
        np.array([float(x[0]) for x in filas]),
        tuple(x[2] for x in filas),
        np.array([float(x[1]) for x in filas]),
        _simetrica(np.linalg.inv(np.loadtxt(ruta("bao_cov.txt")))),
    )


def principal() -> None:
    for nombre in ARCHIVOS:
        print("ok", ruta(nombre))
