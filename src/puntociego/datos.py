"""Descarga verificada y lectura de los datos publicos."""

import hashlib
import os
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from functools import cache
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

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

_DES = "https://raw.githubusercontent.com/des-science/DES-SN5YR/c9a4fcafc4cbd19bd750dee47fc76194a45c181f/4_DISTANCES_COVMAT"

# Matrices de DES con el ruido estadistico y UNA fuente de error sistematico
_FUENTES_DES = {
    "ALPHAEVOL": "a47895f97b93fb39c1473ccc457bcc64f7c68308b394d0efa0ea1448715f2d22",
    "BETAEVOL": "0250387724b12196654b90a93f1223d865fe615bcfe0df1a9e3f73170b7b6e7e",
    "BS21": "c0fafb2f360e8be934b269fe5738c5041f38f2f6000da74029b3a7863fcfb3e8",
    "CALSPEC": "1b02810041724665462f5482a7d3560a471669424696fb5f27736ef02db84999",
    "CAL_SALT3": "dd26f9003b9402b57543cae7c291452ef259a437a8a6f13dc1a4e64ea4cc803d",
    "CCPRIOR_H11": "4da36873326f21f5a00273c770c277ccefcd76cf27ab729d5aa5178c5b6aea40",
    "COLORLAW": "47bc002d394455a0238a7db8da65a099140c0d76d2eb113d0198ffd84fcb469d",
    "EFF_ZSPEC": "fafcb4f14ff6fdfedf94e8064262047a641be6dd85ebd93a107e384b3eb8f045",
    "FIXED_AB": "fb1333525dab6addda949cd75e66fd385577e0168142dd35a3d5939c14539f93",
    "GAMMAEVOL": "6b7f66991c0f8a481f751fb06d085b540e46c87ea3d85ed67630aaf861016a46",
    "INTRSC_COLOR": "6198d9ed00306247aa3caafbf639c309ac6cb089f064198d2e1c891ca272cfd2",
    "MASSLOC": "60f6fb0e5bb5c8f04b363cf472a6b9e671063af664c4074b30b02f0424d4fee4",
    "MWEBV": "301b8174170adcf1cff17bcd03bf44b18363be9beb21bdf50140cb20b2607eca",
    "P24a": "89657f72b5a150f9527f37235d5c08052ba3ba4694ab8b912d0c74de0087673e",
    "P24b": "25d6c0969683d704cc625e5ee008ceac8781c6b598b501542ac8ff2ac3cb115b",
    "P24c": "7fef11689982b2e32c0468201f2ba7cdee1748e7244e695687ee50b983fd3669",
    "SCONE": "e41120182528df57450e4cc592dece67c797463e8356698537206aa9560fed26",
    "SIGINT_MODEL": "50535765796a81e27d730642fdf6751a6eacf3e4656fa04b49b04f6c52530aa2",
    "SNIRF": "12abf7b0397ed61ef4c770a3e0326d739bfaf351403d06073e49647ac6768b6f",
    "SNN": "f569d9253de29f378c21fa661d4428aa9bd5d3c42b807b99ecf20e62ee3ca9b9",
    "SVAHOST": "55c3ea1c4c2410e97ad383b8290248781e3a00447406605468874851e6026cf7",
    "VPEC": "f977e4f5348a36426c7fd7e0aba7e6ee13cd162b84be3e0e82e685ffcde9098a",
    "W22": "9e5f0047df521beffe8044c89cab21d43fa1cdf68eb3b7a0ea1cf74e9008d345",
    "ZSHIFT": "a177c2192e504d1738251e9df48d3ea905d0ef9ba1eea3d97ae9ec9aaabe49e2",
}

ARCHIVOS |= {
    "des/STATONLY.npz": (
        f"{_DES}/STATONLY.npz",
        "ba596d4f035530e53bf5bf2c24359e2dc00ef6449661a30c83bdbe50ae26f6b2",
    ),
    "des/DES-Dovekie_HD.csv": (
        f"{_DES}/DES-Dovekie_HD.csv",
        "2f57019d783eaa976df80a41b0054171a2d994ee9808d715ce850c2df5720aaf",
    ),
    "des/DES-Dovekie_Metadata.csv": (
        f"{_DES}/DES-Dovekie_Metadata.csv",
        "45ad71f8470eaecfe2b386699ef66b26b0717c50f445d5f32941988d32c75388",
    ),
} | {
    f"des/{k}.npz": (f"{_DES}/SingleSYS_CovMatrix/{k}.npz", sha) for k, sha in _FUENTES_DES.items()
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


def _precision_des(nombre: str) -> np.ndarray:
    """Lee una inversa de covarianza guardada como triangulo superior."""
    with np.load(ruta(nombre), allow_pickle=False) as f:
        n = int(f["nsn"][0])
        precision = np.zeros((n, n))
        precision[np.triu_indices(n)] = f["cov"]  # pese al nombre, es la inversa
    return precision + np.triu(precision, 1).T


def dovekie(solo_estadistica: bool = False) -> Supernovas:
    t = np.genfromtxt(ruta("dovekie_hd.csv"), delimiter=",", names=True)
    precision = _precision_des("des/STATONLY.npz" if solo_estadistica else "dovekie_covinv.npz")
    if len(precision) != len(t):
        raise DatosCorruptos(f"{len(t)} supernovas y precision de {len(precision)}")
    return Supernovas(
        "dovekie-estadistica" if solo_estadistica else "dovekie",
        t["Index"].astype(int),
        t["zHD"],
        t["zHEL"],
        t["MU"],
        t["IDSURVEY"].astype(int),
        precision,
    )


def tabla_des(nombre: str) -> dict[str, np.ndarray]:
    """Lee una tabla de texto de DES (lineas VARNAMES: y SN:) como columnas de texto."""
    with open(ruta(nombre), encoding="utf-8") as f:
        filas = [linea.split() for linea in f]
    cabecera = next(x for x in filas if x and x[0] == "VARNAMES:")
    cuerpo = [x for x in filas if x and x[0] == "SN:"]
    return {k: np.array([x[i] for x in cuerpo]) for i, k in enumerate(cabecera) if i > 0}


def _patrones_de(fuente: str, sigma: np.ndarray) -> np.ndarray:
    # En unidades de sigma estadistica: inversa(1 + V V') = 1 - A, y los autovalores
    # de A son l / (1 + l), con l los de V V'. Asi no hace falta invertir nada.
    a = np.eye(len(sigma)) - _precision_des(f"des/{fuente}.npz") * np.outer(sigma, sigma)
    e, v = eigh(a, subset_by_value=(1e-3, np.inf))
    return (v * np.sqrt(e / (1 - e)) * sigma[:, None])[:, ::-1]


@cache
def patrones_des() -> dict[str, np.ndarray]:
    """Patrones de error de cada fuente, en mag: una columna por componente de 1 sigma."""
    sigma = 1 / np.sqrt(np.diag(_precision_des("des/STATONLY.npz")))
    with ThreadPoolExecutor(4) as grupo:
        return dict(
            zip(
                _FUENTES_DES, grupo.map(lambda k: _patrones_de(k, sigma), _FUENTES_DES), strict=True
            )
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
