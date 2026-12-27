"""Registro previo de la fase 4 y apertura de los datos reales, una sola vez.

`puntociego-registro` escribe que se va a probar y como se decidira. `puntociego-abrir`
solo funciona si ese registro esta etiquetado en git y nada ha cambiado desde entonces.
"""

import hashlib
import json
import math
import subprocess
from pathlib import Path

import numpy as np

from . import datos, defectos
from .contraste import FALSA_ALARMA, Familia, Forma, analiza
from .informe import _ceguera
from .mapa import SALIDA

ETIQUETA = "registro-fase-4"
CONGELADO = [
    "src",
    "pyproject.toml",
    "uv.lock",
    "resultados/peor_caso.json",
    "resultados/registro.json",
]


class Cerrado(RuntimeError):
    """No se cumplen las condiciones para abrir los datos reales."""


def _orienta(g: np.ndarray) -> np.ndarray:
    """El signo de un autovector es arbitrario: se fija para que el registro sea repetible."""
    return g * np.sign(g[np.argmax(np.abs(g))])


def familias() -> dict[str, Familia]:
    c = _ceguera(False)
    sn = c.problema.sn
    busqueda = json.loads((SALIDA / "peor_caso.json").read_text(encoding="utf-8"))["busquedas"][0]
    peor = next(
        x
        for x in busqueda["casos"]
        if x["catalogo"] == "cualquier error en z" and x["huella_limitada"]
    )
    principal = [Forma(d.nombre, d.unidad, d.patrones[:, 0]) for d in defectos.genericos(sn)]
    patron = defectos.libres_en_z(sn.z_hd) @ np.array(peor["reparto"])
    principal.append(Forma("peor caso en z", "veces el de la fase 3", patron))
    fuentes = [
        Forma(k, "margenes", _orienta(c.peor_direccion(v))) for k, v in datos.patrones_des().items()
    ]
    return {"principal": Familia(c, principal), "fuentes de DES": Familia(c, fuentes)}


def registro(todas: dict[str, Familia]) -> dict:
    """Todo lo que se fija antes de mirar. No usa ningun estadistico de los datos reales."""
    salida = {
        "etiqueta": ETIQUETA,
        "falsa_alarma_por_familia": FALSA_ALARMA,
        "senal_observada": next(iter(todas.values())).c.senal,
        "datos": {k: sha for k, (_, sha) in sorted(datos.ARCHIVOS.items())},
        "familias": {},
    }
    for nombre, f in todas.items():
        potencias, descartes = f.potencias(), f.descartes()
        salida["familias"][nombre] = {
            "umbral_sigmas": f.umbral,
            "formas": [
                {
                    "forma": x.nombre,
                    "unidad": x.unidad,
                    "sha256": hashlib.sha256(np.round(x.patron, 6).tobytes()).hexdigest(),
                    "error": float(1 / f.huellas[i]),
                    "necesaria": float(f.necesarias[i]),
                    "alineacion": float(f.alineacion[i]),
                    "detectaria_si_existe": float(potencias[i]),
                    "descartaria_si_no_existe": float(descartes[i]),
                    "senal_restante_si_real": f.senal_restante(f.esperado_si_real, i)
                    if nombre == "principal"
                    else None,
                }
                for i, x in enumerate(f.formas)
            ],
        }
    return salida


def coincide(a, b) -> bool:
    """Igualdad que tolera diferencias de redondeo entre ordenadores."""
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(coincide(a[k], b[k]) for k in a)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(map(coincide, a, b))
    if isinstance(a, float) and isinstance(b, float):
        return math.isclose(a, b, rel_tol=1e-3, abs_tol=1e-6)
    return a == b


def _git(raiz: Path, *orden: str) -> subprocess.CompletedProcess:
    orden = ("git", "-C", str(raiz), *orden)
    return subprocess.run(orden, capture_output=True, text=True, check=False)


def comprueba_cierre(raiz: Path) -> str:
    """Devuelve el commit etiquetado, o explica por que no se puede abrir."""
    if (raiz / SALIDA / "datos_reales.json").exists():
        raise Cerrado("los datos reales ya se abrieron: resultados/datos_reales.json existe")
    commit = _git(raiz, "rev-parse", "--verify", f"refs/tags/{ETIQUETA}^{{commit}}")
    if commit.returncode:
        raise Cerrado(f"falta la etiqueta {ETIQUETA}")
    for ruta in CONGELADO:
        if _git(raiz, "cat-file", "-e", f"{ETIQUETA}:{ruta}").returncode:
            raise Cerrado(f"{ruta} no esta en la etiqueta {ETIQUETA}")
    if _git(raiz, "diff", "--quiet", ETIQUETA, "--", *CONGELADO).returncode:
        raise Cerrado(f"hay cambios desde la etiqueta {ETIQUETA}")
    if _git(raiz, "status", "--porcelain", "--", *CONGELADO).stdout.strip():
        raise Cerrado("hay ficheros sin guardar en git")
    return commit.stdout.strip()


def conclusion(filas: list[dict]) -> str:
    """Texto fijado de antemano para cada resultado posible de la familia principal."""

    def nombres(decision):
        return [f["forma"] for f in filas if f["decision"] == decision]

    frases = []
    if vistos := nombres("detectado"):
        frases.append(
            f"Hay rastro de un error que empuja hacia la señal observada: {', '.join(vistos)}. "
            "La señal restante dice cuánta preferencia queda al corregirlo. Una detección no "
            "identifica la causa: varias formas se parecen entre sí."
        )
    fragiles = [
        f["forma"]
        for f in filas
        if f["decision"].startswith("detectado") and f["p_global_ruido_real"] >= FALSA_ALARMA
    ]
    if contrarios := nombres("detectado en sentido contrario"):
        frases.append(
            f"Hay rastro de un error que tapa la señal en vez de crearla: {', '.join(contrarios)}."
        )
    if fragiles:
        frases.append(
            f"Detección frágil, que no se mantiene con el ruido real: {', '.join(fragiles)}."
        )
    if not frases:
        frases.append("No se detecta ningún error. Eso no demuestra que no los haya.")
    if descartados := nombres("descartado"):
        frases.append(
            "Quedan descartados al 97,5 %, cada uno por separado, con el tamaño que fabricaría "
            f"toda la señal: {', '.join(descartados)}."
        )
    if dudosos := nombres("no concluyente"):
        frases.append(
            "Los datos no permiten ni detectar ni descartar, con ese tamaño: "
            f"{', '.join(dudosos)}. Siguen siendo puntos ciegos."
        )
    return "\n\n".join(frases)


def _tabla(cabecera: list[str], filas: list[list[str]]) -> list[str]:
    return [f"| {' | '.join(x)} |" for x in [cabecera, ["---"] * len(cabecera), *filas]]


def markdown_registro(r: dict) -> str:
    t = [
        "# Registro previo de la fase 4",
        "",
        "Generado por `puntociego-registro` antes de mirar los datos reales; no editar a mano.",
    ]
    cabecera = ["Forma", "Unidad", "Error 1σ", "Tamaño necesario", "Se detectaría si existe"]
    cabecera += ["Se descartaría si no existe", "Señal restante si es real"]
    for nombre, f in r["familias"].items():
        t += ["", f"## Familia: {nombre} (umbral {f['umbral_sigmas']:.2f}σ)", ""]
        t += _tabla(
            cabecera,
            [
                [
                    x["forma"],
                    x["unidad"],
                    f"{x['error']:.3g}",
                    f"{x['necesaria']:.3g}",
                    f"{100 * x['detectaria_si_existe']:.0f} %",
                    f"{100 * x['descartaria_si_no_existe']:.0f} %",
                    "—"
                    if x["senal_restante_si_real"] is None
                    else f"{x['senal_restante_si_real']:.1f}",
                ]
                for x in f["formas"]
            ],
        )
    return "\n".join(t) + "\n"


def markdown_resultado(r: dict) -> str:
    t = [
        "# Datos reales",
        "",
        f"Generado por `puntociego-abrir`; no editar a mano. Registro: `{r['commit'][:10]}`.",
        "",
        r["conclusion"],
    ]
    cabecera = ["Forma", "Amplitud ± 1σ", "Tamaño necesario", "Sigmas", "p de la familia"]
    cabecera += ["p con ruido real", "Señal restante", "Decisión"]
    for nombre, filas in r["familias"].items():
        t += ["", f"## Familia: {nombre}", ""]
        t += _tabla(
            cabecera,
            [
                [
                    x["forma"],
                    f"{x['amplitud']:.3g} ± {x['error']:.2g} {x['unidad']}",
                    f"{x['necesaria']:.3g}",
                    f"{x['sigmas']:.2f}",
                    f"{x['p_global']:.3f}",
                    f"{x['p_global_ruido_real']:.3f}",
                    "—" if x["senal_restante"] is None else f"{x['senal_restante']:.1f}",
                    x["decision"],
                ]
                for x in filas
            ],
        )
    return "\n".join(t) + "\n"


def _escribe(nombre: str, contenido: dict, texto: str) -> None:
    SALIDA.mkdir(exist_ok=True)
    cuerpo = json.dumps(contenido, indent=1, ensure_ascii=False) + "\n"
    (SALIDA / f"{nombre}.json").write_text(cuerpo, encoding="utf-8", newline="\n")
    (SALIDA / f"{nombre}.md").write_text(texto, encoding="utf-8", newline="\n")
    print("escrito", SALIDA / f"{nombre}.md", "y", SALIDA / f"{nombre}.json")


def registra() -> None:
    if (SALIDA / "datos_reales.json").exists():
        raise SystemExit("los datos reales ya se abrieron: el registro no se puede rehacer")
    r = registro(familias())
    _escribe("registro", r, markdown_registro(r))


def abre() -> None:
    try:
        commit = comprueba_cierre(Path())
        todas = familias()
        previo = json.loads((SALIDA / "registro.json").read_text(encoding="utf-8"))
        if not coincide(registro(todas), previo):
            raise Cerrado("el registro recalculado no coincide con el guardado")
    except Cerrado as e:
        raise SystemExit(f"No se abren los datos reales: {e}") from None
    filas = {
        nombre: analiza(f, f.c.problema.y, con_senal=nombre == "principal")
        for nombre, f in todas.items()
    }
    r = {"commit": commit, "conclusion": conclusion(filas["principal"]), "familias": filas}
    _escribe("datos_reales", r, markdown_resultado(r))
