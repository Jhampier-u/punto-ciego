"""Dibuja las figuras del informe y lo compila. Todas las cifras salen de los JSON publicados.

Uso: uv run --group informe python informe/figuras.py
"""

import json
from pathlib import Path

import matplotlib
import numpy as np
import typst

matplotlib.use("Agg")
import matplotlib.pyplot as plt

RAIZ = Path(__file__).resolve().parent.parent
AQUI = RAIZ / "informe"
TINTA, GRIS, ROJO = "#14211e", "#7d8c87", "#c4321c"
NOMBRES = {
    "desfase z<0.05": "Offset, z < 0.05",
    "desfase z<0.1": "Offset, z < 0.1",
    "desfase z>0.3": "Offset, z > 0.3",
    "desfase z>0.6": "Offset, z > 0.6",
    "deriva lineal": "Linear drift in z",
    "deriva logaritmica": "Logarithmic drift",
    "desfase cartografiado 10": "Offset, survey 10",
    "desfase cartografiado 64": "Offset, survey 64",
    "desfase cartografiado 65": "Offset, survey 65",
    "desfase cartografiado 150": "Offset, survey 150",
    "peor caso en z": "Worst case in z",
}
plt.rcParams.update(
    {
        "font.family": "serif",
        "font.serif": ["STIXGeneral"],
        "mathtext.fontset": "stix",
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": GRIS,
        "xtick.color": TINTA,
        "ytick.color": TINTA,
        "svg.hashsalt": "puntociego",
    }
)


def guarda(fig, nombre: str) -> None:
    fig.savefig(AQUI / f"{nombre}.svg", bbox_inches="tight", metadata={"Date": None})
    plt.close(fig)


def peor_caso(d: dict) -> None:
    z, curvas = np.array(d["z"]), np.array(d["curvas"])
    i = next(k for k, f in enumerate(d["formas"]) if f["nombre"] == "peor caso en z")
    error = curvas[:, i] * d["formas"][i]["necesaria"]
    senal = np.array(d["curva_senal"])
    fig, ax = plt.subplots(figsize=(6.3, 2.5))
    ax.axhline(0, color=GRIS, lw=0.6)
    ax.plot(z, error - error.mean(), color=ROJO, lw=1.8, label="Worst hidden error")
    ax.plot(z, senal - senal.mean(), color=TINTA, lw=1.4, ls="--", label="Observed signal")
    ax.set_xscale("log")
    ax.set_xticks([0.03, 0.1, 0.3, 0.6], ["0.03", "0.1", "0.3", "0.6"])
    ax.minorticks_off()
    ax.set_xlabel("Redshift $z$")
    ax.set_ylabel(r"$\Delta\mu$ (mag, mean removed)")
    ax.legend(frameon=False, loc="upper right")
    guarda(fig, "fig-worst")


def datos_reales(d: dict) -> None:
    filas = [f for f in d["formas"] if f["familia"] == "principal"][::-1]
    fig, ax = plt.subplots(figsize=(6.3, 3.3))
    ax.axvline(0, color=GRIS, lw=0.6)
    ax.axvline(1, color=ROJO, lw=1.2)
    ax.text(1, len(filas) - 0.35, "fakes the\nwhole signal", ha="center", va="bottom", fontsize=9)
    for y, f in enumerate(filas):
        abierto = f["decision"] == "no concluyente"
        color = TINTA if abierto else GRIS
        ax.errorbar(
            f["amplitud"] / f["necesaria"],
            y,
            xerr=1.959964 * f["error"] / abs(f["necesaria"]),
            fmt="o",
            ms=4.5,
            color=color,
            lw=2.4 if abierto else 1.2,
        )
        ax.text(1.62, y, "inconclusive" if abierto else "ruled out", va="center", fontsize=9)
    ax.set_yticks(range(len(filas)), [NOMBRES[f["nombre"]] for f in filas])
    ax.set_xlim(-2.1, 1.55)
    ax.set_xlabel("Fitted amplitude / amplitude that fakes the whole signal (95% interval)")
    ax.tick_params(axis="y", length=0)
    guarda(fig, "fig-real")


def principal() -> None:
    d = json.loads((RAIZ / "web/public/datos.json").read_text(encoding="utf-8"))
    peor_caso(d)
    datos_reales(d)
    typst.compile(str(AQUI / "informe.typ"), output=str(AQUI / "informe.pdf"), root=str(RAIZ))
    print("escrito informe/informe.pdf")


if __name__ == "__main__":
    principal()
