# Punto Ciego

**Which supernova errors could fake the evolving dark energy signal without being noticed?**

[Interactive explorer](https://jhampier-u.github.io/punto-ciego/?lang=en) · [Technical report (PDF)](informe/informe.pdf) · [Leer en español](README.es.md)

Recent data prefer dark energy that changes with time. "Punto ciego" is Spanish for blind spot: an error that creates that preference and is hard to detect. This project measures two things for each possible error, how much false signal it creates and how often the best possible test would notice it.

## Results

For DES-Dovekie supernovae, DESI DR2 and a compressed CMB prior (observed preference Δχ² = 10.7):

- **The errors DES publishes are not enough.** Within their margins, and detected at most half of the time, they fake at most 2.0 of the 10.7.
- **An unlisted error could be.** One that depends only on redshift needs just ±0.021 mag.
- **None was found in the real data.** Of 11 simple shapes, 9 are ruled out at the size needed. An offset of the nearest supernovae (z < 0.1) and an offset of one survey remain possible.

This does not say whether dark energy evolves. The work has not been peer reviewed.

## How it was done

- **Preregistered.** Shapes, thresholds and decision rules were [published](https://github.com/Jhampier-u/punto-ciego/releases/tag/registro-fase-4) before the real data were searched, once.
- **A provable worst case.** The search reduces to convex problems whose dual gives an upper bound, within 0.4% of the solution found.
- **Checked by simulation.** 4,000 simulated universes with nonlinear fits agree with the formulas.
- **Reproducible.** Data come from fixed versions with checksums, and one command compares everything with the published results.

## Reproduce it

You need [uv](https://docs.astral.sh/uv/) and about 200 MB of disk space.

```sh
uv sync
uv run puntociego-datos      # download and check the public data
uv run puntociego-verifica   # repeat the registration and the real-data search, and compare
uv run pytest
```

To also recompute the maps before comparing (about 8 minutes on a desktop computer):

```sh
uv run puntociego-mapa
uv run puntociego-peor
uv run puntociego-verifica
```

The website needs Node 24: `cd web`, `npm ci`, `npm run dev`. The report is built with `uv run --group informe python informe/figuras.py`.

## Where things are

| Path | Contents |
|---|---|
| `src/puntociego/` | Python package |
| `web/` | Interactive explorer (TypeScript, no server) |
| `informe/` | Technical report, in English |
| `resultados/` | Generated tables |
| `docs/` | Design, protocol, plans and results of each phase, in Spanish |

Code, comments and commands are in Spanish.

## Data and credits

Pantheon+, DES-Dovekie and DESI DR2 BAO come from the Cobaya repositories; the DES errors by source come from `des-science/DES-SN5YR`. They are downloaded from their origin and not redistributed here. The search for a worst-case error follows Samsing & Linder (2010, [arXiv:0908.2637](https://arxiv.org/abs/0908.2637)). Written with the assistance of Claude (Anthropic).

Code under the [MIT license](LICENSE).
