# Punto Ciego

¿Qué errores en los datos de supernovas podrían fabricar la señal de energía oscura
variable sin que las pruebas estadísticas los noten?

Proyecto en desarrollo. Resultados: `docs/fase-2/resultados.md`, `docs/fase-3/resultados.md` y `docs/fase-4/resultados.md`. Diseño: `docs/superpowers/specs/2026-12-25-punto-ciego-design.md`.

## Uso

    uv sync
    uv run puntociego-datos   # descarga y verifica unos 190 MB
    uv run puntociego-mapa    # genera resultados/mapa.md y mapa.json
    uv run puntociego-peor    # genera resultados/peor_caso.md y peor_caso.json (unos 6 minutos)
    uv run puntociego-registro  # fija las pruebas antes de mirar los datos reales
    uv run puntociego-abrir     # las ejecuta una sola vez; exige la etiqueta registro-fase-4
    uv run pytest

Los datos se guardan en `datos/`; se puede cambiar con `PUNTOCIEGO_DATOS`.

## Datos

Pantheon+, DES-Dovekie y DESI DR2 BAO, a través de los repositorios de Cobaya.
Los errores de DES por fuente vienen de su repositorio público (`des-science/DES-SN5YR`).
Este proyecto no los redistribuye.
