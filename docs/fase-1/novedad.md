# Fase 1: ¿es nueva la idea?

26 de diciembre de 2026. **Decisión: ajustar.** La combinación sigue libre, pero buscar el peor caso no es una idea nuestra y hay que citarlo.

| Artículo | Errores que estudia | ¿Mide la señal falsa? | ¿Mide si el error se detectaría? | ¿Busca el peor caso con márgenes? | Sección que lo demuestra |
|---|---|---|---|---|---|
| Dhawan y otros, 2409.18668 | Calibración, polvo, evolución y otros | Sí | No | No: amplitudes elegidas a mano | 4 y 5, tabla 2 |
| Sharma y otros, 2511.08580 | Los mismos, con cuatro modelos | Sí | No: ajusta las amplitudes a los datos reales, pero no calcula potencia | No | V y VI |
| Ormondroyd y otros, 2509.13220 | Desfase en supernovas cercanas | No | En parte: evidencia bayesiana del desfase en los datos reales | No | 5 y 6 |
| Holme y Appleby, 2612.06929 | Corrección de selección: desfase cercano y deriva | Sí | En parte: mide con qué error se recupera cada amplitud | No: solo dos formas | III, V, VI y VII |
| Karim y otros, 2609.04334 | Quita bloques de desplazamiento al rojo | No | No | No | 4 |
| D. Li, SSRN 7524597 | Quita bloques de BAO y supernovas | No | No: propone inyectar errores como trabajo futuro | No | 3 y 4 |
| MNRAS stag1868 | Quita supernovas cercanas | No | No | No | **Solo resumen** |
| **Samsing y Linder, 0908.2637** | Cualquier función acotada: poblaciones y calibración | Sí | **No** | **Sí** | IV y V, tablas I y II |
| March y otros, 1101.1521 | Error máximo por intervalo | Sí | En parte: coherencia entre experimentos, no detección del error | Sí | 2.4 y 4.1 |

Los dos últimos no estaban en la lista inicial; aparecieron al buscar los antecedentes del método.

## Qué ya está hecho

- **El peor error dentro de unos márgenes.** Samsing y Linder (2010) lo calculan con datos simulados de una misión futura. Encuentran que es un escalón brusco y que sus zonas más sensibles son z ≈ 0,1 y z ≈ 1. March y otros (2011) usan una versión más simple y la atribuyen a Huterer y Takada (2005).
- **La proyección lineal** de un error sobre los parámetros. Es una técnica estándar.
- **La advertencia de fondo.** Holme y Appleby ya señalan que un error con la forma adecuada no se distinguiría solo con supernovas.

## Qué queda libre

No encontré ningún trabajo que haga estas tres cosas juntas:

1. exigir que el error, además de fabricar señal, **pase inadvertido**, con una probabilidad de detección calculada;
2. usar los **márgenes publicados** para cada fuente de error, en vez de una cota genérica;
3. aplicarlo a los **datos actuales** (DES-Dovekie, Pantheon+, DESI DR2) y a la señal observada.

**Novedad: media** (antes la estimé en media-alta). Es una extensión con aplicación nueva, no un método inventado desde cero.

## Consecuencias para el proyecto

- Citar a Samsing y Linder como origen del peor caso.
- Añadir una prueba a la fase 3: sin límite de huella y con cotas uniformes, nuestro método debe dar un escalón como el suyo.
- Vigilar **Unite** (2609.05053), que une Pantheon+ y DES en 2884 supernovas. Sus autores dicen que publicarán los datos cuando se acepte el artículo.

## Límites de esta revisión

- De MNRAS stag1868 solo leí el resumen: la revista bloquea la descarga automática.
- De los demás leí el texto principal. No revisé a fondo los apéndices ni las figuras.
- No leí Huterer y Takada (2005); lo cito a través de March y otros.
- No encontrar un trabajo no demuestra que no exista.
