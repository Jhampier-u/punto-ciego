# Protocolo de la fase 4

Escrito **antes** de contrastar los datos reales de DES-Dovekie. Las cifras fijadas están en `resultados/registro.md`.

## Pregunta

¿Hay en los datos reales rastro de alguno de los errores que podrían fabricar la señal?

## Qué se prueba

- **Familia principal, 11 formas:** los diez errores genéricos de la fase 2 y el peor caso en z de la fase 3.
- **Familia secundaria, 24 formas:** una por cada fuente de error de DES. Se informa aparte y no cambia la conclusión.

Cada estadístico compara los residuos con la forma del error, dejando libres los parámetros de w0waCDM. El umbral se fija para que cada familia dé una falsa alarma el 5 % de las veces, contando todas sus formas.

## Reglas de decisión

| Decisión | Condición |
|---|---|
| Detectado | p de la familia < 5 % y el error empuja hacia la señal observada |
| Detectado en sentido contrario | p de la familia < 5 % y empuja al revés |
| Descartado | No detectado, y el límite superior al 97,5 % queda por debajo del tamaño que fabrica toda la señal |
| No concluyente | Todo lo demás |

El texto de cada conclusión posible ya está escrito en `registro.conclusion`. Si una detección no se mantiene al sustituir el ruido gaussiano por los residuos reales con signos al azar, se declara frágil.

## Qué esperamos poder decir

Poco sobre los puntos ciegos, y se declara de antemano. Si el peor caso existiera, solo se detectaría el 21 % de las veces; la deriva logarítmica, el 10 %. Si no existieran, solo podríamos descartarlos el 50 % y el 32 % de las veces. "No concluyente" es un resultado probable, y confirmaría que el punto ciego existe en la práctica.

## Qué sabíamos ya

Este ciego no es perfecto:

- La señal observada (Δχ² = 10,7) y el mejor ajuste de w0waCDM se conocen desde la fase 1. No adelantan el resultado: los estadísticos son independientes de ellos.
- En la fase 0 se vio la influencia de supernovas individuales.
- La literatura ya publicó un posible desfase de +0,038 ± 0,018 mag en DES-Dovekie (2612.06929), parecido a nuestra forma "desfase z<0.1".

## Compromisos

- Los datos se abren una sola vez, con el código y el registro etiquetados como `registro-fase-4`. El programa se niega si algo ha cambiado.
- Se publica lo que salga. Cualquier análisis posterior se marcará como exploratorio.
- Si aparece un fallo del programa después de abrir, se contará qué falló y se mostrarán el resultado original y el corregido.
- Una etiqueta local no demuestra ante terceros cuándo se escribió. Solo lo haría publicarla antes de abrir.
