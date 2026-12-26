# Fase 2: mapa de ceguera

Tabla completa en `resultados/mapa.md`. Aquí, lo principal para DES-Dovekie + DESI DR2 + CMB comprimido.

## Resultado

**Los errores que DES publica no bastan para fabricar la señal.** Ninguna de sus 24 fuentes lo logra por debajo de 8,6 veces su margen. La peor combinación de todas necesita 6,4 márgenes, y entonces se detectaría el 92 % de las veces.

**Un error simple que no esté en esa lista sí podría hacerlo:**

| Error | Amplitud necesaria | Frente al margen implícito | Se detecta |
|---|---|---|---|
| Desfase en z < 0,1 | 0,048 mag | 2,7 veces | 62 % |
| Deriva lineal con z | 0,077 mag por unidad de z | 3,2 veces | 47 % |
| Deriva logarítmica | 0,103 mag por unidad de ln(1+z) | 3,0 veces | 32 % |

La deriva logarítmica es el mayor punto ciego encontrado: fabrica toda la señal y pasa inadvertida dos de cada tres veces.

## Cómo leerlo

- **Margen implícito:** cuánto permiten ya los errores publicados que varíe esa forma. Es una proyección, no un valor que DES publique.
- **Se detecta:** potencia de la mejor prueba posible, con la forma del error conocida y un 5 % de falsas alarmas. Una prueba real lo haría peor.
- **Fabricar la señal** es fabricarla en promedio, en un universo sin energía oscura variable y sin contar el azar.

## Límites

- En los errores con asterisco la aproximación lineal no vale a la amplitud necesaria, así que se recalcularon con el ajuste exacto. Ninguno está entre los más peligrosos con la covarianza total.
- La covarianza total ya descuenta los errores publicados; por eso fabrican tan poca señal con ella. Con la covarianza estadística la señal observada sube a Δχ² = 29,0, y la peor combinación la alcanza con 3,0 márgenes, aunque dejaría una huella de 17σ.
- Se supone que los márgenes de DES son correctos e independientes entre fuentes.
- No se ha hecho ninguna prueba de detección sobre los datos reales: eso queda para la fase 4. Esto no dice si la energía oscura cambia.
- Pantheon+ también publica un desglose por fuentes, pero no se ha usado.
