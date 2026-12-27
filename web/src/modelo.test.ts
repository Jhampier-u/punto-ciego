import { readFileSync } from 'node:fs'
import { describe, expect, it } from 'vitest'
import { centra, type Datos, evalua, fabricacion, huella, normal, potencia } from './modelo'
import { nombre, textos } from './textos'

const d: Datos = JSON.parse(readFileSync('public/datos.json', 'utf8'))
const solo = (n: string) =>
  d.formas.map((f) => (f.nombre === n ? f.necesaria : 0))

describe('coincide con Python', () => {
  it.each(d.casos.map((c, i) => [i, c] as const))('combinacion %i', (_, c) => {
    expect(fabricacion(d, c.amplitudes) / c.fabricacion).toBeCloseTo(1, 5)
    expect(huella(d, c.amplitudes) / c.huella).toBeCloseTo(1, 5)
    expect(potencia(c.huella)).toBeCloseTo(c.deteccion, 6)
  })
})

it('normal acumulada', () => {
  expect(normal(0)).toBeCloseTo(0.5, 12)
  expect(normal(1.959963984540054)).toBeCloseTo(0.975, 9)
  expect(normal(-9)).toBe(0)
})

it('sin error solo quedan las falsas alarmas', () => {
  const e = evalua(d, d.formas.map(() => 0))
  expect(e.senal).toBe(0)
  expect(e.deteccion).toBeCloseTo(0.05, 9)
  expect(e.ciego).toBe(false)
})

it('reproduce los puntos ciegos publicados', () => {
  expect(evalua(d, solo('deriva logaritmica')).ciego).toBe(true)
  expect(evalua(d, solo('deriva logaritmica')).deteccion).toBeCloseTo(0.32, 1)
  expect(evalua(d, solo('peor caso en z')).ciego).toBe(true)
  expect(evalua(d, solo('desfase z<0.1')).ciego).toBe(false)
  expect(evalua(d, solo('desfase z<0.1')).senal).toBeCloseTo(1, 5)
})

it('centrar no cambia la forma', () => {
  expect(centra([1, 2, 3])).toEqual([-1, 0, 1])
})

it('los dos idiomas tienen los mismos textos y nombran cada error', () => {
  expect(Object.keys(textos.en)).toEqual(Object.keys(textos.es))
  for (const f of d.formas) {
    if (f.familia !== 'principal') continue
    expect(nombre(f.nombre, 'es')).not.toBe(f.nombre)
    expect(nombre(f.nombre, 'en')).not.toBe(f.nombre)
  }
})
