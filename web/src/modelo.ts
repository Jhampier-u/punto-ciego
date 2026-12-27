/** Las mismas formulas que src/puntociego/ceguera.py, sobre matrices ya resumidas. */

export interface Forma {
  nombre: string
  familia: string
  unidad: string
  lineal: boolean
  necesaria: number
  amplitud: number
  error: number
  sigmas: number
  p_global: number
  decision: string
}

export interface Datos {
  senal: number
  supernovas: number
  registro: string
  umbrales: Record<string, number>
  formas: Forma[]
  fabrica: number[][]
  delata: number[][]
  z: number[]
  curvas: number[][]
  curva_senal: number[]
  casos: { amplitudes: number[]; fabricacion: number; huella: number; deteccion: number }[]
}

export interface Estado {
  /** Senal falsa media, como fraccion de la observada. */
  senal: number
  /** Probabilidad de que la mejor prueba posible detecte el error. */
  deteccion: number
  ciego: boolean
}

export const UMBRAL_DETECCION = 0.5
const DOS_COLAS = 1.959963984540054

function cuadratica(m: number[][], a: number[]): number {
  let total = 0
  for (let i = 0; i < a.length; i++) {
    if (a[i] === 0) continue
    for (let j = 0; j < a.length; j++) total += a[i] * m[i][j] * a[j]
  }
  return total
}

/** Distribucion normal acumulada, integrando la densidad con Simpson. */
export function normal(x: number): number {
  if (x < -8) return 0
  if (x > 8) return 1
  const n = 200
  const h = x / n
  let s = 1 + Math.exp((-x * x) / 2)
  for (let i = 1; i < n; i++) s += (i % 2 ? 4 : 2) * Math.exp((-i * h * i * h) / 2)
  return 0.5 + (s * h) / 3 / Math.sqrt(2 * Math.PI)
}

export function potencia(huella: number): number {
  return normal(huella - DOS_COLAS) + normal(-huella - DOS_COLAS)
}

export function fabricacion(d: Datos, a: number[]): number {
  return Math.max(0, cuadratica(d.fabrica, a))
}

export function huella(d: Datos, a: number[]): number {
  return Math.sqrt(Math.max(0, cuadratica(d.delata, a)))
}

export function evalua(d: Datos, a: number[]): Estado {
  const senal = fabricacion(d, a) / d.senal
  const deteccion = potencia(huella(d, a))
  // Los numeros publicados se redondean: un 99,95 % cuenta como toda la senal.
  return { senal, deteccion, ciego: senal >= 0.9995 && deteccion <= UMBRAL_DETECCION + 5e-4 }
}

/** Error medio en cada tramo de distancia, en magnitudes. */
export function curva(d: Datos, a: number[]): number[] {
  return d.curvas.map((fila) => fila.reduce((s, v, i) => s + v * a[i], 0))
}

/** Resta la media: un desfase igual para todas las supernovas no tiene efecto. */
export function centra(v: number[]): number[] {
  const media = v.reduce((s, x) => s + x, 0) / v.length
  return v.map((x) => x - media)
}
