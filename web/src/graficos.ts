import type { Datos, Estado } from './modelo'
import { nombre, textos, type Idioma } from './textos'

const NS = 'http://www.w3.org/2000/svg'

function nodo(tipo: string, atributos: Record<string, string | number>, texto?: string): SVGElement {
  const e = document.createElementNS(NS, tipo)
  for (const [k, v] of Object.entries(atributos)) e.setAttribute(k, String(v))
  if (texto !== undefined) e.textContent = texto
  return e
}

function lienzo(caja: HTMLElement, alto: number, titulo: string): { svg: SVGElement; ancho: number } {
  const ancho = Math.max(280, caja.clientWidth)
  const svg = nodo('svg', { viewBox: `0 0 ${ancho} ${alto}`, width: ancho, height: alto, role: 'img', 'aria-label': titulo })
  caja.replaceChildren(svg)
  return { svg, ancho }
}

const camino = (p: [number, number][]) => p.map(([x, y], i) => `${i ? 'L' : 'M'}${x.toFixed(1)} ${y.toFixed(1)}`).join('')

const TOPE = 2 // el eje vertical llega al 200 % de la senal

export function plano(caja: HTMLElement, idioma: Idioma, actual: Estado, camino_: Estado[], porcentaje: (x: number) => string): void {
  const t = textos[idioma]
  const alto = Math.min(460, Math.max(320, caja.clientWidth * 0.72))
  const { svg, ancho } = lienzo(caja, alto, `${t.ejeY}; ${t.ejeX}`)
  const m = { i: 52, d: 14, a: 14, b: 46 }
  const x = (v: number) => m.i + v * (ancho - m.i - m.d)
  const y = (v: number) => alto - m.b - (Math.min(v, TOPE) / TOPE) * (alto - m.a - m.b)

  svg.append(nodo('rect', { class: 'ciega', x: x(0), y: y(TOPE), width: x(0.5) - x(0), height: y(1) - y(TOPE) }))
  svg.append(nodo('text', { class: 'ciega-texto', x: x(0) + 14, y: y(TOPE) + 28 }, t.zona))
  for (const v of [0, 0.25, 0.5, 0.75, 1]) {
    svg.append(nodo('line', { class: 'rejilla', x1: x(v), x2: x(v), y1: y(0), y2: y(v < 0.5 ? 1 : TOPE) }))
    svg.append(nodo('text', { class: 'marca', x: x(v), y: y(0) + 18, 'text-anchor': v === 1 ? 'end' : 'middle' }, porcentaje(v)))
  }
  for (const v of [0, 0.5, 1, 1.5, 2]) {
    svg.append(nodo('line', { class: v === 1 ? 'rejilla fuerte' : 'rejilla', x1: x(v > 1 ? 0.5 : 0), x2: x(1), y1: y(v), y2: y(v) }))
    svg.append(nodo('text', { class: 'marca', x: m.i - 8, y: y(v) + 4, 'text-anchor': 'end' }, porcentaje(v)))
  }
  svg.append(nodo('text', { class: 'marca', x: x(1), y: y(1) - 7, 'text-anchor': 'end' }, t.toda))
  svg.append(nodo('text', { class: 'eje', x: x(0.5), y: alto - 6, 'text-anchor': 'middle' }, t.ejeX))

  const dentro = camino_.filter((e) => e.senal <= TOPE)
  if (dentro.length > 1) svg.append(nodo('path', { class: 'trayecto', d: camino(dentro.map((e) => [x(e.deteccion), y(e.senal)])) }))
  svg.append(nodo('circle', { class: 'punto', cx: x(actual.deteccion), cy: y(actual.senal), r: 11 }))
  if (actual.senal > TOPE) svg.append(nodo('text', { class: 'fuera', x: x(actual.deteccion) - 18, y: y(TOPE) + 5, 'text-anchor': 'end' }, `${porcentaje(actual.senal)} ↑`))
}

export function formas(caja: HTMLElement, idioma: Idioma, z: number[], error: number[], senal: number[], numero: (x: number, d: number) => string): void {
  const t = textos[idioma]
  const alto = 280
  const { svg, ancho } = lienzo(caja, alto, t.forma)
  const m = { i: 52, d: 14, a: 30, b: 46 }
  const tope = Math.ceil(Math.max(0.03, ...error.map(Math.abs), ...senal.map(Math.abs)) / 0.02) * 0.02
  const [z0, z1] = [Math.log(z[0]), Math.log(z[z.length - 1])]
  const x = (v: number) => m.i + ((Math.log(v) - z0) / (z1 - z0)) * (ancho - m.i - m.d)
  const y = (v: number) => m.a + ((tope - v) / (2 * tope)) * (alto - m.a - m.b)

  for (const v of [-tope, -tope / 2, 0, tope / 2, tope]) {
    svg.append(nodo('line', { class: v === 0 ? 'rejilla fuerte' : 'rejilla', x1: x(z[0]), x2: x(z[z.length - 1]), y1: y(v), y2: y(v) }))
    svg.append(nodo('text', { class: 'marca', x: m.i - 8, y: y(v) + 4, 'text-anchor': 'end' }, numero(v, tope < 0.1 ? 3 : 2)))
  }
  for (const v of [0.03, 0.1, 0.3, 0.6, 1]) {
    if (v < z[0] || v > z[z.length - 1]) continue
    svg.append(nodo('text', { class: 'marca', x: x(v), y: alto - m.b + 18, 'text-anchor': 'middle' }, numero(v, v < 0.1 ? 2 : 1)))
  }
  svg.append(nodo('text', { class: 'eje', x: x(Math.sqrt(z[0] * z[z.length - 1])), y: alto - 6, 'text-anchor': 'middle' }, t.ejeZ))
  svg.append(nodo('path', { class: 'linea-senal', d: camino(z.map((v, i) => [x(v), y(senal[i])])) }))
  svg.append(nodo('path', { class: 'linea-error', d: camino(z.map((v, i) => [x(v), y(error[i])])) }))

  // leyenda: el trazo identifica cada linea aunque no se distingan los colores
  svg.append(nodo('line', { class: 'linea-error', x1: m.i, x2: m.i + 24, y1: 12, y2: 12 }))
  svg.append(nodo('text', { class: 'eje', x: m.i + 30, y: 16 }, t.linError))
  svg.append(nodo('line', { class: 'linea-senal', x1: m.i + 130, x2: m.i + 154, y1: 12, y2: 12 }))
  svg.append(nodo('text', { class: 'eje', x: m.i + 160, y: 16 }, t.linSenal))

  const guia = nodo('line', { class: 'guia', y1: m.a, y2: alto - m.b, visibility: 'hidden' })
  svg.append(guia)
  const nota = document.createElement('div')
  nota.className = 'nota'
  nota.hidden = true
  caja.append(nota)
  svg.addEventListener('pointermove', (ev) => {
    const px = (ev as PointerEvent).clientX - svg.getBoundingClientRect().left
    let i = 0
    z.forEach((v, k) => { if (Math.abs(x(v) - px) < Math.abs(x(z[i]) - px)) i = k })
    guia.setAttribute('x1', String(x(z[i])))
    guia.setAttribute('x2', String(x(z[i])))
    guia.setAttribute('visibility', 'visible')
    nota.hidden = false
    nota.textContent = `z ${numero(z[i], 2)} · ${t.linError} ${numero(error[i], 3)} · ${t.linSenal} ${numero(senal[i], 3)}`
    nota.style.left = `${Math.min(Math.max(x(z[i]), 120), ancho - 120)}px`
  })
  svg.addEventListener('pointerleave', () => { guia.setAttribute('visibility', 'hidden'); nota.hidden = true })
}

export function reales(caja: HTMLElement, idioma: Idioma, d: Datos, numero: (x: number, d: number) => string): void {
  const t = textos[idioma]
  const filas = d.formas.filter((f) => f.familia === 'principal')
  const estrecho = caja.clientWidth < 620
  const paso = estrecho ? 46 : 32
  const alto = filas.length * paso + 60
  const { svg, ancho } = lienzo(caja, alto, t.realesEje)
  const [izq, der] = estrecho ? [8, 8] : [210, 130]
  const [min, max] = [-2, 1.5]
  const x = (v: number) => izq + ((v - min) / (max - min)) * (ancho - izq - der)
  for (const v of [-2, -1, 0, 1]) {
    svg.append(nodo('line', { class: v === 1 ? 'limite' : v === 0 ? 'rejilla fuerte' : 'rejilla', x1: x(v), x2: x(v), y1: 24, y2: alto - 30 }))
    svg.append(nodo('text', { class: 'marca', x: x(v), y: alto - 12, 'text-anchor': v === -2 ? 'start' : 'middle' }, numero(v, 0)))
  }
  svg.append(nodo('text', { class: 'marca', x: x(1), y: 14, 'text-anchor': 'middle' }, t.toda))
  filas.forEach((f, i) => {
    const y = 24 + paso * (i + (estrecho ? 0.72 : 0.5))
    const centro = f.amplitud / f.necesaria
    const lado = (1.959964 * f.error) / Math.abs(f.necesaria)
    const abierto = f.decision === 'no concluyente'
    const g = nodo('g', { class: abierto ? 'fila abierta' : 'fila' })
    const desde = Math.max(min, centro - lado)
    g.append(nodo('line', { x1: x(desde), x2: x(Math.min(max, centro + lado)), y1: y, y2: y }))
    if (desde === min) g.append(nodo('path', { d: `M${x(min) + 6} ${y - 5}L${x(min)} ${y}L${x(min) + 6} ${y + 5}` }))
    g.append(nodo('circle', { cx: x(centro), cy: y, r: 5 }))
    const veredicto = t[f.decision as 'descartado' | 'no concluyente']
    if (estrecho) g.append(nodo('text', { x: izq, y: y - 13 }, `${nombre(f.nombre, idioma)} · ${veredicto}`))
    else {
      g.append(nodo('text', { x: 0, y: y + 5 }, nombre(f.nombre, idioma)))
      g.append(nodo('text', { x: ancho, y: y + 5, 'text-anchor': 'end' }, veredicto))
    }
    svg.append(g)
  })
}
