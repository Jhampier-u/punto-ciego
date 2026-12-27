import '@fontsource-variable/atkinson-hyperlegible-next'
import '@fontsource-variable/atkinson-hyperlegible-mono'
import './estilo.css'
import { formas, plano, reales } from './graficos'
import { centra, curva, evalua, type Datos, type Forma } from './modelo'
import { nombre, textos, unidad, type Idioma } from './textos'

const REPO = 'https://github.com/Jhampier-u/punto-ciego'
const PASOS = 200

type Hijo = Node | string
function el<K extends keyof HTMLElementTagNameMap>(tipo: K, props: Partial<HTMLElementTagNameMap[K]> = {}, ...hijos: Hijo[]): HTMLElementTagNameMap[K] {
  const e = Object.assign(document.createElement(tipo), props)
  e.append(...hijos)
  return e
}

const pedido = new URLSearchParams(location.search).get('lang')
let idioma: Idioma = pedido === 'es' || pedido === 'en' ? pedido : navigator.language.startsWith('es') ? 'es' : 'en'

function inicia(d: Datos): void {
  const amplitudes = d.formas.map(() => 0)
  const indice = (n: string) => d.formas.findIndex((f) => f.nombre === n)
  const deja = (n: string | null) => {
    amplitudes.fill(0)
    if (n) amplitudes[indice(n)] = d.formas[indice(n)].necesaria
  }
  deja('deriva logaritmica')

  function pinta(): void {
    const t = textos[idioma]
    document.documentElement.lang = idioma
    const numero = (x: number, dec: number) => (Object.is(x, -0) ? 0 : x).toLocaleString(idioma, { minimumFractionDigits: dec, maximumFractionDigits: dec })
    const porcentaje = (x: number) => (idioma === 'es' ? `${numero(100 * x, 0)} %` : `${numero(100 * x, 0)}%`)
    const tamano = (f: Forma, v: number) => `${numero(v, f.familia === 'principal' ? 3 : 1)} ${unidad(f.unidad, idioma)}`

    const veredicto = el('p', { className: 'veredicto' })
    const lectura = el('p', { className: 'lectura' })
    const cajaPlano = el('div', { className: 'grafico' })
    const cajaForma = el('div', { className: 'grafico' })
    const cajaReales = el('div', { className: 'grafico' })
    const controles: (() => void)[] = []

    const refresca = () => {
      const estado = evalua(d, amplitudes)
      const vacio = amplitudes.every((a) => a === 0)
      veredicto.textContent = vacio ? t.nada : estado.ciego ? t.ciego : estado.senal < 0.9995 ? t.corto : t.visible
      veredicto.classList.toggle('ciego', estado.ciego)
      const dudoso = d.formas.some((f, i) => !f.lineal && Math.abs(amplitudes[i]) > 0.5 * Math.abs(f.necesaria))
      lectura.textContent = t.lectura(porcentaje(estado.senal), porcentaje(estado.deteccion)) + (dudoso ? ` ${t.aviso}` : '')
      const trayecto = vacio ? [] : Array.from({ length: 121 }, (_, i) => evalua(d, amplitudes.map((a) => (a * i) / 30)))
      plano(cajaPlano, idioma, estado, trayecto, porcentaje)
      formas(cajaForma, idioma, d.z, centra(curva(d, amplitudes)), centra(d.curva_senal), numero)
      controles.forEach((f) => f())
    }

    const control = (f: Forma, i: number) => {
      const tope = f.familia === 'principal' ? 1.5 * Math.abs(f.necesaria) : 10
      const valor = el('output')
      const barra = el('input', { type: 'range', id: `error-${i}`, min: String(-PASOS), max: String(PASOS), step: '1' })
      barra.addEventListener('input', () => { amplitudes[i] = (Number(barra.value) / PASOS) * tope; refresca() })
      controles.push(() => {
        barra.value = String(Math.round((amplitudes[i] / tope) * PASOS))
        barra.style.setProperty('--v', `${50 + (50 * amplitudes[i]) / tope}%`)
        valor.textContent = tamano(f, amplitudes[i])
        barra.setAttribute('aria-valuetext', valor.textContent)
        fila.classList.toggle('activo', amplitudes[i] !== 0)
      })
      const fila = el('label', { className: 'control', htmlFor: barra.id }, el('span', {}, nombre(f.nombre, idioma)), valor, barra)
      return fila
    }
    const lista = (familia: string) => d.formas.flatMap((f, i) => (f.familia === familia ? [control(f, i)] : []))
    const ejemplo = (texto: string, clave: string | null) => {
      const b = el('button', { type: 'button' }, texto)
      b.addEventListener('click', () => { deja(clave); refresca() })
      return b
    }
    const cambia = el('button', { type: 'button', className: 'idioma', lang: idioma === 'es' ? 'en' : 'es' }, t.otroIdioma)
    cambia.addEventListener('click', () => {
      idioma = idioma === 'es' ? 'en' : 'es'
      history.replaceState(null, '', `?lang=${idioma}`)
      pinta()
      document.querySelector<HTMLElement>('.idioma')?.focus()
    })
    const cruz = el('div', { className: 'ojo', ariaHidden: 'true' }, el('span', { className: 'cruz' }), el('span', { className: 'mancha' }))
    const resultado = el('div', { className: 'resultado', ariaLive: 'polite' }, veredicto, lectura)

    document.querySelector('#app')!.replaceChildren(
      el('header', {},
        el('nav', {}, el('a', { href: REPO }, t.codigo), cambia),
        el('h1', {}, t.titulo),
        el('p', { className: 'pregunta' }, t.pregunta),
        cruz,
        el('p', { className: 'prueba' }, t.prueba)),
      el('main', {},
        el('section', { className: 'instrumento' },
          el('div', { className: 'intro' }, el('h2', {}, t.explorar), el('p', {}, t.explorarTexto)),
          el('div', { className: 'vista' }, resultado, el('p', { className: 'rotulo' }, t.ejeY), cajaPlano),
          el('div', { className: 'mandos' },
            el('div', { className: 'ejemplos', role: 'group', ariaLabel: t.ejemplos },
              ejemplo(t.ejLog, 'deriva logaritmica'), ejemplo(t.ejPeor, 'peor caso en z'), ejemplo(t.ejCerca, 'desfase z<0.1'), ejemplo(t.ejLejos, 'desfase z>0.6'), ejemplo(t.limpiar, null)),
            el('h3', {}, t.controles), ...lista('principal'),
            el('details', {}, el('summary', {}, t.controlesDes), ...lista('fuentes de DES')))),
        el('section', {}, el('h2', {}, t.forma), el('p', {}, t.formaTexto), el('p', { className: 'rotulo' }, t.ejeMag), cajaForma),
        el('section', {}, el('h2', {}, t.reales), el('p', {}, t.realesTexto), cajaReales, el('p', { className: 'rotulo' }, t.realesEje),
          el('details', {}, el('summary', {}, t.tabla), el('div', { className: 'tabla' }, el('table', {},
            el('thead', {}, el('tr', {}, ...[t.colError, t.colMedido, t.colNecesario, t.colDecision].map((c) => el('th', { scope: 'col' }, c)))),
            el('tbody', {}, ...d.formas.map((f) => el('tr', {},
              el('th', { scope: 'row' }, nombre(f.nombre, idioma)),
              el('td', {}, `${numero(f.amplitud, 3)} ± ${numero(f.error, 3)} ${unidad(f.unidad, idioma)}`),
              el('td', {}, tamano(f, f.necesaria)),
              el('td', {}, t[f.decision as 'descartado' | 'no concluyente'])))))))),
        el('section', {}, el('h2', {}, t.limites), el('ul', {}, ...t.lista.map((x) => el('li', {}, x))))),
      el('footer', {},
        el('a', { href: `${REPO}/releases/tag/registro-fase-4` }, t.registro),
        el('a', { href: `${REPO}/blob/main/informe/informe.pdf` }, t.informe),
        el('a', { href: REPO }, t.codigo)))
    redibuja = () => { refresca(); reales(cajaReales, idioma, d, numero) }
    redibuja()
  }

  let redibuja = () => {}
  pinta()
  let ancho = innerWidth
  addEventListener('resize', () => { if (innerWidth !== ancho) { ancho = innerWidth; redibuja() } })
}

const r = await fetch(`${import.meta.env.BASE_URL}datos.json`)
if (!r.ok) throw new Error(`datos.json: ${r.status}`)
inicia(await r.json())
