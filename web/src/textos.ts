export type Idioma = 'es' | 'en'

const es = {
  titulo: 'Punto Ciego',
  pregunta: '¿Qué errores en las supernovas podrían imitar una energía oscura que cambia, sin que nadie los note?',
  prueba:
    'Tu ojo también tiene uno. Cierra el izquierdo, mira la cruz y acércate despacio: el punto rojo desaparece.',
  otroIdioma: 'English',
  codigo: 'Código',
  explorar: 'Prueba un error',
  explorarTexto:
    'Las supernovas miden distancias. Mueve un control para falsear su brillo en un universo donde la energía oscura no cambia, y mira qué se vería.',
  ejemplos: 'Ejemplos',
  ejLog: 'El más escondido',
  ejPeor: 'El peor posible',
  ejCerca: 'Las cercanas',
  ejLejos: 'Uno que se nota',
  limpiar: 'Quitar errores',
  controles: 'Errores simples',
  controlesDes: 'Errores publicados por DES (24)',
  margenes: 'márgenes',
  mag: 'mag',
  ejeX: 'Probabilidad de detectarlo',
  ejeY: 'Señal falsa, en % de la observada',
  zona: 'Zona ciega',
  toda: 'toda la señal',
  lectura: (s: string, p: string) =>
    `Fabrica el ${s} de la señal observada. La mejor prueba posible lo detectaría el ${p} de las veces.`,
  ciego: 'Punto ciego',
  visible: 'Se nota más de la mitad de las veces',
  corto: 'No basta para fabricar la señal',
  nada: 'Sin errores',
  aviso: 'A este tamaño la cuenta rápida deja de ser fiable.',
  forma: 'La forma del error',
  formaTexto:
    'Por qué cuesta verlo: el error se parece a lo que haría una energía oscura variable. Medias por tramos de distancia, sin el desfase común.',
  ejeZ: 'Desplazamiento al rojo z',
  ejeMag: 'Cambio de brillo (mag)',
  linError: 'tu error',
  linSenal: 'señal observada',
  reales: '¿Está alguno en los datos reales?',
  realesTexto:
    'Las formas, los umbrales y las reglas se publicaron antes de mirar. Se buscaron una sola vez en DES-Dovekie. No se detectó ninguno. Eso no demuestra que no los haya.',
  realesEje: 'Tamaño medido, como fracción del que fabricaría toda la señal (intervalo del 95 %)',
  descartado: 'descartado',
  'no concluyente': 'no concluyente',
  tabla: 'Ver los 35 errores en una tabla',
  colError: 'Error',
  colMedido: 'Medido ± 1σ',
  colNecesario: 'Necesario',
  colDecision: 'Decisión',
  limites: 'Qué no dice esta página',
  lista: [
    'No dice si la energía oscura cambia.',
    '«Fabricar la señal» significa hacerlo en promedio, sin contar el azar.',
    'La probabilidad supone que ya se conoce la forma del error. Una búsqueda real lo haría peor.',
    '«Descartado» se refiere a esa forma con ese tamaño, no a errores más pequeños ni a combinaciones.',
    'Datos: DES-Dovekie, DESI DR2 y un resumen del CMB. Cuenta lineal, válida para errores pequeños.',
    'No lo ha revisado ningún cosmólogo.',
  ],
  registro: 'Registro previo',
  informe: 'Informe técnico (en inglés)',
}

const en: typeof es = {
  titulo: 'Punto Ciego',
  pregunta: 'Which supernova errors could pass for evolving dark energy without anyone noticing?',
  prueba:
    'Your eye has a blind spot too. Close the left one, look at the cross and move closer slowly: the red dot vanishes.',
  otroIdioma: 'Español',
  codigo: 'Code',
  explorar: 'Try an error',
  explorarTexto:
    'Supernovae measure distances. Move a slider to distort their brightness in a universe where dark energy does not change, and see what an observer would find.',
  ejemplos: 'Examples',
  ejLog: 'The best hidden',
  ejPeor: 'The worst possible',
  ejCerca: 'Nearby ones',
  ejLejos: 'One that shows',
  limpiar: 'Remove errors',
  controles: 'Simple errors',
  controlesDes: 'Errors published by DES (24)',
  margenes: 'margins',
  mag: 'mag',
  ejeX: 'Chance of detecting it',
  ejeY: 'False signal, % of the observed one',
  zona: 'Blind zone',
  toda: 'whole signal',
  lectura: (s, p) =>
    `It fakes ${s} of the observed signal. The best possible test would detect it ${p} of the time.`,
  ciego: 'Blind spot',
  visible: 'Noticed more than half the time',
  corto: 'Not enough to fake the signal',
  nada: 'No errors',
  aviso: 'At this size the quick calculation is no longer reliable.',
  forma: 'The shape of the error',
  formaTexto:
    'Why it is hard to see: the error looks like what evolving dark energy would do. Averages in distance bins, with the common offset removed.',
  ejeZ: 'Redshift z',
  ejeMag: 'Change in brightness (mag)',
  linError: 'your error',
  linSenal: 'observed signal',
  reales: 'Is any of them in the real data?',
  realesTexto:
    'The shapes, thresholds and rules were published before looking. DES-Dovekie was searched only once. None was detected. That does not prove there are none.',
  realesEje: 'Measured size, as a fraction of what would fake the whole signal (95% interval)',
  descartado: 'ruled out',
  'no concluyente': 'inconclusive',
  tabla: 'See all 35 errors in a table',
  colError: 'Error',
  colMedido: 'Measured ± 1σ',
  colNecesario: 'Needed',
  colDecision: 'Decision',
  limites: 'What this page does not say',
  lista: [
    'It does not say whether dark energy changes.',
    '“Faking the signal” means doing so on average, leaving chance aside.',
    'The probability assumes the shape of the error is already known. A real search would do worse.',
    '“Ruled out” refers to that shape at that size, not to smaller errors or combinations.',
    'Data: DES-Dovekie, DESI DR2 and a CMB summary. Linear calculation, valid for small errors.',
    'No cosmologist has reviewed it.',
  ],
  registro: 'Preregistration',
  informe: 'Technical report',
}

export const textos = { es, en }

const NOMBRES: Record<string, [string, string]> = {
  'desfase z<0.05': ['Desfase en z < 0,05', 'Offset at z < 0.05'],
  'desfase z<0.1': ['Desfase en z < 0,1', 'Offset at z < 0.1'],
  'desfase z>0.3': ['Desfase en z > 0,3', 'Offset at z > 0.3'],
  'desfase z>0.6': ['Desfase en z > 0,6', 'Offset at z > 0.6'],
  'deriva lineal': ['Deriva lineal con z', 'Linear drift with z'],
  'deriva logaritmica': ['Deriva logarítmica', 'Logarithmic drift'],
  'peor caso en z': ['Peor caso en z', 'Worst case in z'],
}

export function nombre(clave: string, idioma: Idioma): string {
  const i = idioma === 'es' ? 0 : 1
  const cartografiado = clave.match(/^desfase cartografiado (\d+)$/)
  if (cartografiado) return [`Desfase del cartografiado ${cartografiado[1]}`, `Offset of survey ${cartografiado[1]}`][i]
  return NOMBRES[clave]?.[i] ?? clave
}

export function unidad(clave: string, idioma: Idioma): string {
  if (clave === 'margenes') return textos[idioma].margenes
  if (clave.startsWith('veces')) return '×'
  if (clave === 'mag por unidad de z') return 'mag/z'
  if (clave.startsWith('mag por')) return 'mag/ln(1+z)'
  return textos[idioma].mag
}
