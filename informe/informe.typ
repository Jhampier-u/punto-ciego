// Todas las cifras de resultados se leen de los JSON publicados; no se copian a mano.
#let peor = json("/resultados/peor_caso.json")
#let mapa = json("/resultados/mapa.json").at(0)
#let previo = json("/resultados/registro.json")
#let reales = json("/resultados/datos_reales.json")

#let autor = "Jhampier-u"
#let repo = "https://github.com/Jhampier-u/punto-ciego"

#let f(x, d) = {
  let s = str(calc.round(x, digits: d))
  if d == 0 { return s.replace(".0", "") }
  let partes = s.split(".")
  let decimales = if partes.len() > 1 { partes.at(1) } else { "" }
  partes.at(0) + "." + decimales + "0" * (d - decimales.len())
}
#let pct(x) = f(100 * x, 0) + "%"
#let caso(catalogo, limitada) = peor.busquedas.at(0).casos.find(c => (
  c.catalogo == catalogo and c.huella_limitada == limitada
))
#let error(nombre) = mapa.errores.find(e => e.error == nombre)
#let real(nombre) = reales.familias.principal.find(e => e.forma == nombre)
#let des = caso("fuentes de DES", true)
#let des-libre = caso("fuentes de DES", false)
#let z = caso("cualquier error en z", true)
#let sin = peor.simulaciones.at(0)
#let con = peor.simulaciones.at(1)
#let descartadas = reales.familias.principal.filter(e => e.decision == "descartado").len()
#let maximo = calc.max(..reales.familias.principal.map(e => calc.abs(e.sigmas)))
#assert(reales.familias.principal.all(e => not e.decision.starts-with("detectado")))
#assert(reales.familias.at("fuentes de DES").all(e => e.decision == "descartado"))

#set document(title: "Blind spots in the supernova evidence for evolving dark energy", author: autor, date: none)
#set page(paper: "a4", margin: (x: 2.4cm, y: 2.3cm), numbering: "1")
#set text(font: "Libertinus Serif", size: 10.5pt, lang: "en")
#set par(justify: true, leading: 0.62em)
#set heading(numbering: "1.")
#show heading: it => block(above: 1.4em, below: 0.7em, it)
#show link: it => text(fill: rgb("#8c2414"), it)
#show figure.caption: set text(size: 9.5pt)

#align(center)[
  #text(17pt, weight: "bold")[Blind spots in the supernova evidence\ for evolving dark energy]
  #v(0.2em)
  #autor #h(0.6em) · #h(0.6em) #link(repo) #h(0.6em) · #h(0.6em) December 2026
  #v(0.1em)
  #text(size: 9.5pt, style: "italic")[Technical report. Not peer reviewed, and not yet read by a cosmologist.]
]

#block(inset: (x: 1.2em, y: 0.6em))[
  *Abstract.* Combined baryon acoustic oscillation, supernova and cosmic microwave background data prefer dark energy that evolves. I ask which errors in supernova distances could fake that preference _and_ escape detection. For DES-Dovekie, DESI DR2 and a compressed CMB prior (observed preference $Delta chi^2 = #f(mapa.senal, 1)$), I compute how much false signal each error creates and how often the best possible test would notice it. The #des.reparto.len() error sources published by DES, each within its margin and detected at most half of the time, fake at most $Delta chi^2 = #f(des.senal_maxima.at(0), 1)$. An unlisted error that depends only on redshift could fake all of it with $plus.minus #f(z.margen_minimo, 3)$ mag. With shapes, thresholds and decision rules published beforehand, a search of the real data detects none of #reales.familias.principal.len() simple shapes and rules out #descartadas at the size needed. An offset of the nearest supernovae ($z < 0.1$) remains possible.
]

= Question

DESI DR2 with supernovae and the CMB favours $w_0 w_a$CDM over $Lambda$CDM @desi. The strength depends on the supernova sample, and recalibrating the DES supernovae weakened it @dovekie. Several studies measure how far a chosen systematic shifts $w_0$ and $w_a$ @dhawan @sharma @holme, or compare an offset with evolving dark energy through Bayesian evidence @ormondroyd. Samsing and Linder @samsing and March et al. @march searched for the worst error within given bounds, for future surveys.

This report adds one condition: the error must also go unnoticed. It combines that condition with the margins DES publishes for each source and with current data. I found no earlier work that does the three together, although a search cannot prove there is none. The search for a worst case is not new.

= Method

*Data.* DES-Dovekie supernovae with their total covariance @dovekie, DESI DR2 BAO @desi, and a compressed CMB prior. The compressed prior lowers the observed preference: I obtain $Delta chi^2 = #f(mapa.senal, 1)$.

*Two numbers per error.* Let $g$ be the pattern an error leaves on the distances, in magnitudes, and $a$ its amplitude. Both models are linearised at the best $Lambda$CDM fit. With $P_0$ and $P_1$ the matrices that give the minimum $chi^2$ of $Lambda$CDM and $w_0 w_a$CDM as quadratic forms of the residuals,
$ "fabrication" = a^2 g^T (P_0 - P_1) g, quad quad "footprint" = |a| sqrt(g^T P_1 g). $
Fabrication is the average false $Delta chi^2$ in a universe where dark energy is constant. The footprint is the significance, in $sigma$, at which a test that knows the shape would see the error with $w_0 w_a$CDM left free. It sets the detection probability at a 5% false alarm rate. A _blind spot_ fakes the whole signal and is detected at most half of the time.

*Worst case.* Errors are combined to maximise fabrication, with each amplitude inside its margin and the footprint limited to 50% detection. Because $w_0 w_a$CDM adds two parameters, fabrication has rank two. For each direction in that plane the problem is convex, and its dual gives an upper bound. Bound and solution differ by less than 0.4%.

= Which errors could do it

#figure(
  table(
    columns: 5,
    align: (left, right, right, right, right),
    stroke: none,
    table.hline(),
    table.header([Error], [Size needed], [vs. implied margin], [Footprint], [Detected]),
    table.hline(stroke: 0.5pt),
    ..(
      ("desfase z<0.05", "Offset, z < 0.05", "mag"),
      ("desfase z<0.1", "Offset, z < 0.1", "mag"),
      ("desfase z>0.3", "Offset, z > 0.3", "mag"),
      ("deriva lineal", "Linear drift", "mag per unit z"),
      ("deriva logaritmica", "Logarithmic drift", "mag per unit ln(1+z)"),
    ).map(((k, n, u)) => {
      let e = error(k)
      (n, [#f(e.amplitud_necesaria, 3) #u], [#f(e.margenes_necesarios, 1)×], [#f(e.huella, 1)$sigma$], pct(e.deteccion))
    }).flatten(),
    table.hline(),
  ),
  caption: [Simple errors at the size that fakes the whole signal on average. The implied margin is my estimate of how much the published sources already allow that shape to vary; DES does not publish it.],
) <simple>

*Published sources are not enough.* If each DES source stays within its margin and the total is detected at most half of the time, the false signal is at most #f(des.senal_maxima.at(0), 1) of #f(mapa.senal, 1). Faking all of it needs margins #f(des.margen_minimo, 1) times larger, or #f(des-libre.margen_minimo, 1) times if detection does not matter.

*An unlisted error could be.* A logarithmic drift is the best hidden of the simple shapes: it is detected #pct(error("deriva logaritmica").deteccion) of the time (@simple). Among all errors that depend only on redshift, the worst needs $plus.minus #f(z.margen_minimo, 3)$ mag, #f(z.veces_implicito, 1) times its implied margin (@worst). Below about that size, no such error fakes the whole signal on average, detected or not.

#figure(
  image("fig-worst.svg", width: 92%),
  caption: [The worst error in $z$ that is detected half of the time, against the difference between the best $w_0 w_a$CDM and $Lambda$CDM fits. Averages in bins with equal numbers of supernovae.],
) <worst>

*Checks.* Without the detection limit, the worst error is a single step, as in @samsing. In #sin.universos simulated universes per case with full nonlinear fits, false alarms are #f(100 * sin.detecta, 1)% (expected 5%) and the worst case is detected #f(100 * con.detecta, 1)% of the time (expected #f(100 * con.detecta_formula, 1)%). With that error present, #pct(con.supera_sin_detectar) of universes show a signal at least as large as the observed one with no alarm, against #f(100 * sin.supera_sin_detectar, 1)% with no error.

= Search in the real data

The shapes, thresholds, decision rules and wording of each possible conclusion were published #link(repo + "/releases/tag/registro-fase-4")[as a tagged release] before the search. A shape counts as detected if its family-wise false alarm probability is below 5% (#f(previo.familias.principal.umbral_sigmas, 2)$sigma$ for the main family). It counts as ruled out if it is not detected and its 97.5% upper limit lies below the size that fakes the whole signal.

*Nothing is detected.* The largest deviation in the main family is #f(maximo, 2)$sigma$. Of the #reales.familias.principal.len() shapes, #descartadas are ruled out, each on its own (@real). Two are inconclusive: an offset at $z < 0.1$, fitted at $#f(real("desfase z<0.1").amplitud, 3) plus.minus #f(real("desfase z<0.1").error, 3)$ mag when #f(real("desfase z<0.1").necesaria, 3) is needed, and an offset of survey 10. In the secondary family, all #reales.familias.at("fuentes de DES").len() DES sources are ruled out at the size needed.

#figure(
  image("fig-real.svg", width: 92%),
  caption: [Fitted amplitude of each shape with $w_0 w_a$CDM left free. Zero means no error; one means an error large enough to fake the whole signal.],
) <real>

*Little power where it matters.* Searching for many shapes at once needs a stricter threshold than testing a single one. The registration stated beforehand that the worst case would be detected only #pct(previo.familias.principal.formas.find(x => x.forma == "peor caso en z").detectaria_si_existe) of the time if present, and the logarithmic drift #pct(previo.familias.principal.formas.find(x => x.forma == "deriva logaritmica").detectaria_si_existe).

*Deviations and prior knowledge.* The first attempt to open the data stopped before computing anything: a checksum treated $0.0$ and $-0.0$ as different, and their sign depends on the number of threads. The unchanged code reproduced the registration exactly with eight threads and was run that way. The blinding was not perfect. I already knew the observed signal, had looked at the influence of single supernovae, and had read of a possible offset of $+0.038 plus.minus 0.018$ mag in this sample @holme.

= What this does not show

- It does not say whether dark energy evolves.
- "Ruled out" applies to one shape at one size. Smaller errors, combinations and other shapes remain possible.
- Faking the signal is defined on average; in a single universe, chance adds to it or removes from it.
- The detection probabilities assume the shape is known. A real search does worse.
- The total covariance already accounts for the published sources, which is part of why they fake so little.
- Results rest on one supernova sample, a compressed CMB prior, a linear approximation and the published margins being correct.

= Reproducing it

The repository downloads the public data, checks it against stored checksums and recomputes every number: `uv sync`, then `uv run` with `puntociego-datos`, `puntociego-mapa`, `puntociego-peor` and `puntociego-verifica`; the last one compares everything with the published files. Figures and numbers in this report are read from the published result files. Code and text were written with the assistance of Claude (Anthropic).

#bibliography("referencias.yml", style: "ieee")
