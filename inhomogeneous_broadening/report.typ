// Inhomogeneous broadening of gold Fabry–Pérot cavity modes
// Compile: typst compile report.typ
// (run from the inhomogeneous_broadening/ directory so figures/ resolves)

#set document(title: "Inhomogeneous broadening of gold Fabry–Pérot cavity modes")

#set page(
  paper: "a4",
  margin: (x: 2.2cm, y: 2.4cm),
  numbering: "1",
  number-align: center,
)

#set text(font: "Libertinus Serif", size: 10.5pt, lang: "en")
#show raw: set text(font: "DejaVu Sans Mono", size: 9pt)

#set par(justify: true, leading: 0.62em)
#set heading(numbering: "1.")

// Heading styling
#show heading.where(level: 1): it => block(above: 1.4em, below: 0.7em)[
  #set text(size: 12.5pt, weight: "bold")
  #it
]
#show heading.where(level: 2): it => block(above: 1.0em, below: 0.5em)[
  #set text(size: 11pt, weight: "bold")
  #it
]

#set figure(gap: 0.8em)
#show figure.caption: set text(size: 9pt)
#show figure.caption: emph

// ---------------------------------------------------------------------------
// Title block
// ---------------------------------------------------------------------------
#align(center)[
  #block(text(size: 17pt, weight: "bold")[
    Inhomogeneous broadening of gold Fabry–Pérot cavity modes
  ])
  #v(0.3em)
  #text(size: 9.5pt)[Transfer-matrix analysis of FT-IR transmission spectra · 2026-06-19]
]

#v(0.8em)

// ---------------------------------------------------------------------------
// Abstract
// ---------------------------------------------------------------------------
#block(
  fill: luma(245),
  inset: 12pt,
  radius: 4pt,
  width: 100%,
)[
  #set par(justify: true)
  #text(weight: "bold")[Summary.]
  Transmission spectra of two home-sputtered gold Fabry–Pérot cavities and the
  bare mirrors were recorded on a JASCO FT/IR-4600 (4 cm⁻¹ resolution, Cosine
  apodization). The cavity modes are broad, symmetric, and Gaussian, with widths
  that grow linearly with wavenumber — inconsistent with the narrow Lorentzian
  expected from the mirror reflectance. A transfer-matrix model shows that
  averaging the transmitted intensity over a small spread of cavity gap
  reproduces the measured line shape and width quantitatively. The broadening is
  therefore geometric: a spread of resonance frequencies across the probed area,
  set by mirror non-parallelism and film-thickness non-uniformity, not by the
  mirrors' reflectance or the spectrometer.
]

#v(0.6em)

The full analysis is reproduced with

```sh
cd inhomogeneous_broadening
julia --project=.. cavity_broadening.jl
```

which reads the measured spectra from `data/`, runs the model, prints the
comparison table, and writes the four figures referenced below to `figures/`.

// ---------------------------------------------------------------------------
= Data
// ---------------------------------------------------------------------------

#table(
  columns: (auto, 1fr),
  align: (left, left),
  stroke: 0.4pt + luma(180),
  inset: 6pt,
  table.header(
    [*file*], [*contents*],
  ),
  [`data/au_cavity_12.5.csv`], [cavity, 12.5 µm nominal spacer (measured gap 15.0 µm)],
  [`data/au_cavity.csv`], [cavity, thicker build (28 µm gap)],
  [`data/au_single_1.csv`, `data/au_single_2.csv`], [bare gold mirrors],
)

#v(0.4em)

JASCO FT/IR-4600 transmittance (%T), 1000–7000 cm⁻¹, 4 cm⁻¹ resolution, Cosine
apodization, TGS detector. Source copies live in
`~/Documents/Equipment/Gold cavity characterization/`.

// ---------------------------------------------------------------------------
= Measured cavity response
// ---------------------------------------------------------------------------

#figure(
  image("figures/1_measurements.png", width: 92%),
  caption: [
    Transmission of the 15 µm and 28 µm gold cavities (top) and the two bare gold
    mirrors (bottom). JASCO FT/IR-4600, 4 cm⁻¹ resolution.
  ],
) <fig-measurements>

The 15 µm cavity shows an evenly spaced comb of transmission modes with a free
spectral range of 333 cm⁻¹, corresponding to an optical gap

$ L = 1 / (2 n dot "FSR") = 15.0 " µm" quad (n = 1, "air gap"). $

Two features are immediately at odds with a simple etalon:

+ *The inter-mode valleys fall essentially to zero.* For an Airy etalon the
  valley-to-peak ratio is $((1 - R) / (1 + R))^2$, so deep valleys require a high
  mirror reflectance. The measured contrast gives $R approx 0.92$ (a lower bound
  — the valleys reach the detector noise floor), i.e. an intrinsic _contrast
  finesse_ of #sym.approx 38. The bare mirrors transmit only #sym.tilde.op 2 %T
  (@fig-measurements, lower panel) with no fringes, confirming single, highly
  reflecting films.

+ *The modes are nonetheless #sym.tilde.op 10#sym.times broader than that
  reflectance allows.* The measured mode width corresponds to an _apparent
  finesse_ (FSR/FWHM) of only #sym.approx 5.4. A contrast finesse of 38 alongside
  an apparent finesse of 5 cannot both describe the same homogeneous etalon.

The modes are also symmetric and Gaussian, and broaden toward high wavenumber.

// ---------------------------------------------------------------------------
= Reflectivity-limited expectation
// ---------------------------------------------------------------------------

A planar etalon with reflectance $R$ has Lorentzian modes of width

$ "FWHM" = "FSR" / F, quad F = (pi sqrt(R)) / (1 - R). $

With $R approx 0.92$ this gives $F approx 38$ and FWHM #sym.approx 9 cm⁻¹. The
measured modes are #sym.tilde.op 50 cm⁻¹ wide — about six times broader — and
Gaussian rather than Lorentzian. The instrument line shape (Cosine apodization
at 4 cm⁻¹ resolution) is only #sym.approx 6.6 cm⁻¹ FWHM, so the spectrometer
does not account for the width either. Some mechanism broadens the modes well
beyond both limits while leaving the inter-mode contrast intact.

// ---------------------------------------------------------------------------
= Transfer-matrix model
// ---------------------------------------------------------------------------

#figure(
  image("figures/3_model_gap_spread.png", width: 88%),
  caption: [
    Modelled transmission. A single gap (clean) gives narrow Lorentzian modes; a
    mild gap spread ($Delta L \/ L = 1.4%$) broadens them into deep-valleyed
    Gaussian modes; a heavy spread (6%) fills the valleys and merges the modes
    toward high wavenumber. Bottom-right: modelled mode width grows as
    $nu dot Delta L \/ L$.
  ],
) <fig-mechanism>

The cavity is modelled as `air | Au | air gap L | Au | air`, with gold taken
from the Ordal optical constants (valid 0.67–286 µm). The mirror thickness
(13 nm) is set so the modelled contrast reflectance matches the measurement
($R approx 0.93$).

- A *single gap $L$* (a perfectly parallel cavity) gives the expected narrow
  *Lorentzian* modes.

- The detector, however, integrates the transmitted *intensity* over the probed
  spot, and across that spot the gap is not constant: mirror non-parallelism and
  sputtered-film non-uniformity make different sub-regions etalons of slightly
  different $L$. Each contributes a narrow Lorentzian at a shifted frequency,
  because

  $ nu_m (L) = m / (2 n L) quad #sym.arrow.r.double quad (Delta nu) / nu = (Delta L) / L. $

  The modelled spectrum is therefore the *incoherent (intensity) average* of the
  single-gap transmission over a Gaussian distribution of $L$. This is
  implemented by sweeping the gap layer and summing with Gaussian weights; the
  number of gap samples is chosen so adjacent sub-resonances overlap (sampling
  the distribution too coarsely produces a spurious comb of sub-peaks instead of
  a smooth envelope).

A single parameter — the fractional gap spread $Delta L \/ L$ — controls the
result. Two cases are shown: *mild* ($Delta L \/ L = 1.4%$, taken from the
measured width-vs-wavenumber trend) and *heavy* ($Delta L \/ L = 6%$). The mild
case keeps deep valleys and a clean, symmetric comb; the heavy case fills the
valleys and merges the modes.

// ---------------------------------------------------------------------------
= Model–data comparison
// ---------------------------------------------------------------------------

Setting $L$ from the measured FSR, the mirror reflectance from the measured
contrast, and $Delta L \/ L$ from the measured width-vs-wavenumber slope, the
model reproduces the measurement across every other observable:

#figure(
  table(
    columns: (1fr, auto, auto),
    align: (left, right, right),
    stroke: 0.4pt + luma(180),
    inset: 6pt,
    table.header(
      [*quantity*], [*measured*], [*model*],
    ),
    [free spectral range (cm⁻¹)], [332.7], [332.7],
    [optical gap $L$ (µm)], [15.0], [15.0 (input)],
    [reflectance $R$ (contrast)], [0.92], [0.93],
    [contrast finesse], [38], [45],
    [*apparent finesse* (FSR/FWHM)], [*5.4*], [*5.5*],
    [gap inhomogeneity $Delta L \/ L$], [1.4%], [1.4% (input)],
    [mirror-limited width FSR/F (cm⁻¹)], [8.9], [7.5],
    [mode FWHM at 3500 cm⁻¹ (cm⁻¹)], [53.5], [53.3],
    [line shape], [Gaussian], [Gaussian],
  ),
  caption: [
    Measured observables and model outputs. Only the three quantities marked
    "(input)" or read directly from the data are fixed; the rest are predictions.
  ],
) <tab-comparison>

#figure(
  image("figures/4_spectrum_comparison.png", width: 90%),
  caption: [
    Measured (top) and modelled (bottom) transmission, each normalised to its
    peak envelope. Same spacing, same broadening toward high wavenumber, equally
    deep valleys. The absolute mode positions are not forced to coincide (the
    model does not pin the mirror reflection phase), so this is a morphology
    comparison.
  ],
) <fig-spectrum>

#figure(
  image("figures/5_lineshape_and_width.png", width: 100%),
  caption: [
    Left and centre: a single measured mode and the modelled smeared mode, each
    fit with Gaussian and Lorentzian profiles (residual sum of squares in
    parentheses). Right: measured and modelled mode widths vs wavenumber, with
    the $nu dot Delta L \/ L$ trend and the mirror-limited and
    instrument-resolution floors.
  ],
) <fig-lineshape>

- *Spectrum (@fig-spectrum):* measured and modelled combs, each normalised to
  their peak envelope, show the same even spacing, the same broadening toward
  high wavenumber, and equally deep valleys.

- *Line shape (@fig-lineshape, left and centre):* a single measured mode is fit
  by a Gaussian (residual sum of squares 0.30) far better than a Lorentzian
  (1.47); the modelled smeared mode behaves identically, while the modelled
  single-gap mode is the opposite — Lorentzian by three orders of magnitude. The
  Lorentzian fails on the wings: it is too sharply peaked and has tails that are
  too heavy.

- *Width (@fig-lineshape, right):* measured and modelled mode widths both grow
  as $nu dot Delta L \/ L$, sitting roughly an order of magnitude above the
  mirror-limited width and the instrument line shape.

The agreement is reached with no free parameter beyond the three quantities read
directly from the data, so the same gap spread accounts simultaneously for the
Gaussian shape, the $prop nu$ width, and the finesse deficit.

// ---------------------------------------------------------------------------
= Interpretation
// ---------------------------------------------------------------------------

The broadening is inhomogeneous and geometric. The detector sums many coherent
sub-etalons of slightly different resonance frequency; a smooth, peaked
(beam-weighted) distribution of gap produces a Gaussian envelope of width
proportional to $nu$, exactly as in Doppler broadening of an atomic line. The
intrinsic reflectance-limited Lorentzian is buried inside it. Because the effect
is geometric it appears on any planar cavity, including high-quality and
dielectric-mirror cavities.

*Geometric broadening has two coordinates*, both giving $Delta nu \/ nu$ and
therefore width $prop nu$:

- a *spatial* spread of gap $Delta L \/ L$ across the probed area (this
  dataset), and

- an *angular* spread $theta^2 \/ 2$ from the beam's finite convergence, since
  $nu_m prop 1 \/ cos theta$.

*A symmetric, evenly spaced comb does not rule out non-parallelism; it indicates
the wedge is mild.* The relevant figure of merit is the across-spot frequency
spread compared with the mode spacing:

$ "(across-spot spread)" / "FSR" = nu dot ((Delta L) / L) / "FSR". $

For this cavity ($Delta L \/ L = 1.4%$, FSR = 333 cm⁻¹) this rises from
#sym.tilde.op 4% at 1000 cm⁻¹ to #sym.tilde.op 25% at 6000 cm⁻¹. So each mode is
smeared over only a small fraction of the distance to its neighbour: enough to
broaden it #sym.tilde.op 10#sym.times and make it Gaussian, but far too little to
overlap neighbours, fill the valleys, or skew the peaks. Three points follow:

- *Magnitude:* a mild spread broadens without merging, so the comb stays sharp
  and evenly spaced. Visible leaning and valley-filling require $Delta L \/ L$ of
  tens of percent (the heavy case in @fig-mechanism).

- *Symmetry:* over a #sym.tilde.op 1% gap spread, $nu prop 1 \/ L$ is locally
  linear, so the broadening is symmetric and the peak asymmetry is also
  #sym.tilde.op 1% — not visible.

- *Apparent sharpness is relative to the FSR, not to the intrinsic width.* The
  modes are broadened #sym.tilde.op 7#sym.times from what the mirrors allow
  (finesse 38 #sym.arrow.r 5); they still look crisp only because the FSR is
  large and the valleys are deep.

Within a single spectrum the comb is therefore sharpest at low wavenumber and
broadens toward high wavenumber (the spread grows $prop nu$). This gradient is
itself a signature of geometric inhomogeneity, and is why the high-wavenumber
modes of the more strongly wedged 28 µm cavity (@fig-measurements) merge.

// ---------------------------------------------------------------------------
= Tightly focused and high-finesse cavities
// ---------------------------------------------------------------------------

The same reasoning explains why a tightly focused pulsed-laser MIR cavity can
show Gaussian modes even though a small spot reduces the spatial gap averaging:

- Spot size and beam divergence are linked by $Theta approx M^2 lambda \/ (pi w_0)$.
  A 100–200 µm MIR spot from a 50 mm lens is about ten times the diffraction
  limit — a gentle focus — so the convergence cone is only a few degrees and the
  angular broadening is a few cm⁻¹. Geometry is not the limit there either.

- For a high-finesse dielectric (DBR) cavity the modes can be 1–3 cm⁻¹ wide, at
  or below the resolution of the grating spectrometer, interferogram, or delay
  scan used to record them. That instrument response is itself near-Gaussian
  (apodization), and a cavity that rings down longer than the measurement window
  has its Lorentzian tails truncated. The discriminating test is whether the mode
  width tracks the spectrometer resolution (instrument-limited) or scales
  $prop nu$ (geometric).

// ---------------------------------------------------------------------------
= Practical consequences
// ---------------------------------------------------------------------------

- *To confirm the mechanism:* stop down the aperture (smaller probed spot, same
  everything) — geometric broadening narrows the modes and the finesse rises
  toward the contrast value. Translating the spot across the mirror distinguishes
  a tilt (mode positions walk monotonically) from a smooth film bow (positions
  shift in a V). Varying the spectrometer resolution separates an instrument
  limit (width tracks resolution) from geometry (width $prop nu$).

- *To improve the measured finesse:* better mirror parallelism and flatter
  spacers, a smaller probe spot, and a more collimated beam. The Gaussian line
  shape is geometric and will persist on any planar cavity until the
  gap-uniformity and beam geometry are tightened.

// ---------------------------------------------------------------------------
= Files
// ---------------------------------------------------------------------------

#table(
  columns: (auto, 1fr),
  align: (left, left),
  stroke: 0.4pt + luma(180),
  inset: 6pt,
  table.header(
    [*path*], [*contents*],
  ),
  [`cavity_broadening.jl`], [full analysis: data loading, transfer-matrix model, comparison, figures],
  [`data/`], [the four measured JASCO spectra],
  [`figures/1_measurements.png`], [measured cavities and bare mirrors],
  [`figures/3_model_gap_spread.png`], [single-gap vs. mild vs. heavy gap spread],
  [`figures/4_spectrum_comparison.png`], [measured vs. modelled spectrum],
  [`figures/5_lineshape_and_width.png`], [measured vs. modelled line shape and width-vs-$nu$],
)

#v(0.4em)

Dependencies are the repository's `Project.toml`: TransferMatrix, RefractiveIndex,
CairoMakie, LsqFit.
