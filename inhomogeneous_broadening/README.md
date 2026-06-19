# Inhomogeneous broadening of gold Fabry–Pérot cavity modes

Transmission spectra of two home-sputtered gold Fabry–Pérot cavities and the
bare mirrors were recorded on a JASCO FT/IR-4600 (4 cm⁻¹ resolution, Cosine
apodization). The cavity modes are broad, symmetric, and Gaussian, with widths
that grow linearly with wavenumber — inconsistent with the narrow Lorentzian
expected from the mirror reflectance. A transfer-matrix model shows that
averaging the transmitted intensity over a small spread of cavity gap reproduces
the measured line shape and width quantitatively. The broadening is therefore
geometric: a spread of resonance frequencies across the probed area, set by
mirror non-parallelism and film-thickness non-uniformity, not by the mirrors'
reflectance or the spectrometer.

Reproduce everything with:

```
cd inhomogeneous_broadening
julia --project=.. cavity_broadening.jl
```

This reads the measured spectra from `data/`, runs the model, prints the
comparison table, and writes the four figures referenced below to `figures/`.

---

## 1. Data

| file | contents |
|------|----------|
| `data/au_cavity_12.5.csv` | cavity, 12.5 µm nominal spacer (measured gap 15.0 µm) |
| `data/au_cavity.csv` | cavity, thicker build (28 µm gap) |
| `data/au_single_1.csv`, `data/au_single_2.csv` | bare gold mirrors |

JASCO FT/IR-4600 transmittance (%T), 1000–7000 cm⁻¹, 4 cm⁻¹ resolution, Cosine
apodization, TGS detector. (Source copies live in
`~/Documents/Equipment/Gold cavity characterization/`.)

## 2. Measured cavity response

![Measured gold Fabry–Pérot cavities and bare mirrors](figures/1_measurements.png)

*Figure 1. Transmission of the 15 µm and 28 µm gold cavities (top) and the two
bare gold mirrors (bottom). JASCO FT/IR-4600, 4 cm⁻¹ resolution.*

The 15 µm cavity shows an evenly spaced comb of transmission modes with a free
spectral range of 333 cm⁻¹, corresponding to an optical gap

```
L = 1 / (2 n · FSR) = 15.0 µm   (n = 1, air gap).
```

Two features are immediately at odds with a simple etalon:

1. **The inter-mode valleys fall essentially to zero.** For an Airy etalon the
   valley-to-peak ratio is `((1−R)/(1+R))²`, so deep valleys require a high
   mirror reflectance. The measured contrast gives `R ≈ 0.92` (a lower bound —
   the valleys reach the detector noise floor), i.e. an intrinsic *contrast
   finesse* of ≈ 38. The bare mirrors transmit only ~2 %T (Figure 1, lower
   panel) with no fringes, confirming single, highly reflecting films.

2. **The modes are nonetheless ~10× broader than that reflectance allows.** The
   measured mode width corresponds to an *apparent finesse* (FSR/FWHM) of only
   ≈ 5.4. A contrast finesse of 38 alongside an apparent finesse of 5 cannot both
   describe the same homogeneous etalon.

The modes are also symmetric and Gaussian, and broaden toward high wavenumber.

## 3. Reflectivity-limited expectation

A planar etalon with reflectance R has Lorentzian modes of width

```
FWHM = FSR / F,   F = π√R / (1 − R).
```

With R ≈ 0.92 this gives F ≈ 38 and FWHM ≈ 9 cm⁻¹. The measured modes are
~50 cm⁻¹ wide — about six times broader — and Gaussian rather than Lorentzian.
The instrument line shape (Cosine apodization at 4 cm⁻¹ resolution) is only
≈ 6.6 cm⁻¹ FWHM, so the spectrometer does not account for the width either. Some
mechanism broadens the modes well beyond both limits while leaving the
inter-mode contrast intact.

## 4. Transfer-matrix model

![Single-gap, mild, and heavy gap spread](figures/2_model_mechanism.png)

*Figure 2. Modelled transmission. A single gap (clean) gives narrow Lorentzian
modes; a mild gap spread (ΔL/L = 1.4 %) broadens them into deep-valleyed
Gaussian modes; a heavy spread (6 %) fills the valleys and merges the modes
toward high wavenumber. Bottom-right: modelled mode width grows as ν·ΔL/L.*

The cavity is modelled as `air | Au | air gap L | Au | air`, with gold taken from
the Ordal optical constants (valid 0.67–286 µm). The mirror thickness (13 nm) is
set so the modelled contrast reflectance matches the measurement (R ≈ 0.93).

- A **single gap L** (a perfectly parallel cavity) gives the expected narrow
  **Lorentzian** modes.
- The detector, however, integrates the transmitted **intensity** over the
  probed spot, and across that spot the gap is not constant: mirror
  non-parallelism and sputtered-film non-uniformity make different sub-regions
  etalons of slightly different L. Each contributes a narrow Lorentzian at a
  shifted frequency, because

  ```
  ν_m(L) = m / (2 n L)   ⇒   Δν/ν = ΔL/L.
  ```

  The modelled spectrum is therefore the **incoherent (intensity) average** of
  the single-gap transmission over a Gaussian distribution of L. This is
  implemented by sweeping the gap layer and summing with Gaussian weights; the
  number of gap samples is chosen so adjacent sub-resonances overlap (sampling
  the distribution too coarsely produces a spurious comb of sub-peaks instead of
  a smooth envelope).

A single parameter — the fractional gap spread `ΔL/L` — controls the result.
Two cases are shown: **mild** (`ΔL/L = 1.4 %`, taken from the measured
width-vs-wavenumber trend) and **heavy** (`ΔL/L = 6 %`). The mild case keeps
deep valleys and a clean, symmetric comb; the heavy case fills the valleys and
merges the modes.

## 5. Model–data comparison

Setting `L` from the measured FSR, the mirror reflectance from the measured
contrast, and `ΔL/L` from the measured width-vs-wavenumber slope, the model
reproduces the measurement across every other observable:

| quantity | measured | model |
|----------|---------:|------:|
| free spectral range (cm⁻¹) | 332.7 | 332.7 |
| optical gap L (µm) | 15.0 | 15.0 (input) |
| reflectance R (contrast) | 0.92 | 0.93 |
| contrast finesse | 38 | 45 |
| apparent finesse (FSR/FWHM) | **5.4** | **5.5** |
| gap inhomogeneity ΔL/L | 1.4 % | 1.4 % (input) |
| mirror-limited width FSR/F (cm⁻¹) | 8.9 | 7.5 |
| mode FWHM at 3500 cm⁻¹ (cm⁻¹) | 53.5 | 53.3 |
| line shape | Gaussian | Gaussian |

![Measured vs modelled spectrum](figures/3_spectrum_comparison.png)

*Figure 3. Measured (top) and modelled (bottom) transmission, each normalised to
its peak envelope. Same spacing, same broadening toward high wavenumber, equally
deep valleys. The absolute mode positions are not forced to coincide (the model
does not pin the mirror reflection phase), so this is a morphology comparison.*

![Measured vs modelled line shape and width](figures/4_lineshape_and_width.png)

*Figure 4. Left and centre: a single measured mode and the modelled smeared mode,
each fit with Gaussian and Lorentzian profiles (residual sum of squares in
parentheses). Right: measured and modelled mode widths vs wavenumber, with the
ν·ΔL/L trend and the mirror-limited and instrument-resolution floors.*

- **Spectrum (Figure 3):** measured and modelled combs, each normalised to their
  peak envelope, show the same even spacing, the same broadening toward high
  wavenumber, and equally deep valleys.
- **Line shape (Figure 4, left and centre):** a single measured mode is fit by a
  Gaussian (residual sum of squares 0.30) far better than a Lorentzian (1.47);
  the modelled smeared mode behaves identically, while the modelled single-gap
  mode is the opposite — Lorentzian by three orders of magnitude. The Lorentzian
  fails on the wings: it is too sharply peaked and has tails that are too heavy.
- **Width (Figure 4, right):** measured and modelled mode widths both grow as
  `ν · ΔL/L`, sitting roughly an order of magnitude above the mirror-limited
  width and the instrument line shape.

The agreement is reached with no free parameter beyond the three quantities read
directly from the data, so the same gap spread accounts simultaneously for the
Gaussian shape, the ∝ν width, and the finesse deficit.

## 6. Interpretation

The broadening is inhomogeneous and geometric. The detector sums many coherent
sub-etalons of slightly different resonance frequency; a smooth, peaked
(beam-weighted) distribution of gap produces a Gaussian envelope of width
proportional to ν, exactly as in Doppler broadening of an atomic line. The
intrinsic reflectance-limited Lorentzian is buried inside it. Because the effect
is geometric it appears on any planar cavity, including high-quality and
dielectric-mirror cavities.

**Geometric broadening has two coordinates**, both giving Δν/ν and therefore
width ∝ ν:

- a **spatial** spread of gap `ΔL/L` across the probed area (this dataset), and
- an **angular** spread `θ²/2` from the beam's finite convergence, since
  `ν_m ∝ 1/cos θ`.

**A symmetric, evenly spaced comb does not rule out non-parallelism; it indicates
the wedge is mild.** The relevant figure of merit is the across-spot frequency
spread compared with the mode spacing:

```
(across-spot spread) / FSR = ν · (ΔL/L) / FSR.
```

For this cavity (ΔL/L = 1.4 %, FSR = 333 cm⁻¹) this rises from ~4 % at
1000 cm⁻¹ to ~25 % at 6000 cm⁻¹. So each mode is smeared over only a small
fraction of the distance to its neighbour: enough to broaden it ~10× and make it
Gaussian, but far too little to overlap neighbours, fill the valleys, or skew the
peaks. Three points follow:

- **Magnitude:** a mild spread broadens without merging, so the comb stays sharp
  and evenly spaced. Visible leaning and valley-filling require ΔL/L of tens of
  percent (the heavy case in Figure 2).
- **Symmetry:** over a ~1 % gap spread, ν ∝ 1/L is locally linear, so the
  broadening is symmetric and the peak asymmetry is also ~1 % — not visible.
- **Apparent sharpness is relative to the FSR, not to the intrinsic width.** The
  modes are broadened ~7× from what the mirrors allow (finesse 38 → 5); they
  still look crisp only because the FSR is large and the valleys are deep.

Within a single spectrum the comb is therefore sharpest at low wavenumber and
broadens toward high wavenumber (the spread grows ∝ ν). This gradient is itself
a signature of geometric inhomogeneity, and is why the high-wavenumber modes of
the more strongly wedged 28 µm cavity (Figure 1) merge.

## 7. Tightly focused and high-finesse cavities

The same reasoning explains why a tightly focused pulsed-laser MIR cavity can
show Gaussian modes even though a small spot reduces the spatial gap averaging:

- Spot size and beam divergence are linked by `Θ ≈ M²λ/(πw₀)`. A 100–200 µm MIR
  spot from a 50 mm lens is about ten times the diffraction limit — a gentle
  focus — so the convergence cone is only a few degrees and the angular
  broadening is a few cm⁻¹. Geometry is not the limit there either.
- For a high-finesse dielectric (DBR) cavity the modes can be 1–3 cm⁻¹ wide, at
  or below the resolution of the grating spectrometer, interferogram, or delay
  scan used to record them. That instrument response is itself near-Gaussian
  (apodization), and a cavity that rings down longer than the measurement window
  has its Lorentzian tails truncated. The discriminating test is whether the
  mode width tracks the spectrometer resolution (instrument-limited) or scales
  ∝ ν (geometric).

## 8. Practical consequences

- **To confirm the mechanism:** stop down the aperture (smaller probed spot,
  same everything) — geometric broadening narrows the modes and the finesse
  rises toward the contrast value. Translating the spot across the mirror
  distinguishes a tilt (mode positions walk monotonically) from a smooth film
  bow (positions shift in a V). Varying the spectrometer resolution separates an
  instrument limit (width tracks resolution) from geometry (width ∝ ν).
- **To improve the measured finesse:** better mirror parallelism and flatter
  spacers, a smaller probe spot, and a more collimated beam. The Gaussian line
  shape is geometric and will persist on any planar cavity until the
  gap-uniformity and beam geometry are tightened.

## 9. Files

| path | contents |
|------|----------|
| `cavity_broadening.jl` | full analysis: data loading, transfer-matrix model, comparison, figures |
| `data/` | the four measured JASCO spectra |
| `figures/1_measurements.png` | measured cavities and bare mirrors |
| `figures/2_model_mechanism.png` | single-gap vs. mild vs. heavy gap spread |
| `figures/3_spectrum_comparison.png` | measured vs. modelled spectrum |
| `figures/4_lineshape_and_width.png` | measured vs. modelled line shape and width-vs-ν |

Dependencies are the repository's `Project.toml`: TransferMatrix, RefractiveIndex,
CairoMakie, LsqFit.
