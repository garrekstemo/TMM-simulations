# Inhomogeneous broadening of gold Fabry–Pérot cavity modes

The modes of two home-sputtered gold Fabry–Pérot cavities, measured by FTIR, are
Gaussian and about six times broader than the mirror reflectance allows: 53 cm⁻¹
measured at 3500 cm⁻¹, compared with 9 cm⁻¹ expected from the mirrors. The width
grows in proportion to wavenumber. These modes are explained by a spread of
cavity gap across the probed spot. Each part of the spot transmits at its own
resonance, and the detector adds the transmitted intensities.

This folder contains two parts:

- `wedge_demo.jl` shows the mechanism on a model cavity. A mirror tilt of 88 nm
  per beam radius broadens the mode from 3.2 to 27.5 cm⁻¹ under a Gaussian beam,
  and the mode takes the shape of the beam profile (section 4).
- `cavity_broadening.jl` applies the same intensity averaging to the measured
  spectra. A Gaussian gap distribution with a FWHM of 1.4 % of the gap
  reproduces the measured width, the Gaussian line shape and the apparent
  finesse (5.4 measured, 5.5 modelled) (sections 5 and 6).

```
cd inhomogeneous_broadening
julia --project=.. wedge_demo.jl          # mechanism: figures/2_wedge_mechanism.png
julia --project=.. cavity_broadening.jl   # data and model: figures 1, 3, 4, 5
```

## 1. Data

| file | contents |
|------|----------|
| `data/au_cavity_12.5.csv` | cavity, 12.5 µm nominal spacer (measured gap 15.0 µm) |
| `data/au_cavity.csv` | cavity, thicker build (28 µm gap) |
| `data/au_single_1.csv`, `data/au_single_2.csv` | bare gold mirrors |

The spectra are transmittance (%T) from 1000 to 7000 cm⁻¹, recorded on a JASCO
FT/IR-4600 with a TGS detector at 4 cm⁻¹ resolution and Cosine apodization.
The original files are in `~/Documents/Equipment/Gold cavity characterization/`.

## 2. Measured cavity response

![Measured gold Fabry–Pérot cavities and bare mirrors](figures/1_measurements.png)

*Figure 1. Transmission of the 15 µm and 28 µm gold cavities (top) and of the
two bare gold mirrors (bottom).*

The 15 µm cavity shows evenly spaced modes with a free spectral range (FSR) of
333 cm⁻¹. For an air gap (n = 1), this gives a gap of
L = 1/(2n·FSR) = 15.0 µm. Two observations do not fit a single parallel etalon.

1. **The valleys between modes fall almost to zero.** For an Airy etalon, the
   valley-to-peak ratio is ((1 − R)/(1 + R))², so the measured contrast
   requires a reflectance R ≈ 0.92. This value is a lower bound, because the
   valleys reach the detector noise floor. The corresponding contrast finesse is
   about 38. The bare mirrors transmit about 2 %T and show no fringes.
2. **The modes are broader than this reflectance allows.** The apparent finesse,
   FSR divided by the mode FWHM, is 5.4.

A single homogeneous etalon cannot have a contrast finesse of 38 and an apparent
finesse of 5.4. The modes are also Gaussian, and they broaden toward high
wavenumber.

## 3. Expected width from the mirror reflectance

A planar etalon with reflectance R has Lorentzian modes with
FWHM = FSR/F, where F = π√R/(1 − R). With R ≈ 0.92, F ≈ 38 and the FWHM is about
9 cm⁻¹. The measured modes are about 50 cm⁻¹ wide and Gaussian. The instrument
line shape (Cosine apodization at 4 cm⁻¹ resolution) has a FWHM of 6.6 cm⁻¹, so
the spectrometer does not explain the width either.

## 4. Mechanism: averaging over the gap across the beam

![Wedged cavity under a Gaussian and a flat beam](figures/2_wedge_mechanism.png)

*Figure 2. Output of `wedge_demo.jl`. (a) Beam intensity I(x) above a to-scale
cross-section of the cavity. The upper mirror is tilted, so the gap increases
from 8.72 µm at x = −2 mm to 9.08 µm at x = +2 mm. (b) The same I(x), plotted at
the local mode wavenumber of each position. (c) Transmission near mode m = 4,
averaged over the beam. The FWHM is 3.2 cm⁻¹ for parallel mirrors, 27.5 cm⁻¹ for
the Gaussian beam and 44.0 cm⁻¹ for the flat beam.*

`wedge_demo.jl` computes how a mirror tilt broadens one mode. The cavity is
CaF₂ | Au 19 nm | air gap | Au 19 nm | CaF₂, with gold described by a Drude model
(Ordal parameters). These parameters are illustrative and do not describe the
cavities in section 1.

**Geometry.** One mirror is tilted by a small angle α, so the gap along the tilt
direction is L(x) = L0 + αx, where L0 = 8.9 µm is the gap at the beam centre. In
the demo, α = 88 nm/mm, so the gap changes by 88 nm over one beam radius
(w = 1 mm, the radius at which the intensity falls to 1/e²). Each position has
its own mode wavenumber, ν_m(x) = m/(2L(x)) ≈ ν0·(1 − αx/L0), where ν0 is the
mode at x = 0.

**Detected spectrum.** The detector measures the total transmitted power, which
`spectrum()` computes as

```
P(ν) = ∫ I(x) · T(ν, L(x)) dx / ∫ I(x) dx.
```

Here T(ν, L) is the transfer-matrix transmittance of a parallel cavity with gap
L. Light transmitted at different x reaches different points on the detector,
and the detector adds intensity over its area. The sum therefore has no
interference terms between positions.

**Assumptions.**

1. *Each position acts as a parallel cavity with gap L(x).* This holds if the
   light stays close to x while it bounces between the mirrors. With these
   mirrors, the finesse is about 175 (FSR 558 cm⁻¹, FWHM 3.2 cm⁻¹), so the light
   makes about 55 round trips. The tilt deflects the beam by 2α on each round
   trip, which moves it about 5 µm sideways in total. Over 5 µm the gap changes
   by 0.4 nm. Shifting the mode by its own width would require a 13 nm change
   (8.9 µm × 3.2/2232). These are estimates, not a separate calculation.
2. *Normal incidence.* Each position is lit by a plane wave at θ = 0. The range
   of angles in a focused beam is left out (see section 7).
3. *The gap varies only along x.* If the beam also extends along y, only the
   profile integrated over y enters.
4. *No instrument broadening.* The detector collects all transmitted light, and
   the spectrometer resolution is finer than the mode.

**Line shape.** Because ν_m(x) is close to linear in x, the distribution of mode
wavenumbers has the same shape as the beam profile (Figure 2b).

| beam | expected width of the distribution | simulated FWHM |
|------|-------------------------------------|---------------:|
| Gaussian, I ∝ exp(−2x²/w²) | Gaussian, FWHM = 2.355·ν0·αw/(2L0) = 26.0 cm⁻¹ | 27.5 cm⁻¹ |
| flat, I constant for \|x\| ≤ w | box, width = 2·ν0·αw/L0 = 44.1 cm⁻¹ | 44.0 cm⁻¹ |

The simulated Gaussian is 1.5 cm⁻¹ wider than the expected width, because the
3.2 cm⁻¹ Lorentzian of each position is added to the distribution.

**The beam profile is an input to the calculation.** Each I(x) gives exactly one
spectrum, and nothing in the calculation forces a Gaussian result. Figure 2
shows two different profiles to make the dependence visible. For a real
measurement, I(x) is a quantity to measure, for example with a knife-edge scan
at the sample position.

**The 1/L dependence is included.** T(ν, L(x)) is the full transfer-matrix
result, so each position has its mode at m/(2L(x)). The linear form
ν0·(1 − αx/L0) is used only in Figure 2b and in the expected widths. Across one
beam radius the gap changes by ±1 %, so the curvature of 1/L has small effects.
It shifts the Gaussian line by about 0.2 cm⁻¹. For the flat beam, a uniform
spread of L gives a mode density proportional to 1/ν², so the flat top is about
4 % higher on the low-wavenumber side. A visible tail from 1/L would require a
gap spread of tens of percent.

**Connection to the measured cavities.** A Gaussian beam on a tilted mirror
produces a Gaussian distribution of gap, with FWHM ΔL = 2.355·αw/2. The model in
section 5 uses such a distribution directly, with ΔL/L as its only parameter.
For the 15 µm cavity, ΔL/L = 1.4 % corresponds to ΔL = 210 nm. A tilt alone would
give this spread if the gap changed by about 180 nm over one beam radius. A
smooth thickness gradient in the films acts in the same way as a tilt.

## 5. Transfer-matrix model of the measured cavities

![Single-gap, mild, and heavy gap spread](figures/3_model_gap_spread.png)

*Figure 3. Modelled transmission. A single gap gives narrow Lorentzian modes. A
gap spread of ΔL/L = 1.4 % broadens them into Gaussian modes with deep valleys.
A spread of 6 % fills the valleys and merges the modes toward high wavenumber.
Bottom right: the modelled mode width grows as ν·ΔL/L.*

The cavity is modelled as air | Au | air gap L | Au | air, with gold from the
Ordal optical constants (valid from 0.67 to 286 µm). The mirror thickness is set
to 13 nm so that the modelled contrast reflectance (R ≈ 0.93) matches the
measurement. The spectrum is the intensity average of the single-gap
transmission over a Gaussian distribution of L, as described in section 4.
The distribution is sampled finely enough that neighbouring sub-resonances
overlap. Coarser sampling produces a spurious comb of sub-peaks instead of a
smooth envelope.

The fractional gap spread ΔL/L (FWHM) is the only parameter. Figure 3 shows two
values: 1.4 %, taken from the measured slope of mode width as a function of
wavenumber, and 6 %. With 1.4 % the valleys stay deep and the comb stays
symmetric. With 6 % the valleys fill and the modes merge.

## 6. Comparison with the measurement

The gap is set from the measured FSR, the mirror thickness from the measured
contrast, and ΔL/L from the measured width slope. With these three inputs, the
model reproduces the other measured quantities.

| quantity | measured | model |
|----------|---------:|------:|
| free spectral range (cm⁻¹) | 332.7 | 332.7 |
| gap L (µm) | 15.0 | 15.0 (input) |
| reflectance R (from contrast) | 0.92 | 0.93 |
| contrast finesse | 38 | 45 |
| apparent finesse (FSR/FWHM) | **5.4** | **5.5** |
| gap spread ΔL/L | 1.4 % | 1.4 % (input) |
| mirror-limited width FSR/F (cm⁻¹) | 8.9 | 7.5 |
| mode FWHM at 3500 cm⁻¹ (cm⁻¹) | 53.5 | 53.3 |
| line shape | Gaussian | Gaussian |

![Measured vs modelled spectrum](figures/4_spectrum_comparison.png)

*Figure 4. Measured (top) and modelled (bottom) transmission, each normalised to
its peak envelope. The spacing, the broadening toward high wavenumber and the
valley depth agree. The model does not fix the reflection phase of the mirrors,
so the absolute mode positions are not expected to coincide.*

![Measured vs modelled line shape and width](figures/5_lineshape_and_width.png)

*Figure 5. Left and centre: one measured mode and the corresponding modelled
mode, each fitted with Gaussian and Lorentzian profiles (residual sum of squares
in parentheses). Right: measured and modelled mode widths as a function of
wavenumber, with the ν·ΔL/L trend, the mirror-limited width and the instrument
line width.*

- **Line shape.** A Gaussian fits the measured mode better than a Lorentzian
  (residual sum of squares 0.30 compared with 1.47). The modelled mode with gap
  spread behaves the same way. The modelled single-gap mode is the opposite: a
  Lorentzian fits it better by three orders of magnitude. The Lorentzian fails on
  the wings, where it is too sharply peaked and has tails that are too heavy.
- **Width.** Measured and modelled widths both grow as ν·ΔL/L, and both are about
  ten times larger than the mirror-limited width and the instrument line width.

The same gap spread therefore accounts for the Gaussian shape, the width
proportional to ν and the low apparent finesse.

## 7. Interpretation

The broadening is inhomogeneous. The detector adds the transmission of many
sub-cavities with slightly different resonances, and the beam-weighted
distribution of gap produces a Gaussian envelope with a width proportional to ν.
Doppler broadening of an atomic line works in the same way. The Lorentzian set
by the mirror reflectance is hidden inside this envelope. Because the effect is
geometric, it occurs in any planar cavity, including cavities with dielectric
mirrors.

Two kinds of geometric spread give Δν/ν, and therefore a width proportional to ν:

- a spread of gap ΔL/L across the probed area (this dataset), and
- a spread of angle from the convergence of the beam. Because ν_m ∝ 1/cos θ,
  each angle shifts the mode by about θ²/2 in relative terms, and only toward
  higher wavenumber. An angular spread therefore produces a tail on the
  high-wavenumber side.

A symmetric, evenly spaced comb does not rule out a tilt. It shows that the tilt
is small compared with the mode spacing. The relevant ratio is the spread of
mode positions across the spot divided by the FSR, ν·(ΔL/L)/FSR. For the 15 µm
cavity (ΔL/L = 1.4 %, FSR = 333 cm⁻¹), this ratio rises from about 4 % at
1000 cm⁻¹ to about 25 % at 6000 cm⁻¹. Each mode is therefore spread over a small
fraction of the distance to its neighbour. This is enough to broaden it about
ten times and make it Gaussian, but not enough to fill the valleys or make the
peaks asymmetric.

- **Magnitude.** A small spread broadens the modes without merging them. Filling
  the valleys requires ΔL/L of tens of percent (the 6 % case in Figure 3 starts
  to do this at high wavenumber).
- **Symmetry.** Over a gap spread of about 1 %, 1/L is close to linear, so the
  broadening is symmetric to about 1 % (section 4).
- **Apparent sharpness.** Whether a mode looks sharp depends on the FSR, not on
  the intrinsic width. The mirrors allow a finesse of 38, and the measured
  finesse is 5. The modes still look sharp because the FSR is large and the
  valleys are deep.

Within one spectrum the comb is sharpest at low wavenumber and broadens toward
high wavenumber, because the spread grows in proportion to ν. A width that grows
with wavenumber indicates geometric broadening. It also explains why the
high-wavenumber modes of the 28 µm cavity, which has a larger tilt, merge
(Figure 1).

## 8. Tightly focused and high-finesse cavities

The same reasoning applies to a tightly focused pulsed-laser MIR cavity, where a
small spot reduces the spatial averaging.

- Spot size and divergence are related by Θ ≈ M²λ/(πw₀). A 100 to 200 µm MIR
  spot from a 50 mm lens is about ten times the diffraction limit, so the
  convergence cone is only a few degrees and the angular broadening is a few
  cm⁻¹.
- A high-finesse dielectric (DBR) cavity can have modes 1 to 3 cm⁻¹ wide, at or
  below the resolution of the grating spectrometer, interferogram or delay scan
  used to record them. That instrument response is itself close to Gaussian
  because of apodization. A cavity that rings down for longer than the
  measurement window also has its Lorentzian tails truncated. To tell the cases
  apart, check whether the mode width follows the spectrometer resolution
  (instrument-limited) or grows in proportion to ν (geometric).

## 9. Practical consequences

- **To confirm the mechanism:** close the aperture to probe a smaller spot. If
  the broadening is geometric, the modes narrow and the apparent finesse rises
  toward the contrast finesse. Translating the spot across the mirror
  distinguishes a tilt, where the mode positions move steadily in one direction,
  from a bowed film, where they shift in a V. Changing the spectrometer
  resolution separates an instrument limit, where the width follows the
  resolution, from geometry, where the width grows with ν.
- **To improve the measured finesse:** use more parallel mirrors and flatter
  spacers, a smaller probe spot and a more collimated beam.

## 10. Files

| path | contents |
|------|----------|
| `wedge_demo.jl` | mechanism demo: tilted mirror under a Gaussian and a flat beam (comments in English and Japanese) |
| `cavity_broadening.jl` | analysis of the measured spectra: data loading, transfer-matrix model, comparison, figures |
| `data/` | the four measured JASCO spectra |
| `figures/1_measurements.png` | measured cavities and bare mirrors |
| `figures/2_wedge_mechanism.png` | tilted mirror, beam profile and resulting mode (`wedge_demo.jl`) |
| `figures/3_model_gap_spread.png` | single gap compared with 1.4 % and 6 % gap spread |
| `figures/4_spectrum_comparison.png` | measured and modelled spectrum |
| `figures/5_lineshape_and_width.png` | measured and modelled line shape, and width as a function of ν |
| `report.typ`, `report.pdf` | written report of the analysis in sections 1 to 3 and 5 to 9 |

Both scripts use the repository's `Project.toml`. `wedge_demo.jl` needs
TransferMatrix and GLMakie. `cavity_broadening.jl` needs TransferMatrix,
RefractiveIndex, CairoMakie and CurveFit.
