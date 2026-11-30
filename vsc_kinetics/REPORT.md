# VSC kinetics readout artifacts in transfer-matrix simulation

**Goal.** Vibrational strong coupling (VSC) reaction-kinetics experiments (Hirai et al., Angew. Chem. Int. Ed. 2020, 59, 5332; Chem. Eur. J. 2022, 28, e202201260) monitor conversion inside a Fabry-Perot microcavity by tracking the spectral shift of a single uncoupled cavity mode near 4600 cm⁻¹ while a low-order mode is strongly coupled to a reactant C=O stretch. The shift is mapped to conversion linearly and fit with second-order kinetics. This study asks whether that readout, in pure linear optics, produces different apparent rate constants for on-resonance versus off-resonance cavities when the true kinetics are identical — that is, whether part of the reported on/off rate difference could be an optical readout artifact.

**What was done.** A transfer-matrix (TMM) emulation of the full measurement: a Au/liquid/Au microcavity whose intracavity medium contains a Lorentz oscillator that loses amplitude as a second-order reaction proceeds, spectra computed at each time step, cavity-mode peaks tracked, and the published conversion mapping and rate fit applied exactly as in the experiments. Two cavities (on-resonance and half-FSR detuned), two medium scenarios (bulk-index drift plus oscillator decay; oscillator decay only), a mode-by-mode artifact map, a realistic-readout emulation (inhomogeneously broadened modes, finite instrument resolution, raw peak-maximum tracking), a quantification of how far a static on-resonance cavity drifts during a run, and — the decisive stage — the same emulation with the measured near-infrared overtone/combination band landscape of the reaction mixture included, plus a full emulation of the published rate-versus-detuning "action spectrum" protocol.

> **Headline result.** With a spectrally empty probe window, the readout at the tracked mode (~4600 cm⁻¹) is faithful (apparent/true rate 1.000–1.014, on/off ratio 1.000); only polariton-adjacent modes distort (2.3–2.8× apparent slow-down). But the real probe window is not empty: it contains weak overtone/combination bands of the reactant, product, and solvent. With those bands included and at the inhomogeneous broadening that reproduces the experimental cavity linewidth (Q ≈ 32), identical true kinetics in the two arms return grossly different apparent rates — and the error's size **and sign** depend on band positions at the ±30 cm⁻¹ level: the initially estimated positions gave off/on = **2.7–2.9** (published: 2.2–2.3, same sign), while literature-measured positions flip the on-resonance arm to **over**-reporting ~5× (off/on ≈ 0.18) or lose the tracked mode entirely. The single-mode FP-shift readout is therefore unreliable at the factor-of-several level in either direction, and which direction depends on the unpublished spectral neighborhood of the tracked mode. What no variant reproduces is the published band-shaped action spectrum: the emulated rate-versus-detuning curve is strongly modulated (4–13×) but its structure follows probe–band crossings, not the C=O detuning. The action spectra, not the rate tables, are the load-bearing evidence for a genuine VSC effect.

---

## Contents

1. [The experimental readout being emulated](#1-the-experimental-readout-being-emulated)
2. [Model](#2-model)
3. [Readout emulation](#3-readout-emulation)
4. [Results: ideal cavity](#4-results-ideal-cavity)
5. [Results: realistic readout](#5-results-realistic-readout)
6. [Static-cavity detuning drift](#6-static-cavity-detuning-drift)
7. [Bystander NIR bands break the readout](#7-bystander-nir-bands-break-the-readout)
8. [Action-spectrum emulation](#8-action-spectrum-emulation)
9. [Implications for the on/off control](#9-implications-for-the-onoff-control)
10. [Numerical checks and caveats](#10-numerical-checks-and-caveats)
11. [Reproduction and file index](#11-reproduction-and-file-index)

## 1. The experimental readout being emulated

The anchor system is the 2022 paper: benzaldehyde (C=O stretch at 1703 cm⁻¹, FWHM ≈ 30 cm⁻¹) undergoing I₂-catalyzed Prins cyclization in 1,2-dichloroethane (n = 1.445), inside a cavity of two 10 nm Au mirrors on ZnSe windows at ~10–12 µm separation. The 5th cavity mode couples to the C=O with a reported splitting of 66 cm⁻¹ (benzaldehyde) or 55 cm⁻¹ (acetophenone).

Readout, as documented in the papers and SI:

- A single higher-order uncoupled mode near 4630 cm⁻¹ is tracked; its position is the raw peak maximum of the FTIR transmission spectrum (2022 SI: "wavenumber maximum of the kth cavity mode"). No line fit is described. No broadband spectra versus time are shown.
- Conversion mapping: $x(t) = c_\infty (\nu_0 - \nu_t)/(\nu_0 - \nu_\infty)$, with $\nu_\infty$ measured by loading the fully reacted solution into the same cavity. Second-order kinetics are then fit through $1/(1-x) = 1 + \kappa t$.
- All tabulated rate constants come from static cavities: mirror spacing set by screws before the run, not adjusted during it, in both arms. The off-resonance detuning is never quantified (no wavenumber offset or spacing is given in either paper). The piezo-actuated cavity appears only in the 2022 site-selectivity experiments, where both arms (on-resonance and detuned) are servo-held.
- Documented in-run drift: for the 4-acetylbenzaldehyde system the bare cavity resonance moves 1687 → 1718 cm⁻¹ over 30 min from the reaction-induced index change — about one C=O linewidth.

Published on/off rate ratios: 1.5–2.3 (2022, Table S1, benzaldehyde and acetophenone, 15–40 °C) and 3.5–5.3 (2020, Table 1, four carbonyl compounds), always as on-resonance slow-down.

## 2. Model

Stack (normal incidence, first and last layers semi-infinite):

    ZnSe | Au 10 nm | liquid, thickness L | Au 10 nm | ZnSe

Au uses the Ordal data set (valid 0.67–286 µm); ZnSe from the refractive-index database. The liquid dielectric follows the repository convention (`src/functions.jl`), in wavenumber ν (cm⁻¹):

$$\varepsilon(\nu) = n_\mathrm{bg}^2 + \frac{A\,(\nu_0^2 - \nu^2)}{(\nu^2-\nu_0^2)^2 + \Gamma^2\nu^2} + i\,\frac{A\,\Gamma\,\nu}{(\nu^2-\nu_0^2)^2 + \Gamma^2\nu^2}$$

with ν₀ = 1703 cm⁻¹ and Γ = 30 cm⁻¹. True kinetics are second order: $x(t) = \kappa t/(1+\kappa t)$ with κ = 0.026 min⁻¹, t = 0–30 min, matching the benzaldehyde scale (conversion reaches 0.44).

| Parameter | Value | Origin |
|---|---|---|
| L_on | 10.0641 µm | mode m = 5 at 1703.00 cm⁻¹ (bare medium) |
| L_off | 11.0798 µm | bare modes straddle the band at 1548.1 / 1857.9 cm⁻¹ (±155 cm⁻¹); half-FSR detuning, an assumption — the papers never state the off-resonance spacing |
| A₀ | 7215 cm⁻² | tuned to a 60 cm⁻¹ polariton splitting on resonance |
| FSR | 340.9 (on) / 309.8 (off) cm⁻¹ | computed |
| bare-mode FWHM at 1703 | 10.4 cm⁻¹ (Q = 164) | ideal cavity; the experimental Q ≈ 30 is reproduced separately by inhomogeneous broadening (Section 5) |

Two scenarios for how the medium evolves with conversion x:

- **S1 (realistic):** $A(x) = A_0(1-x)$ and $n_\mathrm{bg}(x) = 1.445 + 0.020\,x$. The bulk-index term reproduces the experimentally dominant probe-mode shift (the documented ~1.8 % mode drift).
- **S2 (tail-only):** $A(x) = A_0(1-x)$, $n_\mathrm{bg}$ fixed. Isolates the effect of the decaying Lorentzian on neighboring modes.

## 3. Readout emulation

For each cavity × scenario × time step, T(ν) is computed over 1200–5200 cm⁻¹ (0.25 cm⁻¹ step). Every transmission peak is located by a prominence-based finder and refined by a Lorentzian-plus-linear-baseline fit; peaks are associated across time steps by nearest neighbor. The designated probe is the peak nearest 4600 cm⁻¹ at t = 0 (4430.8 cm⁻¹ on-resonance, 4647.6 cm⁻¹ off-resonance). The endpoint $\nu_\infty$ comes from an x = 1 calibration spectrum in the same cavity, exactly as the experiments load the post-reaction solution. The published mapping and second-order fit then yield an apparent rate constant κ_app; the artifact factor is κ_app/κ.

## 4. Results: ideal cavity

At the ~4600 cm⁻¹ probe (Lorentzian-fit readout, ideal cavity):

| cavity | scenario | κ_app/κ | max error in x | on/off κ ratio |
|---|---|---|---|---|
| on | S1 | 1.0138 | 0.0034 | 0.99997 |
| off | S1 | 1.0138 | 0.0034 | — |
| on | S2 | 0.9999 | 2·10⁻⁵ | 1.0000 |
| off | S2 | 1.0000 | 1·10⁻⁵ | — |

There is no on/off artifact at the tracked mode. The +1.4 % common bias in S1 is the convexity of ν ∝ 1/n_bg passed through a linear mapping pinned at both endpoints; it is identical in both cavities and cancels in the comparison. This is the analytic expectation: the Lorentzian's dispersive tail contributes to the far probe linearly in oscillator amplitude, and the endpoint normalization cancels everything linear in conversion.

The mode map (fig. 5) shows where the mechanism does operate. κ_app/κ per mode, S2:

| mode (cm⁻¹, t = 0) | on-resonance cavity | off-resonance cavity |
|---|---|---|
| polaritons (1673 / 1733) | **0.43 / 0.44** | — |
| straddling modes (1543 / 1864) | — | 0.966 / 0.969 |
| adjacent (1360, ~2050) | 0.992 / 0.994 | 0.996 (2170) |
| ≥ 2 FSR away (2400–5000) | 0.998–1.000 | 0.998–1.000 |

In S1 the polariton distortion is asymmetric (0.67 lower / 0.36 upper) because the index drift adds a linear shift on top of the level-repulsion nonlinearity. The initial sensitivity dν/dx flips sign across the band (+14.7 cm⁻¹ at the lower polariton, −15.2 at the upper; ±5 at the off-resonance straddling modes; −0.4 at 4958 cm⁻¹) — the level-repulsion signature (fig. 6). Tracking a polariton-adjacent peak under-reports the true rate by a factor of 2.3–2.8; the effect decays to below 0.7 % beyond two FSR from the band.

## 5. Results: realistic readout

The experimental modes are far broader than the ideal cavity's because the mirror spacing varies across the ~1 mm FTIR spot. Emulation: incoherent Gaussian average over the liquid thickness with σ_L = 0.2 µm (the value stated in the papers), 121-point quadrature. The broadened bare mode at 1703 cm⁻¹ has FWHM 83.9 cm⁻¹ (Q = 20); the papers' observed ~50 cm⁻¹ (Q ≈ 30) sits between the ideal and this value, so the stated ±0.2 µm slightly overshoots their own linewidth. Notably, broadening plus instrument response inflates the apparent polariton splitting from 60 to 90.6 cm⁻¹ — the same direction as the papers' unexplained excess of measured splitting (66 cm⁻¹) over their own TMM (32 cm⁻¹).

Three readouts of the probe mode (S1):

| readout | κ_app/κ (on) | κ_app/κ (off) | on/off ratio | fit RMS |
|---|---|---|---|---|
| (a) line fit, ideal cavity | 1.0138 | 1.0138 | 1.000 | 4·10⁻⁶ |
| (b) line fit, broadened | 1.0123 | 1.0196 | 1.007 | 2·10⁻⁴ |
| (c) raw argmax, broadened + 4 cm⁻¹ ILS, 1.0 cm⁻¹ grid | 1.0164 | 1.0271 | 1.011 | 1·10⁻² |
| (c′) same, 0.5 cm⁻¹ grid | 1.0223 | 1.0193 | 0.997 | 5·10⁻³ |

The instrument resolution and grid spacing in (c) are assumptions; the papers do not state FTIR settings. Broadening and argmax quantization inject apparent on/off differences of ~1 % and readout-to-readout κ scatter of ~3 %, and raise the fit residuals by three orders of magnitude — scatter of the visual scale seen in the published kinetic plots. Even so, the realistic readout stays far below a factor-2 artifact at the 4600 cm⁻¹ probe.

## 6. Static-cavity detuning drift

In a static on-resonance run under S1, the bare mode-5 position drifts off the band as the index evolves: |δ| = 4.9, 8.0, 10.3 cm⁻¹ at t = 10, 20, 30 min (the sign of Δn_bg only flips the direction). Within this 30-min, 44 %-conversion run the detuning stays inside the C=O half-linewidth (15 cm⁻¹) but consumes two thirds of it. The polariton splitting decays from 60.0 to 46.0 cm⁻¹, tracking $\Omega_0\sqrt{1-x}$ to within ~1 cm⁻¹ — the coupling loss is dominated by reactant consumption, with detuning contributing only ~2 % by run end. The documented 31 cm⁻¹ drift for the 4-acetylbenzaldehyde system implies that in that case a static cavity leaves the C=O linewidth mid-run.

## 7. Bystander NIR bands break the readout

The 4000–5000 cm⁻¹ tracking window contains the overtone/combination spectrum of the reaction mixture. Band positions and intensities were compiled from digitized NIST/Coblentz spectra and standard NIR assignment tables (Weyer & Lo, Handbook of Vibrational Spectroscopy, 2006); several key values are directly measured (benzaldehyde 2ν(C=O) at 3401 cm⁻¹ in CCl₄ at 1.5–4 % of the fundamental's peak absorbance; the acetaldehyde ν(C=O)+ν(C–H) Fermi doublet at 4537/4565 cm⁻¹ at ~1 %), the rest are sum-minus-anharmonicity estimates (±30–50 cm⁻¹). Model amplitudes follow $A_\mathrm{band} = r\,A_0\,\Gamma_\mathrm{band}/\Gamma_\mathrm{CO}$ from the peak-absorbance ratios $r$.

Bands decaying with the reactant (∝ 1−x): 2ν(C=O) 3390; ν(C=O)+ν(CH) 4460/4540; vinyl combinations 4485/4715; the broad consumed O–H fundamental 3340 and its combination 4800. Constant bands: solvent CH₂ combinations 4400/4200; aromatic combinations 4065 and 4590/4650/4680; alkyl combinations 4335/4260.

With this landscape the "nearest 4600 cm⁻¹" probe of the on-resonance cavity lands at 4436–4447 cm⁻¹ — on the decaying ν(C=O)+ν(CH)/vinyl group — while the off-resonance probe (4648 cm⁻¹) sits in the weak aromatic-cluster region. This is not bad luck but geometry: the mode ladder of a cavity tuned to the fundamental is harmonic in the fundamental, and combinations of the fundamental with C–H stretches necessarily populate the tracking window. Apparent/true rate at σ_L = 200 nm broadening:

| readout | on-res ×1 | on-res ×3 | off-res ×1 | off/on ×1 |
|---|---|---|---|---|
| (a) line fit, ideal cavity | 0.806 | 0.770 | 1.001 | 1.24 |
| (b) line fit, broadened | 1.650 | 1.574 | 0.898 | 0.54 |
| (c) raw argmax, broadened | 0.176 | 0.128 | 0.778 | 4.41 |

Three distinct mechanisms operate: pure band-dispersion pull (a); band dips pinning the broadened mode envelope, which collapses the calibration shift budget 61 → 22 cm⁻¹ and inflates κ (b); and the argmax locking onto an absorption-carved lobe that barely moves during the run, then hops 83 cm⁻¹ at the calibration point (c).

Broadening sensitivity, anchored experimentally: Michon & Simpkins (J. Am. Chem. Soc. 2024, 146, 30596, DOI 10.1021/jacs.4c12269) measured the within-spot path-length spread of the same class of screw-clamped cell as L_FWHM ≈ 90–200 nm (σ ≈ 40–85 nm); the ±0.2 µm stated in the 2021/2022 papers is therefore an over-estimate of the within-spot value. κ_app/κ versus σ_L (band set ×1):

| σ_L (nm) | bare-mode FWHM at 1703 (Q) | on (b) | on (c) | off (b) | off (c) | off/on (b) | off/on (c) |
|---|---|---|---|---|---|---|---|
| 55 | 27.7 cm⁻¹ (61) | 0.800 | 0.507 | 0.992 | 0.950 | 1.24 | 1.87 |
| 120 | 52.9 cm⁻¹ (32) | 0.356 | 0.300 | 0.977 | 0.870 | **2.75** | **2.90** |
| 200 | 83.9 cm⁻¹ (20) | 1.650 | 0.176 | 0.898 | 0.778 | 0.54 | 4.41 |

At σ_L = 120 nm — the value that reproduces the experimentally observed cavity linewidth (~50 cm⁻¹, Q ≈ 30) — identical true kinetics return off/on = 2.7–2.9 for both readout methods, with the off-resonance arm nearly clean and the on-resonance arm apparently slowed. The published benzaldehyde/acetophenone ratios are 1.5–2.3.

**Measured-position robustness test.** Literature validation subsequently fixed several band positions by measurement: the ν(C=O)+ν(CH) doublet lies at 4400/4500 cm⁻¹ (not 4460/4540; Powers, Harper, Tai, Anal. Chem. 1960), the DCE solvent combination is a doublet at 4413/4441 (not a single 4400 band), the vinyl 4485 and aromatic 4063 estimates are confirmed. Re-running at σ_L = 120 nm with the measured set inverts the on-resonance artifact: the probe's nearest strong neighbor is now the *constant* solvent component at 4441, which carves fixed dips into the broadened envelope; the mode drifts through this fixed comb and the raw-maximum readout hops lobe-to-lobe, adding ~56 cm⁻¹ of fake shift — the on-resonance arm now *over*-reports the rate 4.9× (off/on = 0.18), while the line-fit readout loses the mode identity entirely (prominence collapse at x ≈ 0.07) and returns an ill-defined value. The off-resonance arm is unchanged (0.89–0.98) in every variant. Doubling the vinyl-band amplitude changes results by 1–2 %. Conclusion: the artifact's magnitude is robust but its sign is not — a ±30 cm⁻¹ shift in weak-band positions, well inside realistic uncertainty for solution spectra, swings the extracted rate from 3× too slow to 5× too fast to undefined. The specific quantitative match to the published ratios obtained with the estimated set is therefore not evidence that those ratios were artifacts; the demonstrated fragility of the readout is the durable finding. The published figures place the experimental probe near 4630 cm⁻¹, and whether its actual neighborhood contained reaction-dependent bands cannot be checked because no broadband spectra versus time are published; a measured NIR spectrum of the real reaction mixture would settle it.

Michon & Simpkins analyzed the complementary readout class — in-cavity molecular absorbance in the visible, where non-uniformity inflates apparent extinction and produces +60 %/−30 % rate errors — and did not treat FP-mode-shift readouts; the two studies together cover both readout classes used in VSC kinetics.

## 8. Action-spectrum emulation

The papers' strongest evidence is the action spectrum: apparent rate versus static-cavity tuning traces the C=O band shape (2020; 2022 Fig. 2g, ~2.4× modulation). Emulation: 21 cavity lengths spanning one FSR of detuning δ of the mode-5 ladder across the band, each running the full 31-step kinetics with the band set, broadened spectra, experimenter-style probe choice (peak nearest 4600 cm⁻¹ at t = 0, re-chosen per cavity), both line-fit and argmax readouts, plus an identical no-band control scan.

Results: the no-band control is flat (modulation 1.02–1.09). With the estimated band set, κ_app(δ) is strongly modulated — 4.3× (fit) and 13× (argmax) — but the structure does not trace the C=O band. A rerun with the measured band set at σ_L = 120 nm (`action_scan_measured.jl`) gives the same verdict with the artifact inverted: a 4.9× *spike* at δ = 0 (matching the two-arm measured-set value exactly) that repeats at 5.5× one FSR away at δ = +147, argmax modulation 23×, every deviation beyond ~40 % sitting on a probe–band crossing, and clean-window probes within ~13 % of control. Every fit deviation beyond 20 % occurs where the chosen probe (which sawtooths across the window as L scans, fig. 12) lands within ~40 cm⁻¹ of the decaying 4460/4485/4540 group; probes in the clean 4630–4760 region stay within 7 % of control. The argmax dip at δ = 0 (κ_app/κ = 0.176) recurs identically at δ = +147 cm⁻¹ — impossible for a genuine resonance effect. Conclusion: bystander optics injects large, tuning-dependent scatter and fake on/off differences into k(δ), but does not produce a clean band-shaped dip centered on resonance. A smooth Lorentzian action spectrum therefore remains unexplained by any artifact examined here.

## 9. Implications for the on/off control

- Single-mode FP-shift rate constants are unreliable at the factor-of-several level, in either direction, whenever any band — decaying, growing, or constant — lies within roughly one mode linewidth of the probe. With estimated band positions the fake off/on ratio was 2.7–2.9 (matching the published 1.5–2.3 in sign and size); with literature-measured positions it flipped to 0.18 (on-resonance over-reporting ~5×) or the tracked mode was lost outright. The tabulated ratios are therefore not evidence of rate modification: the measurement cannot distinguish chemistry from spectral-neighborhood effects at the claimed precision, and its output is hypersensitive to details the papers do not report. The on-resonance tuning condition elevates the risk because combinations of the coupled fundamental populate the tracking window.
- The band-shaped action spectra are not reproduced by any mechanism examined (photothermal, drift, calibration, non-uniformity, bystander bands) and are now the load-bearing evidence for a genuine VSC effect. Reproducing a published smooth k(δ) trace with sparse detuning sampling of the artifact's jagged structure would require coincidence, not systematics.
- Independent of the bands, the static on/off comparison has structural weaknesses: the arms differ in cavity length and mode ladder; the off-resonance detuning is unreported; the on-resonance tuning decays during a run (Section 6) while the off-resonance condition is constant; and the coupling decays as $\sqrt{1-x}$ in every run.
- Remedies, all cheap: publish broadband spectra versus time; track two or more uncoupled modes (disagreement between their conversion curves flags band contamination and separates index change from length drift); fit line shapes instead of taking raw maxima; choose probe windows free of reactant/product combination bands; report the off-resonance spacing; and monitor mode contrast as a non-uniformity diagnostic (Michon & Simpkins).

## 10. Numerical checks and caveats

Checks (all pass): halving the spectral step changes κ_app by 0.0014 %; changing the fit window ±0.8 → ±0.5 FWHM changes it by 0.003 %; the sign of the S2 probe shift (red shift of +0.46 cm⁻¹ as the band above which the probe sits decays) matches the dispersion formula; broadened-fit readout reproduces the ideal-fit κ within 0.2 % (on) / 0.6 % (off) in the band-free case; argmax tracking is strictly monotonic; the extreme band-set κ values were traced to their mechanisms in the tracked-position data (envelope pinning, lobe locking), not to numerical degeneracies; the no-band action-scan control is flat.

Caveats: the off-resonance spacing is an assumption (half-FSR) standing in for an unreported experimental parameter; the FTIR instrument function in the argmax readout is assumed (4 cm⁻¹ ILS, 1 cm⁻¹ grid); bystander band positions carry ±30–50 cm⁻¹ where estimated and intensities are good to a factor ~3 (the ×3 variant brackets this); the product is modeled through the bulk-index term and the disappearance of reactant bands, with no new product bands; peak finding on broadened spectra uses 15 cm⁻¹ Gaussian pre-smoothing to suppress quadrature ripple (fits are on raw data); the 2022 paper's own drift report contains a sign inconsistency (index stated to rise while modes shift blue), so the drift analysis brackets both signs.

## 11. Reproduction and file index

From the repository root: `julia --project=. vsc_kinetics/scripts/<script>.jl`, in order: `cavity_setup.jl`, `kinetics_readout.jl`, `mode_map.jl`, `checks.jl`, `drift_dose.jl`. The threaded scripts `readout_method.jl`, `bystander_bands.jl`, `action_scan.jl`, `bystander_sigma.jl` require `julia --project=. -t 8 --gcthreads=1` (a Julia 1.12 parallel-GC segfault occurs under the allocation-heavy threaded sweep otherwise; see the script headers). `action_scan.jl` runs ~20 min; the rest are seconds to minutes.

    vsc_kinetics/
    ├── REPORT.md                      this document
    ├── scripts/
    │   ├── model.jl                   shared: dielectric, band sets, stacks, broadening, tracking, readouts, fits
    │   ├── cavity_setup.jl            L_on, L_off, A0, mode table          → fig 1, cavity_setup.csv
    │   ├── kinetics_readout.jl        time series + probe readout          → figs 2-4, kinetics_readout.csv, tracked_modes_*.csv
    │   ├── mode_map.jl                per-mode artifact map                → figs 5-6, mode_map.csv
    │   ├── checks.jl                  convergence / window / sign checks
    │   ├── readout_method.jl          broadened + argmax readouts, no bands → figs 7-8, readout_method.csv
    │   ├── drift_dose.jl              static-run detuning and splitting    → fig 9, drift_dose.csv
    │   ├── bystander_bands.jl         probe readout with NIR band set      → fig 10, bystander_bands.csv
    │   ├── action_scan.jl             Fig-2g emulation, 21 detunings       → figs 11-12, action_scan.csv
    │   ├── bystander_sigma.jl         σ_L sensitivity of band artifacts    → fig 13, bystander_sigma.csv
    │   ├── demo_figure.jl             two-panel demonstration figure       → fig 14
    │   ├── molecular_spectra.jl       model medium spectra + Coblentz overlay → fig 15
    │   └── bystander_measured.jl      measured-position robustness test    → fig 16, bystander_measured.csv
    ├── figures/                       1_cavity_setup … 13_sigma_sensitivity (.png + .pdf, gitignored)
    ├── data/                          all CSVs named above
    └── scratch/                       RESULTS_NOTES.md (raw run summaries), diagnostic scripts, logs

*All numbers in this report are printed by the scripts above; paper facts are from the cited publications and their SI as archived in the local Zotero library (2026-08-19).*
