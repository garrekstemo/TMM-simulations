# Bloch surface waves on a truncated Ta₂O₅/SiO₂ DBR — analysis & design notes

Companion to [`bloch_surface_wave_dispersion.jl`](bloch_surface_wave_dispersion.jl).
That script reproduces a colleague's slides (a TE Bloch surface wave, BSW, designed
with a hand-rolled 2×2 Yeh matrix) using the registered 4×4 (Berreman/Passler)
`TransferMatrix.jl`. This note explains what it computes, what is and isn't
physically accurate, and the design subtlety that makes the structure hard to get
right.

---

## 1. What a Bloch surface wave is

A BSW is a surface electromagnetic mode bound to the interface between a **truncated
1-D photonic crystal** (a Ta₂O₅/SiO₂ Bragg mirror) and an external medium (air). It
is confined by two different mechanisms acting on the two sides:

- **Air side:** the in-plane wavevector satisfies `β > n_air·k₀`, i.e. the effective
  index `n_eff = β/k₀ > 1`, so the field is **evanescent in air** (total internal
  reflection).
- **Mirror side:** the mode sits inside the **photonic band gap** of the periodic
  stack, so it cannot radiate into the mirror (Bragg reflection).

Because `n_eff > 1`, the mode cannot be excited from air. You couple to it through a
high-index medium — here the **soda-lime substrate** (`n ≈ 1.52`) in a Kretschmann
geometry (slide 7). That requires `1 < n_eff < n_substrate`, i.e. a real angle in the
substrate but evanescent in air.

---

## 2. What the script computes (3 panels)

| Panel | Quantity | Colleague's slide |
|---|---|---|
| A | TE surface-mode **dispersion condition** vs SiO₂ termination thickness `a` and β | Slide 6 left ("SiO₂ thickness vs β") |
| B | TE **field profile** \|E_y\|² at the design `a₀ = 159.7 nm` | Slide 6 right / slide 4 |
| C | TE **reflectance** coupling in from the substrate | Slide 7 geometry |

Its purpose is a **layer-design tool**: fix the wavelength, then read off the SiO₂
spacer thickness `a` that places a surface mode where you want it in `(a, β)`.

---

## 3. The dispersion condition: 2×2 `|E|=0` ↔ 4×4 `Γ[3,3]=0`

The colleague's 2×2 Yeh method (slide 5) finds a guided/surface mode from the total
transfer matrix `(E F; G H)` via **`E = 0`** — the condition for a finite outgoing
field with no incoming wave (a pole of the scattering coefficient).

The 4×4 method needs the equivalent element. From `TransferMatrix.calculate_tr`,
for an **isotropic, non-magnetic** stack the system matrix `Γ` block-diagonalises and

```
t_ss = Γ[1,1] / (Γ[1,1]·Γ[3,3] − Γ[1,3]·Γ[3,1])  →  1/Γ[3,3]
```

so the **TE (s-pol) mode condition is `Γ[3,3] = 0`** — a pole of `t_ss`. This is the
correct 4×4 translation of her `E = 0`. (Note the non-obvious index ordering: after
the `Λ_1324` permutation in `propagate`, s-pol lives in the `[3,3]` block. The script
gets this right.) **Verdict: the method is sound.**

---

## 4. It really is a gap-confined BSW (verified)

At the operating point the script finds (`n_eff ≈ 1.13`, θ_glass ≈ 48°), a 30-period
mirror has `Rss ≈ 0.99` across **600–750 nm** — a fully developed Bragg gap — and the
field peaks at the air surface and decays into the stack. So the mode is a genuine
Bloch surface wave, not an artifact. (See `../scratch/bsw_gapcheck.jl`,
`../scratch/bsw_banddiagram.jl`; band diagram in `../figures/bsw_banddiagram.png`.)

---

## 5. The design subtlety: **the gap blue-shifts at oblique incidence**

This is the crux of why the structure is hard to design, and the most important point
in this note.

The DBR is quarter-wave for a **normal-incidence** gap centered at **800 nm**
(slide 2; measured stopband ~800–900 nm, slide 8). But a BSW lives at **oblique**
incidence, where the TE gap **blue-shifts**. For this stack:

| at n_eff | TE gap sits at |
|---|---|
| 0 (normal) | ~800 nm |
| 1.13 (the BSW angle) | ~600–750 nm |

So **the DBR center wavelength and the BSW operating wavelength are not the same
number.** The nominal layer thicknesses (Ta₂O₅ 98.5 / SiO₂ ~137 nm) support a clean
BSW at **~650–720 nm**, *not* at 800 nm. At 800 nm the gap has moved out of the
excitable `1 < n_eff < 1.52` window, leaving only a shallow near-grazing resonance
(`n_eff ≈ 1.46`, θ ≈ 74°) that is not well confined.

**To put a BSW at 800 nm you must scale the period up** (~15–30%, thicker layers) so
that the *oblique* gap — not the normal one — lands at 800 nm. The principled recipe
is an **angle-matched quarter-wave**: choose a target `n_eff`, then set

```
n_i · cosθ_i · t_i = λ/4,   cosθ_i = √(1 − (n_eff/n_i)²)
```

so the gap center is at λ for that angle. See §7 for the resulting design.

---

## 6. Caveats of the reproduction (read before trusting numbers)

1. **The wavelength λ = 633 nm was guessed.** The script back-solved it from the
   β-axis range, not from the colleague's design. It happens to land in the
   angle-shifted gap (so it's physically valid), but it is **not her intended 800 nm**.
   The whole map moves with λ.

2. **Panel A plots `Re(E) = 0`, not `|E| = 0`.** It contours
   `Re(Γ[3,3])/|Γ[3,3]| = 0`. For a leaky mode `Γ[3,3]` is complex and never exactly
   zero, so this proxy draws a contour at **every Fabry–Pérot phase crossing** — hence
   the many cyan lines, not one clean dispersion curve. The actual BSW must be picked
   out by the reflectance feature (panel C). Her real-arithmetic 2×2 `E = 0` for a
   bound mode is cleaner — a likely source of map-to-map discrepancies.

3. **Lossless reflectance "dips" are not physically meaningful in depth.** The
   RefractiveIndex models are lossless at these wavelengths (`imag(n) = 0`). For an
   `n_eff > 1` mode (evanescent in air) the substrate is the *only* open port, so a
   lossless structure **must reflect all the power** (`|R| = 1`); the apparent dip is a
   numerical artifact at the sharp pole (energy check: `Rss + Tss ≈ 0.002 ≠ 1`, see
   `../scratch/bsw_energycheck.jl`). A **real** BSW reflectance dip requires absorption or
   scattering: adding `k ≈ 1e-4` to Ta₂O₅ turns the artifact into a genuine power dip
   (`Rss: 0.99 → 0.73 → 0.99`), whose depth is then set by **critical coupling**
   (matching the substrate-leakage rate, tuned by the number of periods and spacer, to
   the loss rate). Only the dip *position* (mode location) is meaningful in the
   lossless calculation — not its depth.

4. **Minor:** the periodic SiO₂ is derived as the quarter-wave partner
   `t_L = t_H·nH/nL` (≈142.7 nm at 633 nm), not the colleague's 136.9 nm.

**Bottom line.** The method (Γ[3,3]=0), the geometry (substrate-side Kretschmann
coupling), and the field physics are all correct, and the code does generate a real
BSW. The two things that keep it from faithfully reproducing her *intended* result are
inputs, not bugs: the **wavelength is a guess**, and the **dispersion map and the
reflectance-dip depth need the `|E|=0` and loss corrections** above.

---

## 7. A BSW designed for 800 nm

Script: [`bsw_design_800nm.jl`](bsw_design_800nm.jl) → `../figures/bsw_design_800nm.png`.

The colleague's structure already hosts a *surface-confined* BSW (just at the wrong
wavelength), so the cleanest fix is **uniform scaling**: multiply every layer
thickness by `s` to slide the same mode to 800 nm. A scan over `s`
(`../scratch/bsw_uniformscale.jl`) shows surface-confined modes (field peak within
~20 nm of the air surface, 60–74 % of the energy in the outer layers) appear for
`s ≈ 1.1–1.36`. Picking **`s = 1.25`** gives a well-balanced design:

| Layer (substrate → air) | thickness |
|---|---|
| soda-lime substrate | semi-∞ |
| SiO₂ spacer `a` (swept) | **199.6 nm** |
| [ Ta₂O₅ **123.1** / SiO₂ **176.6** ] × 5 | quarter-wave period |
| SiO₂ cap | **27.9 nm** |
| Ta₂O₅ cap | **21.4 nm** |
| air | semi-∞ |

Verified at 800 nm: **n_eff = 1.115** (θ_glass = 47.3°), field **peaks 19 nm from the
air surface with 74 % of the energy confined there**, the mode sits in a clean Bragg
gap (30-period mirror Rss = 0.995 at that angle), and the substrate-side reflectance
shows a genuine BSW dip (depth 0.14 with k_Ta₂O₅ = 2e-4).

**Tuning knobs (design family):**
- **`s` (overall scale)** sets the operating point: larger `s` → higher n_eff (tighter
  air-side confinement) but weaker coupling. `s = 1.25` → n_eff ≈ 1.11; `s = 1.30` →
  n_eff ≈ 1.14.
- **Spacer `a` and number of periods** set the *coupling depth* (substrate-leakage rate
  vs loss). Tune these — together with the real material loss — for critical coupling
  (a deep dip), as in §6 caveat 3.
- **Note:** the periodic SiO₂ here is the equal-optical-thickness quarter-wave partner
  (`n_H t_H = n_L t_L`), matching the colleague's design style. An *angle-matched*
  quarter-wave (§5) for a target n_eff is an alternative that pins the gap center more
  precisely (e.g. n_eff = 1.20 → Ta₂O₅ 116 / SiO₂ 240 nm), at the cost of a much
  thicker SiO₂ layer.
