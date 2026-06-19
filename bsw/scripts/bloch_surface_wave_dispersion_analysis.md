# Bloch surface waves on a truncated Ta₂O₅/SiO₂ DBR — analysis & design notes

Companion to [`bloch_surface_wave_dispersion.jl`](bloch_surface_wave_dispersion.jl).
That script reproduces a reference design (a TE Bloch surface wave, BSW, laid out
with a hand-rolled 2×2 Yeh matrix) using the registered 4×4 (Berreman/Passler)
`TransferMatrix.jl`. This note explains what it computes, what is and isn't
physically accurate, and the design subtlety that makes the structure hard to get
right. The reproduction operates at 633 nm — a reconstructed operating wavelength that
lands inside the angle-shifted gap, not the 800 nm target. Because the surface-mode
dispersion map is wavelength-specific (the whole `(a, β)` map slides bodily with λ),
every operating point below is referenced to a definite wavelength.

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

Because `n_eff > 1`, the mode cannot be excited from air. It is coupled through a
high-index medium — here the **soda-lime substrate** (`n ≈ 1.52`) in a Kretschmann
(prism/substrate) geometry. That requires `1 < n_eff < n_substrate`, i.e. a real angle
in the substrate but evanescent in air.

---

## 2. What the script computes (3 panels)

| Panel | Quantity |
|---|---|
| A | TE surface-mode **dispersion condition** vs SiO₂ termination thickness `a` and β |
| B | TE **field profile** \|E_y\|² at the design termination thickness `a₀ = 159.7 nm` (the value of the swept `a` read off panel A) |
| C | TE **reflectance** coupling in from the substrate |

Its purpose is a **layer-design tool**: fix the wavelength, then read off the SiO₂
spacer thickness `a` that places a surface mode at a chosen point in `(a, β)`.

---

## 3. The dispersion condition: 2×2 `|E|=0` ↔ 4×4 `Γ[3,3]=0`

The 2×2 Yeh method finds a guided/surface mode from the total
transfer matrix `(E F; G H)` via **`E = 0`** — the condition for a finite outgoing
field with no incoming wave (a pole of the scattering coefficient).

The 4×4 method needs the equivalent element. `TransferMatrix.transfer` derives the s/p
coefficients from the system matrix `Γ` (its internal `calculate_tr(Γ)` step); for an
**isotropic, non-magnetic** stack `Γ` block-diagonalises and

```
t_ss = Γ[1,1] / (Γ[1,1]·Γ[3,3] − Γ[1,3]·Γ[3,1])  →  1/Γ[3,3]
```

so the **TE (s-pol) mode condition is `Γ[3,3] = 0`** — a pole of `t_ss`. This is the
correct 4×4 translation of the 2×2 `E = 0`. (Note the non-obvious index ordering: after
the `Λ_1324` permutation in `propagate`, s-pol lives in the `[3,3]` block. The script
gets this right.) **Verdict: the method is sound.** The full 16-element `Γ` decomposition
and the Yeh-block identification are in [`../REPORT.md`](../REPORT.md) §2.3.

---

## 4. It really is a gap-confined BSW

At the BSW operating point (`n_eff ≈ 1.13`, θ_glass ≈ 48°) a 30-period mirror shows
`Rss ≈ 0.99` across **600–750 nm** — a fully developed Bragg gap — and the modal field
peaks at the air surface and decays into the stack, confirming a genuine gap-confined
surface mode rather than a numerical artifact. (Band diagram:
[`../figures/bsw_banddiagram.png`](../figures/bsw_banddiagram.png).)

---

## 5. The design subtlety: **the gap blue-shifts at oblique incidence**

This is the crux of why the structure is hard to design, and the most important point
in this note.

The DBR is quarter-wave for a **normal-incidence** gap centered at the target **800 nm**;
its measured normal-incidence stopband spans ~800–900 nm. These normal-incidence values
are the reference against which the oblique blue-shift is measured. But a BSW lives at
**oblique** incidence, where the TE gap **blue-shifts**. For this stack:

| at n_eff | TE gap sits at |
|---|---|
| 0 (normal) | ~800 nm |
| 1.13 (the BSW angle) | ~600–750 nm |

So **the DBR center wavelength and the BSW operating wavelength are not the same
number.** The nominal layer thicknesses (Ta₂O₅ 98.5 / SiO₂ ~137 nm) support a clean
BSW at **~650–720 nm**, *not* at 800 nm. At 800 nm the gap has moved out of the
excitable `1 < n_eff < 1.52` window, leaving only a shallow near-grazing resonance
(`n_eff ≈ 1.46`, θ ≈ 74°) that is not well confined.

**Putting a BSW at 800 nm requires scaling the period up** (~15–30%, thicker layers) so
that the *oblique* gap — not the normal one — lands at 800 nm. The principled recipe
is an **angle-matched quarter-wave**: choose a target `n_eff`, then set

```
n_i · cosθ_i · t_i = λ/4,   cosθ_i = √(1 − (n_eff/n_i)²)
```

so the gap center sits at λ for that angle. The final 800 nm design, and all verified
numbers, are in [`../REPORT.md`](../REPORT.md) (the adopted cappaper winner).

---

## 6. Physical caveats

Two limitations are inherent to this kind of calculation and matter when reading any of
the numbers above.

1. **`Re(E) = 0` is only a proxy for the true mode condition `|E| = 0`.** Contouring
   `Re(Γ[3,3]) = 0` (equivalently `Re(E) = 0`) is not the same as the mode condition
   `|Γ[3,3]| = 0` (`|E| = 0`). For a leaky mode the denominator is complex and never
   exactly zero, so the real-part-zero proxy fires at **every Fabry–Pérot phase
   crossing** and draws many spurious branches rather than one clean dispersion curve;
   the genuine surface mode must then be identified by its reflectance signature, not by
   the proxy contour alone. A real-arithmetic 2×2 `E = 0` test for a bound mode is
   cleaner.

2. **A lossless reflectance "dip" is not physically meaningful in depth.** For an
   `n_eff > 1` surface mode (evanescent in air) the substrate is the *only* open port,
   so a lossless structure **must reflect all incident power** (`|R| = 1`); any apparent
   dip in a lossless calculation is a numerical artifact at the sharp pole. A **real**
   dip requires absorption (realistic Ta₂O₅ loss) or scattering, and its depth is then
   set by **critical coupling** — matching the substrate-leakage rate (tuned by the
   number of periods and the spacer) to the loss rate. Only the dip *position* (the mode
   location) is meaningful in a lossless calculation, never its depth. The
   critical-coupling tuning is derived in
   [`bsw_coupling_pedagogy.md`](bsw_coupling_pedagogy.md).

---

## 7. Placing a BSW at 800 nm

Placing a BSW at 800 nm requires scaling the period up so the **oblique** gap — not the
normal-incidence one — lands at the target wavelength (the angle-matched quarter-wave
reasoning of §5). A uniform-scaling demonstration is in
[`bsw_design_800nm.jl`](bsw_design_800nm.jl). The selected 800 nm design and all verified
numbers are in [`../REPORT.md`](../REPORT.md) (the adopted cappaper winner); no design
geometry is reproduced here, so the report remains the single source of truth.
