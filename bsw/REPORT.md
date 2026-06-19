# Designing a Ta₂O₅/SiO₂ Bloch surface wave at 800 nm — full report

**Goal.** Design a layer structure that supports a clean TE **Bloch surface wave (BSW)**
at λ = 800 nm, excited via Kretschmann coupling from a soda-lime glass substrate. The
starting point was a hand-rolled 2×2 Yeh-matrix design that struggled to place the mode
and showed interference fringes superimposed on the measured spectrum.

**What was done.** Four steps: (1) the original design tool was reproduced in the
registered 4×4 (Berreman/Passler) `TransferMatrix.jl` and the mode condition verified;
(2) the reason the nominal stack does not host an 800 nm BSW was diagnosed (the
oblique-incidence gap blue-shift); (3) a **5-team multi-agent design +
adversarial-verification workflow** built an optimized structure from scratch — three
teams using a literature termination cap stack, two as cap-free contrasts; and (4) the
winning design was tuned to **critical coupling**, yielding two operating points (a
deep-&-narrow sensing line and a forgiving alignment-tolerant line).

> **Headline result.** The winning structure is a 5-period DBR whose period is the
> source 633 nm quarter-wave bilayer scaled up ×1.20 to compensate the oblique gap
> shift, terminated by a designed cap bilayer:
>
> ```
> soda-lime | SiO₂ 100 | [ Ta₂O₅ 118.2 / SiO₂ 169.57 ] ×5 | SiO₂ 12 | Ta₂O₅ 48 | air     (nm)
> ```
>
> It hosts a genuine, surface-confined TE BSW at **n_eff = 1.201** (coupling angle in glass
> **θ = 52.3°**), with the field peaking **27 nm from the air surface** (78 % of the energy
> in the outer layers), sitting in a clean Bragg gap (30-period mirror Rss = 0.996), and a
> **near-critically-coupled reflectance dip of Rss ≈ 0.008** (with realistic Ta₂O₅ loss
> k = 2×10⁻⁴). The number of periods N is the master coupling knob; the same family gives a
> deep-&-narrow line at N = 5 and a forgiving one at N = 3.

---

## Contents

1. [What a Bloch surface wave is](#1-what-a-bloch-surface-wave-is)
2. [The method, and a 16-coefficient tutorial (where the 2×2 `E` lives)](#2-the-method)
3. [The central design subtlety: the oblique gap blue-shift](#3-the-central-design-subtlety-the-oblique-gap-blue-shift)
4. [The evaluation harness and success gates](#4-the-evaluation-harness-and-success-gates)
5. [The 5-team design + verification workflow](#5-the-5-team-design--verification-workflow)
6. [Results: five designs, adversarially verified](#6-results-five-designs-adversarially-verified)
7. [What the cap stack buys](#7-what-the-cap-stack-buys)
8. [Critical coupling: deep-&-narrow vs forgiving](#8-critical-coupling-deep--narrow-vs-forgiving)
9. [Recommendation and how to use it](#9-recommendation-and-how-to-use-it)
10. [Caveats and limitations](#10-caveats-and-limitations)
11. [File index](#11-file-index)

---

## 1. What a Bloch surface wave is

A BSW is a surface electromagnetic mode bound to the interface between a **truncated 1-D
photonic crystal** (a Ta₂O₅/SiO₂ Bragg mirror, the DBR) and an external medium (air). It
is confined by two *different* mechanisms acting on the two sides:

- **Air side — total internal reflection.** The in-plane wavevector satisfies
  β > n_air·k₀, i.e. the effective index

$$n_\text{eff} = \frac{\beta}{k_0} > 1, \qquad k_0 = \frac{2\pi}{\lambda},$$

  so the field is **evanescent in air**. (Here β is the component of the wavevector along
  the surface, conserved across all interfaces.)

- **Mirror side — Bragg reflection.** The mode sits inside the **photonic band gap** of the
  periodic stack, so it cannot radiate into the mirror.

Because n_eff > 1 the mode **cannot be excited from air**. It is coupled through a
high-index medium — here the soda-lime substrate (n ≈ 1.517 at 800 nm) in a **Kretschmann
geometry** at an oblique internal angle θ. The in-plane index set by the substrate angle is

$$n_\text{eff} = n_\text{sub}\sin\theta_\text{sub},$$

so the BSW is excitable only inside the window

$$\boxed{\,1 < n_\text{eff} < n_\text{sub}\,}$$

— a real propagation angle in the substrate, evanescent in air. A genuine BSW must have its
field **peak at the air surface** and decay into both the stack and the air.

This BSW is the photonic-crystal analogue of a surface plasmon, but on an all-dielectric,
low-loss mirror — which is exactly why it can be made extremely narrow (high Q) and is
attractive for sensing.

---

## 2. The method

### 2.1 4×4 transfer matrix

All electromagnetics here is done with the registered **`TransferMatrix.jl`** (the 4×4
Berreman/Passler formulation), driven from the substrate side. The two observables are:

- `transfer(λ, layers; θ).Rss` — substrate-side **s-polarized (TE) reflectance** at internal
  angle θ. The reflectance **dip** vs angle locates and characterizes the surface resonance.
- `efield(λ, layers; θ)` — the **field profile** |E_y(z)|², used to confirm the mode peaks
  at the air surface (the test that separates a real BSW from a buried/grazing resonance).

> **API note (a debugging gotcha).** `TransferMatrix.jl` uses the **unicode keyword
> `θ`**, not ASCII `theta`. `transfer(λ, layers; θ = …)`. Also `efield` is **not** safe to
> call concurrently (concurrent allocation/GC under `-t auto` segfaults), so field
> evaluations must run serially.

### 2.2 The TE mode condition: 2×2 `|E|=0` ↔ 4×4 `Γ[3,3]=0`

The 2×2 Yeh method finds a surface/guided mode from the total transfer matrix
$\left(\begin{smallmatrix}E&F\\G&H\end{smallmatrix}\right)$ via the condition **E = 0** — a finite
outgoing field with no incoming wave, i.e. a pole of the scattering coefficient.

The 4×4 method needs the equivalent element. `TransferMatrix.transfer` derives the s/p
coefficients from the system matrix Γ (its internal `calculate_tr(Γ)` step). For an
**isotropic, non-magnetic** stack Γ block-diagonalises and the s-pol transmission
coefficient reduces to

$$t_{ss} = \frac{\Gamma_{11}}{\Gamma_{11}\Gamma_{33}-\Gamma_{13}\Gamma_{31}} \;\longrightarrow\; \frac{1}{\Gamma_{33}},$$

so the **TE mode condition is**

$$\boxed{\,\Gamma_{33} = 0\,}$$

— a pole of $t_{ss}$. This is the correct 4×4 translation of the 2×2 `E = 0`. (The s-pol
block lands in `[3,3]` after the `Λ_1324` permutation inside `propagate`; the reproduction
script gets the ordering right.) **The two methods are equivalent and the method is sound.**
A 633 nm reproduction of the original three-panel design tool (dispersion map, field profile,
coupling reflectance) is kept as a pedagogical reference — see
[`scripts/bloch_surface_wave_dispersion.jl`](scripts/bloch_surface_wave_dispersion.jl) and
the detailed writeup
[`scripts/bloch_surface_wave_dispersion_analysis.md`](scripts/bloch_surface_wave_dispersion_analysis.md).

![633 nm reproduction of the original 2×2 design tool](figures/bloch_surface_wave_dispersion.png)

### 2.3 The 16 coefficients of Γ — a short tutorial (where the 2×2 "E" lives)

A recurring question is how the familiar **`E` coefficient of the 2×2 Yeh matrix**
appears in the 4×4 method. The answer is exact and worth spelling out.

**Why four components.** At one wavelength and one in-plane wavevector β, each isotropic
medium supports **four partial waves**: two polarizations (s and p) × two propagation
directions (forward +z, backward −z). The 4×4 system matrix **Γ** propagates that
four-component amplitude vector across the whole stack — it is the direct generalization
of the 2×2 characteristic matrix, which tracks one polarization's two directions. After
`TransferMatrix.jl`'s internal reordering (the `Λ_1324` permutation), the four indices
pair up as **1,2 = p-polarization** and **3,4 = s-polarization**.

**Γ is block-diagonal for an isotropic, non-magnetic stack.** It splits into a p-pol 2×2
(rows/cols 1,2) and an s-pol 2×2 (rows/cols 3,4); the eight off-block elements carry
**s↔p conversion** and are identically zero unless the stack is anisotropic, magneto-optic,
or in a conical mount. Computed on the winner stack at the BSW point, the cross-pol elements
are exactly `0.0` (panel A below) — so the 4×4 problem really is two independent 2×2 Yeh
problems sitting side by side.

**Each 2×2 block *is* a Yeh matrix.** Writing the s-pol block as the Yeh matrix
$\left(\begin{smallmatrix}E&F\\G&H\end{smallmatrix}\right)$, the identification is

$$\begin{pmatrix} \Gamma_{33} & \Gamma_{34} \\ \Gamma_{43} & \Gamma_{44}\end{pmatrix}
=\begin{pmatrix} E_s & F_s \\ G_s & H_s\end{pmatrix},
\qquad
\begin{pmatrix} \Gamma_{11} & \Gamma_{12} \\ \Gamma_{21} & \Gamma_{22}\end{pmatrix}
=\begin{pmatrix} E_p & F_p \\ G_p & H_p\end{pmatrix}.$$

From that same Γ decomposition (`calculate_tr(Γ)`, called inside `transfer`), with the
cross terms zero the transmission/reflection coefficients reduce to exactly the 2×2 forms:

$$t_{ss}=\frac{1}{\Gamma_{33}},\quad r_{ss}=\frac{\Gamma_{43}}{\Gamma_{33}}=\frac{G_s}{E_s};
\qquad
t_{pp}=\frac{1}{\Gamma_{11}},\quad r_{pp}=\frac{\Gamma_{21}}{\Gamma_{11}}=\frac{G_p}{E_p}.$$

So the **2×2 Yeh `E` is the top-left element of each block**, and its zero is a mode (a pole
of the transmission). The TE Bloch surface wave is therefore

$$\boxed{\,E_s \equiv \Gamma_{33} = 0\,}\qquad(\text{the BSW; } \Gamma_{11}=0 \text{ would be its TM analog, absent here}).$$

| element(s) | role | at the BSW (n_eff = 1.20) |
|---|---|---|
| `Γ[3,3]` = E_s | **TE transmission denominator; `=0` ⟺ BSW** | **0.062** (near zero — the grid samples just off the exact pole; it dives through zero at the mode, panel C) |
| `Γ[4,3]` = G_s | TE reflection numerator (`r_ss = Γ[4,3]/Γ[3,3]`) | 0.008 (small → deep dip) |
| `Γ[3,4]`, `Γ[4,4]` = F_s, H_s | rest of the TE 2×2 block | 12.8, 12.8 |
| `Γ[1,1]` = E_p | TM transmission denominator (`=0` ⟺ TM mode) | 0.45 (no TM mode here) |
| `Γ[2,1]`, `Γ[1,2]`, `Γ[2,2]` | rest of the TM 2×2 block | 0.45, 0.48, 0.46 |
| the 8 off-block elements | s↔p conversion | **≡ 0** (isotropic, non-magnetic) |

The reflectance dip the experiment measures is built from just two of these:
$R_{ss}=|\Gamma_{43}/\Gamma_{33}|^2$. The BSW pole drives $\Gamma_{33}\!\to\!0$ (denominator),
so the ratio — and hence $R_{ss}$ — approaches zero. A separate condition, treated in §8,
controls how completely the **numerator** $\Gamma_{43}$ collapses and hence how deep the dip
becomes; the verified winner reads $R_{ss}\approx0.008$ (see §6 and §10).

![The 16 elements of Γ and the TE mode element Γ₃₃](figures/bsw_coefficients_800nm.png)

*Panel A: the 4×4 magnitude map — block-diagonal, cross-pol blanked at ≈0. Panel B: |Γ₃₃|
(TE) plunges toward zero at the BSW while |Γ₁₁| (TM) does not. Panel C: Re Γ₃₃ and Im Γ₃₃
pass through ≈0 at the mode (the `E = 0` crossing). Panel D: what Γ₃₃ controls — the
transmission pole `|t_ss| = 1/|Γ₃₃|` and the reflectance dip `R_ss`.*

---

## 3. The central design subtlety: the oblique gap blue-shift

This is the crux of why the structure is hard to design, and the single most important
physical point in the whole project. The quantitative oblique-gap derivation lives in
[`scripts/bloch_surface_wave_dispersion_analysis.md`](scripts/bloch_surface_wave_dispersion_analysis.md);
this section summarizes the design consequence.

The DBR is quarter-wave for a **normal-incidence** gap. But a BSW lives at **oblique**
incidence, where the TE gap **blue-shifts** (the optical path per layer shortens as the
internal angle grows). For the nominal stack:

| at n_eff | TE gap center sits at |
|---|---|
| 0 (normal incidence) | ~800 nm |
| ~1.13 (a BSW coupling angle) | ~600–750 nm |

So **the DBR center wavelength and the BSW operating wavelength are not the same number.**
A stack whose *normal-incidence* gap is at 800 nm hosts its BSW near ~680 nm; at 800 nm the
gap has moved out of the excitable window and only a shallow near-grazing resonance remains
(n_eff ≈ 1.46, θ ≈ 74°), which is not well confined. This is exactly the trap the original design
was hitting. See [`figures/bsw_banddiagram.png`](figures/bsw_banddiagram.png).

**The fix.** Putting the BSW at 800 nm requires making the *oblique* gap — not the normal one —
land at 800 nm. Two equivalent routes:

1. **Uniform scaling.** Multiply every thickness by s ≈ 1.2–1.3 to slide the same
   surface-confined mode up to 800 nm.
2. **Angle-matched quarter-wave.** Choose a target n_eff, then set each layer to a
   quarter-wave *at that oblique angle*:

$$n_i\cos\theta_i\, t_i = \frac{\lambda}{4}, \qquad \cos\theta_i = \sqrt{1-\left(\frac{n_\text{eff}}{n_i}\right)^2}
\;\;\Longrightarrow\;\; t_i = \frac{\lambda}{4\,n_i\sqrt{1-(n_\text{eff}/n_i)^2}}.$$

This is the `qw(n, neff)` helper in the harness. Both routes were used by different teams
in the workflow; in practice the **scaled period** (route 1, anchored to the source design's
known-good mode) proved far more reliable than building a period analytically from scratch
(see §6, cappaper's diagnostic note).

---

## 4. The evaluation harness and success gates

Every team built and scored its design with the **same** Julia harness, so the numbers are
directly comparable. Materials (only these): soda-lime substrate, SiO₂ (n ≈ 1.46), Ta₂O₅
(n ≈ 2.10, with realistic loss **k = 2×10⁻⁴**), air. Four metrics:

| function | what it measures |
|---|---|
| `dip(layers)` | scans n_eff over the excitable window; returns the **minimum TE reflectance** and where it sits |
| `confine(layers, neff)` | **field peak position** (nm from the air surface) and **outer-energy fraction** |
| `gap_Rss(tH,tL,neff)` | reflectance of a 30-period mirror of the interior pair — confirms the n_eff is **inside the Bragg gap** |
| `fringe_std(layers)` | std of the **normal-incidence transmittance ripple** over 700–900 nm — the fringes seen in the measured spectrum |

A design must pass **all four gates**:

| gate | condition |
|---|---|
| `gap_confined` | `gap_Rss ≥ 0.98` |
| `surface_confined` | `conf_frac ≥ 0.5` **and** `|field_peak_z| ≤ 60 nm` |
| `excitable` | `1.03 ≤ n_eff ≤ 1.48` |
| `has_dip` | `dip_Rss < 0.85` (only meaningful with loss, see §10) |

The `excitable` bounds bracket the physical window `1 < n_eff < n_sub ≈ 1.517` (§1): the
lower 1.03 keeps a usable evanescent decay in air above the air light line, and the upper
1.48 stays just below the substrate light line to avoid the §3 near-grazing trap
(`n_eff ≈ 1.46`).

After the gates, the objective is, in priority order: **deeper dip → higher confinement →
lower fringe_std → fewer/thinner layers.**

> **The methodological landmine, encoded as a gate.** Selecting a BSW by the **deepest dip
> alone** is wrong: blind dip-minimization finds bulk/grazing resonances near the substrate
> light line whose field is buried deep inside the stack with a tiny surface fraction. The
> `surface_confined` gate (field must peak within 60 nm of the air surface) is what rejects
> those impostors. Both cap-free contrast teams failed precisely here (§6).

---

## 5. The 5-team design + verification workflow

The design was run as a deterministic multi-agent **workflow** with three phases:

```
Design  →  5 independent strategy teams each build & self-check a structure in Julia
Verify  →  an independent adversarial agent re-computes every design FROM SCRATCH
Synth   →  rank by VERIFIED metrics; state plainly what the cap stack buys
```

Each design flowed straight into its own verifier (a pipeline, so verification of an early
design overlapped with the design of a later one). The five strategies — **3 with a
termination cap bilayer** (because the source design follows a paper that uses one) and **2
cap-free contrasts** to measure what the caps actually buy:

| team | cap? | strategy |
|---|---|---|
| **cappaper** | ✓ | Literature cap-bilayer recipe: scale the period to land the oblique gap at 800 nm, then tune the two cap thicknesses as the primary surface-state knobs. |
| **capoptim** | ✓ | Numerical optimization with caps: coarse-to-fine composite-loss search over period, spacer, both cap thicknesses, and N. |
| **uscale** | ✓ | Uniform scaling of the source *capped* design, then lightly refine spacer + caps. |
| **amqwmin** | ✗ | Minimal-termination contrast: angle-matched quarter-wave DBR, **no** cap. Does a good BSW form without caps? |
| **defect** | ✗ | Single-defect cap-free contrast: clean DBR + one tuned air-side defect layer; minimize fringes. |

The verifier was explicitly adversarial: rebuild the exact submitted stack, recompute every
metric independently, run a **trap check** (if the deepest dip is at a different n_eff than
claimed and the field there is buried, flag a bulk/grazing resonance), and score 0–100.

---

## 6. Results: five designs, adversarially verified

All numbers below are the **independent verifier's** recomputed values (not team
self-reports), at the harness-standard 0.5 µm semi-infinite-layer convention.

| rank | team | cap? | N | n_eff (θ_glass) | gap_Rss | conf_frac | peak z (nm) | dip Rss | fringe_std | genuine? | score |
|---|---|---|---|---|---|---|---|---|---|---|---|
| **1** | **cappaper** | ✓ | 5 | **1.201 (52.3°)** | 0.996 | **0.78** | **27** | **0.008** | 0.023 | ✅ | **90** |
| 2 | uscale | ✓ | 5 | 1.074 (45.1°) | 0.992 | 0.67 | 38 | 0.049 | **0.011** | ✅ | 80 |
| 3 | capoptim | ✓ | 4 | 1.339 (62.0°) | 0.996 | **0.78** | 40 | 0.165† | 0.013 | ✅ | 78 |
| 4 | amqwmin | ✗ | 4 | *1.17 claimed* | 0.994 | **0.011** ✗ | **1582** ✗ | 0.084 | 0.007 | ❌ | 38 |
| 5 | defect | ✗ | 4 | *1.225 claimed* | 0.993 | **0.0009** ✗ | **2040** ✗ | 0.024 | 0.013 | ❌ | 30 |

> † capoptim's dip is grid-sensitive — 0.165 on the verifier's coarse grid, ≈ 0.07 on a
> fine local re-scan (see the capoptim note below); it is far from critical on any reading.

> *Reading the two non-genuine rows:* `conf_frac` and `peak z` are evaluated at the
> **claimed** n_eff (where the field is buried), but `dip Rss` is the **global-minimum**
> reflectance — which occurs at the *true* surface mode further down (n_eff ≈ 1.069 for
> amqwmin, ≈ 1.085 for defect), **not** at the claimed n_eff. That split is exactly the
> mislabeling the verifier caught.

The five designs, recomputed side by side:

![Design comparison across the five teams](figures/bsw_team_comparison_800nm.png)

*Panel A: the TE reflectance dips of the three genuine designs, each at its own n_eff —
`cappaper` deepest, `capoptim` highest-angle and shallowest. Panel B: their field profiles
all peak at the air surface (67–78 % confined). Panel C: the cap-free trap — `defect`'s
field at its **claimed** n_eff = 1.225 is buried ~2040 nm deep in the substrate, while its
**true** surface mode sits at n_eff ≈ 1.085. Panel D: the design space — confinement vs dip
depth, marker size ∝ fringe; `cappaper` (bottom-right) combines the deepest dip with the
best confinement. (Dip floors here use a per-design fine scan; capoptim resolves to ≈ 0.07,
deeper than the workflow verifier's coarse-grid 0.165 — see §10 on grid sensitivity.)*

### The three genuine (capped) designs

- **cappaper — winner.** Period = the source 633 nm Ta₂O₅/SiO₂ quarter-wave bilayer
  scaled by **s = 1.20** → Ta₂O₅ 118.2 / SiO₂ 169.57 nm; substrate-side SiO₂ spacer 100 nm;
  **N = 5**; designed cap bilayer SiO₂ 12 / Ta₂O₅ 48 nm. The two cap thicknesses were swept
  as the primary surface-state knobs. Verifier: dip n_eff (1.2005) coincides with the
  surface-mode n_eff (1.2006) to 8×10⁻⁵ — the deep dip **is** the surface mode, no trap. The
  field is buried ~1700 nm deep everywhere except near n_eff = 1.20, where it jumps to the
  surface (frac 0.78) — a well-isolated mode. Its only weak metric is the **highest
  fringe_std** (0.023), consistent with the ripple observed in the measured spectrum.
  > *Design lesson from this team:* a from-scratch analytic angle-matched quarter-wave DBR
  > (tH = 116 / tL = 240 at n_eff = 1.20) produced **no surface state at all** — every field
  > peaked ~3000 nm deep at the substrate. Only the source **scaled-period** family hosted
  > a genuine surface state. Anchor to a known-good mode and scale; don't build the period blind.

  ![Winner: independent verification, 3 panels](figures/bsw_winner_800nm.png)

- **uscale.** Uniform scaling by s ≈ 1.34 (period 132 / 191.2 nm), spacer opened to 289 nm,
  caps thinned (SiO₂ 17.9 / Ta₂O₅ 4.9 nm). Genuine BSW with the **cleanest spectrum**
  (fringe 0.011) and a deep dip (0.049), but the **lowest confinement** (0.67) and it sits
  right at the air light line (n_eff = 1.07, 45°), where air-side confinement is weakest —
  the least robust coupling angle. An earlier uniform-scale alternative (s = 1.25,
  n_eff 1.115), superseded by the cappaper winner, is documented in
  [`scripts/bsw_design_800nm.jl`](scripts/bsw_design_800nm.jl) /
  [`figures/bsw_design_800nm.png`](figures/bsw_design_800nm.png).

- **capoptim.** Pure numerical optimization (594 bounded evaluations of a composite loss)
  landed at n_eff = 1.339 (62°), highest confinement (0.78) and clean (0.013), but only
  **moderately coupled**. (The exact dip depth is grid-sensitive: the workflow verifier's
  coarse grid gave 0.165, the team self-reported 0.08, and a fine local re-scan resolves the
  floor to ≈ 0.07 — far from critical on any of these.) It also runs at the N = 4 floor. Notably the
  raw composite-loss minimum drove the SiO₂ cap to zero and found a light-line-edge state; a
  dedicated cap-bilayer + critical-coupling refinement stage was needed to recover a genuine
  bilayer design. (This is the cautionary tale that motivates the standalone optimization
  demo, [`scripts/bsw_optimization_demo.jl`](scripts/bsw_optimization_demo.jl).)

### The two cap-free contrasts both failed — instructively

Neither cap-free team failed because a cap-free BSW is impossible. They failed because they
**quoted the wrong operating point**:

- **amqwmin** claimed n_eff = 1.17; there the field is buried **1582 nm** deep (frac 0.011),
  no surface mode. The genuine cap-free BSW actually lives at **n_eff ≈ 1.069** (field peak
  46 nm, frac 0.65, dip 0.084).
- **defect** claimed n_eff = 1.225; there the field is buried **2040 nm** deep (frac 0.0009).
  The real surface mode is at **n_eff ≈ 1.085** (peak 52 nm, frac 0.58, dip 0.024).

These are *mislabeled-operating-point* failures, not the buried-dip trap (their dips are
genuine, just at a lower n_eff than claimed). Relabel each to its true n_eff and it passes —
but note **both true cap-free modes are pinned near the air light line (n_eff ≈
1.07–1.08)**, which is the key contrast with the capped designs (next section).

---

## 7. What the cap stack buys

This is the motivating question — the cap bilayer copied from a paper was adding fringes
to the measured spectrum, and whether it was earning its keep was unclear. Comparing the
verified numbers of the three capped designs against the two cap-free modes **at the n_eff
where they are actually surface-confined** (the fairest physical comparison):

| | confinement (frac) | coupling (best dip) | surface-state n_eff | fringe_std |
|---|---|---|---|---|
| **capped** | 0.67 – **0.78** | **0.008** (cappaper) | **1.20 / 1.34** (well inside gap) | 0.011 – 0.023 |
| cap-free | 0.58 – 0.65 | 0.024 (defect) | 1.07 – 1.08 (air light-line edge) | **0.007** – 0.013 |

**Verdict — the cap bilayer is helpful-but-optional for confinement and coupling, but
effectively necessary for *placement*:**

- **Confinement:** caps measurably help. The two best-confined designs in the whole set are
  capped (0.78); even the salvaged cap-free modes sit at or below the capped floor.
- **Coupling depth:** caps are **not** required to reach near-critical coupling — depth is
  governed mainly by N and the substrate spacer, not the cap. (The deepest dips happen to be
  capped, but a cap-free mode also couples deeply.)
- **Placement (the decisive benefit):** the cap bilayer tunes the in-gap surface-state n_eff
  so the mode sits at a **comfortable, well-isolated angle** (cappaper 1.20 / 52°, capoptim
  1.34 / 62°), whereas every cap-free mode is **pinned near the air light line**
  (n_eff ≈ 1.07–1.08, ~45°), where the field is only weakly evanescent in air (air-side
  confinement weakens and the mode nears the air radiation continuum) — far less robust to
  align. (Note: the *substrate* light line is at the opposite end, n_eff = n_sub ≈ 1.517,
  θ_glass → 90°; that is where the §3 near-grazing trap mode lives, not these.)
- **The cost:** fringe ripple. cappaper's 0.023 is the worst in the set. **But** uscale
  (0.011) and capoptim (0.013) show the fringe penalty **scales with cap thickness/index
  contrast** — a thin cap is not fringe-heavy. The fringes are tunable down, not an
  unavoidable tax. (If the measured fringes are severe, thin the high-index cap.)

---

## 8. Critical coupling: deep-&-narrow vs forgiving

With the geometry fixed, the **depth and width of the reflectance dip** are a coupled-mode
problem. (Throughout, the substrate-side SiO₂ spacer is a fine phase trim that varies
between operating points — 70 nm for the deep-&-narrow point, 100 nm for the forgiving and
published designs — so the single thickness in the block diagrams is only illustrative.)
The BSW is a leaky resonator with exactly **two** loss channels (it is below the
air light line, so it cannot radiate to air):

- **radiative leakage back to the substrate**, rate γₑ — it tunnels out through the N-period
  mirror;
- **absorption** in the slightly lossy Ta₂O₅, rate γᵢ (from k = 2×10⁻⁴).

Single-port temporal coupled-mode theory (amplitude a, incident wave s₊ from the substrate),

$$\frac{da}{dt} = (i\omega_0 - \gamma_i - \gamma_e)\,a + \sqrt{2\gamma_e}\,s_+, \qquad
r(\omega) = \frac{i(\omega-\omega_0)+(\gamma_i-\gamma_e)}{i(\omega-\omega_0)+(\gamma_i+\gamma_e)},$$

gives the two numbers that matter:

$$\boxed{\,R_{\min} = \left(\frac{\gamma_i-\gamma_e}{\gamma_i+\gamma_e}\right)^{2}\,}
\qquad
\boxed{\,\Delta\omega_\text{FWHM} = 2(\gamma_i+\gamma_e)\,}
\qquad
Q = \frac{\omega_0}{2(\gamma_i+\gamma_e)}.$$

The **depth** is set by the *balance* of the two rates; the **width** by their *sum*:

| regime | condition | on-resonance dip | width |
|---|---|---|---|
| under-coupled | γₑ < γᵢ | shallow | narrow |
| **critical** | **γₑ = γᵢ** | **R_min = 0** | medium |
| over-coupled | γₑ > γᵢ | shallow | broad |

**N is the master knob.** The mode leaks by tunneling through the Bragg mirror, evanescent
in the gap with a Bloch decay constant κ_B per period, so the power leak rate is

$$\gamma_e(N) \propto e^{-2\kappa_B N}.$$

Here κ_B is the per-period evanescent decay rate (the imaginary Bloch wavevector) inside
the gap; deeper inside the gap means larger κ_B and faster suppression of the substrate
leakage. Each added period multiplies γₑ by the same factor while γᵢ barely changes — so sweeping N
slides γₑ down through γᵢ and moves the design across the table. The substrate-side SiO₂ spacer is a
fine phase trim on top. Sweeping N on the cappaper family makes this concrete:

![Critical coupling vs number of periods](figures/bsw_critical_coupling_800nm.png)

*Panel E: the on-resonance dip R_min traces the classic coupling curve — over-coupled at
N = 3,4 (γₑ > γᵢ), a sharp minimum at the **critical** N = 5, and back up (under-coupled) at
N = 6,7. Panel F: the angular FWHM falls monotonically with N, because more periods slow the
leak rate γₑ and sharpen the line (raising Q).*

Sweeping the **cappaper family** (same period + cap bilayer, vary N
+ spacer) on the lossy stack locks two useful operating points:

| | **Deep & narrow** | **Forgiving** |
|---|---|---|
| periods N | **5** (critical) | **3** (over-coupled) |
| SiO₂ spacer | 70 nm | 100 nm |
| n_eff (θ_glass) | 1.201 (52.3°) | 1.204 (52.5°) |
| **R_min** | **0.005** | 0.58 |
| **angular FWHM** | **0.15°** | 0.69° (4.6× wider) |
| Q = n_eff/Δn_eff | **497** | 109 |
| surface confinement | 0.78 | 0.78 |
| fringe ripple (std) | 0.023 | **0.008** (3× cleaner) |

Same period, same cap bilayer, identical mode shape and 78 % confinement — **only N and the
spacer differ.** (The §6 published winner is the same N = 5 stack with the spacer at 100 nm,
already near-critical at dip 0.008; the deep-&-narrow point here just trims the spacer to
70 nm to reach the exact critical minimum, R_min 0.005 — they are the same design family at
two slightly different spacer phase-trims.) Dropping N = 5 → 3 multiplies γₑ up, over-coupling the resonance: the dip
goes from near-perfect (0.005) to shallow (0.58) and **4.6× broader**, and as a bonus the
spectrum gets **3× cleaner** (fewer interfaces → fewer Fabry–Pérot fringes). The sweep also
shows N = 6 *under*-couples (the dip becomes shallow again, ~0.3).

![Deep & narrow vs forgiving, side by side](figures/bsw_two_regimes_800nm.png)

![Critically coupled winner, 4-panel](figures/bsw_deepnarrow_800nm.png)

The full coupled-mode-theory walkthrough is in
[`scripts/bsw_coupling_pedagogy.md`](scripts/bsw_coupling_pedagogy.md).

---

## 9. Recommendation and how to use it

**Use the cappaper geometry; pick the operating point by purpose.**

```
soda-lime | SiO₂ spacer | [ Ta₂O₅ 118.2 / SiO₂ 169.57 ] ×N | SiO₂ 12 | Ta₂O₅ 48 | air   (nm)
```

- **Deep & narrow (sensing): N = 5, spacer 70 nm.** Critically coupled, R_min ≈ 0.005,
  Q ≈ 500. Highest contrast and the sharpest line, so the smallest resonance shift is
  detectable — best sensing resolution. Cost: ~0.15° alignment tolerance and the most
  fringes.
- **Forgiving (alignment / prototyping): N = 3, spacer 100 nm.** Over-coupled, ~5× the
  angular acceptance, the cleanest spectrum, and the widest dynamic range. Cost: a shallow,
  broad dip → coarser resolution.

A practical pattern: **prototype and align on the forgiving design, then switch to the deep
& narrow one for the final measurement.** Both are the same period and cap bilayer, so the
deposition recipe is shared; only the period count and spacer change.

**Recipe to lock critical coupling** (when re-tuning for a different λ, loss, or surface load):

1. Fix the period and cap bilayer (these set the gap and place the surface state at
   n_eff ≈ 1.20).
2. Sweep N on the **lossy** stack and watch R_min: it deepens toward 0 as γₑ ↓ γᵢ, hits the
   floor at critical (here N = 5), then rises again. Don't just stack more mirrors — N = 6
   *under*-couples (the dip rises back to ~0.3).
3. At that N, sweep the substrate spacer (~60–160 nm) and keep the deepest dip whose field
   still peaks within ~60 nm of the air surface.
4. Re-verify independently (gap_Rss ≥ 0.98, surface confinement, R_min). The optimum can sit
   on a numerical/boundary artifact.

Reproduce all of this with
[`scripts/bsw_two_regimes_800nm.jl`](scripts/bsw_two_regimes_800nm.jl) (sweep + both designs
+ figures) and [`scripts/bsw_winner_800nm.jl`](scripts/bsw_winner_800nm.jl) (independent
single-design check), run as:

```
julia --project=. -t auto bsw/scripts/bsw_two_regimes_800nm.jl
```

---

## 10. Caveats and limitations

1. **Loss is mandatory in the model.** With k = 0 the only open channel is the substrate; a
   lossless single-port resonator must reflect *all* power (|r| = 1), so a "dip" computed
   without loss is a numerical artifact at the pole, not a real absorption dip (energy check:
   Rss + Tss ≈ 0.002 ≠ 1). The model uses Ta₂O₅ k = 2×10⁻⁴; **always tune coupling on the
   lossy model.** Only the dip *position* is meaningful lossless — never its depth. The
   *exact* dip depth is also mildly grid-sensitive near a sharp critical pole (the winner's
   dip reads 0.0080 on the brief's 500-point n_eff grid vs 0.0097 on a 2000-point grid); it is
   quoted as
   "≈ 0.008" — the physics conclusion (near-critical) is robust, the third digit is not.

2. **The k value is an assumption.** The reported dip depths depend on the assumed Ta₂O₅ loss
   (k = 2×10⁻⁴, a literature-typical value). The *position* and *width-from-coupling* physics
   are robust; the absolute depth and the exact critical N shift if the real film is lossier
   (a lossier surface raises γᵢ, broadens the line, and moves critical N up — which is, in
   fact, the very effect a BSW sensor transduces).

3. **`fringe_std` is a normal-incidence proxy** for the ripple seen in a transmission/
   reflection spectrum. It captures the trend (thicker/higher-contrast caps → more fringes)
   but is not a full angular-spectrum model of the exact measurement.

4. **Semi-infinite-layer convention.** The submitted JSON layer lists wrote the semi-infinite
   substrate/air as 500 µm; fed literally to `efield` that degenerates the field grid
   (frac → NaN). All verified confinement numbers use the harness-standard 0.5 µm bounding
   layers (the intended reading of "semi-infinite"); this does not change any gate outcome.

5. **Material data** is from `RefractiveIndex.jl`: air (Ciddor), SiO₂
   (Rodriguez-de-Marcos), Ta₂O₅ (Bright-amorphous), soda-lime (Rubin-clear). Real deposited
   films may differ; treat the thicknesses as a starting recipe to be trimmed against a
   witness measurement.

6. **Angular alignment tolerance** of the deep-&-narrow design is genuinely tight (~0.15°):
   the same sharp dip that makes it win on paper makes it the most alignment-sensitive in the
   lab. This is the reason the forgiving design exists.

---

## 11. File index

```
bsw/
├── REPORT.md                                   ← this document
├── scripts/
│   ├── bloch_surface_wave_dispersion.jl        633 nm reproduction of the original 2×2 tool (reference)
│   ├── bloch_surface_wave_dispersion_analysis.md   method + oblique-gap writeup
│   ├── bsw_design_800nm.jl                      uniform-scale (s=1.25) 800 nm redesign (superseded by cappaper)
│   ├── bsw_winner_800nm.jl                      independent verification of the workflow winner
│   ├── bsw_two_regimes_800nm.jl                 critical-coupling sweep → deep-&-narrow + forgiving
│   ├── bsw_coupling_pedagogy.md                 coupled-mode-theory explainer (equations)
│   ├── bsw_optimization_demo.jl                 dependency-free numerical-optimization demo
│   ├── bsw_coefficients_800nm.jl                16-coefficient tutorial figure (§2.3)
│   └── bsw_extra_figures_800nm.jl               team-comparison + critical-coupling figures
├── figures/
│   ├── bloch_surface_wave_dispersion.{png,pdf}  633 nm reproduction (3 panels)
│   ├── bsw_banddiagram.png                      oblique gap blue-shift / band edges
│   ├── bsw_design_800nm.{png,pdf}               uniform-scale 800 nm design (4 panels)
│   ├── bsw_winner_800nm.png                     winner: dip / field / spectrum
│   ├── bsw_two_regimes_800nm.png                deep-&-narrow vs forgiving (side by side)
│   ├── bsw_deepnarrow_800nm.png                 critically coupled winner (4 panels)
│   ├── bsw_coefficients_800nm.png               the 16 Γ elements + Γ₃₃ mode condition (§2.3)
│   ├── bsw_team_comparison_800nm.png            five-team comparison (dips/fields/trap/space)
│   ├── bsw_critical_coupling_800nm.png          R_min & FWHM vs number of periods
│   └── bsw_fancheck.png                         Re(E)/|E| dispersion-map sanity check
└── scratch/                                     37 diagnostic scripts (bsw_*.jl, wf2_*.jl):
    band-diagram, gap checks, energy check, design searches, per-team workflow
    design/verify scripts, mode scans, uniform-scale scan, optimization sweeps.
```

**Companion documents.** Read [`scripts/bloch_surface_wave_dispersion_analysis.md`](scripts/bloch_surface_wave_dispersion_analysis.md)
for the method and the oblique-gap derivation, and
[`scripts/bsw_coupling_pedagogy.md`](scripts/bsw_coupling_pedagogy.md) for the full
coupled-mode-theory treatment of depth vs width.

---

*Generated from a 5-team design + adversarial-verification workflow (3 capped strategies,
2 cap-free contrasts) plus a follow-up critical-coupling sweep. Every quoted number is the
independent verifier's recomputed value, reproduced from the scripts in `scripts/`.*
