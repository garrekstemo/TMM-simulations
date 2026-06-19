# Coupling a Bloch surface wave: deep-&-narrow vs forgiving

This note explains *why* the same 800 nm BSW can be tuned into either a razor-sharp,
high-sensitivity resonance or a broad, alignment-tolerant one — and that the single knob
that distinguishes them is **how strongly the mode leaks to the substrate**, set by the
number of mirror periods $N$. Companion script:
[`bsw_two_regimes_800nm.jl`](bsw_two_regimes_800nm.jl).

Figures (in the repo): [`bsw_two_regimes_800nm.png`](../figures/bsw_two_regimes_800nm.png),
[`bsw_deepnarrow_800nm.png`](../figures/bsw_deepnarrow_800nm.png).

---

## 1. The BSW is a leaky resonator with two loss channels

The structure is `substrate | SiO₂ spacer | [Ta₂O₅/SiO₂]×N | cap bilayer | air`. The
surface wave lives at the air interface (its field peaks there, ~78 % of the modal
energy in the outer layers — the cap bilayer plus the outermost period, the metric for
how surface-localized the mode is). It is excited from the substrate through the Bragg
mirror. Once
excited, the stored energy leaves by exactly two routes:

- **radiative leakage back to the substrate**, at rate $\gamma_e$ — it tunnels back
  out through the $N$-period mirror;
- **absorption** in the slightly lossy Ta₂O₅, at rate $\gamma_i$ — here from the
  extinction coefficient (imaginary part of the refractive index)
  $k_{\mathrm{Ta_2O_5}}=2\times10^{-4}$.

There is **no** third channel: the mode is below the air light line, so it cannot
radiate into the air. That single fact is what makes the reflectance dip a clean
single-port resonance problem.

---

## 2. Single-port coupled-mode theory

Let $a$ be the modal amplitude, $\omega_0$ the resonance, $s_+$ the incident wave from
the substrate. Temporal coupled-mode theory gives

$$\frac{da}{dt} = \big(i\omega_0 - \gamma_i - \gamma_e\big)\,a + \sqrt{2\gamma_e}\,s_+,
\qquad s_- = -s_+ + \sqrt{2\gamma_e}\,a .$$

In steady state the **reflection coefficient** is

$$r(\omega) = \frac{s_-}{s_+}
= \frac{i(\omega-\omega_0) + (\gamma_i-\gamma_e)}{i(\omega-\omega_0) + (\gamma_i+\gamma_e)} .$$

Two numbers fall out of this and are all that is needed:

$$\boxed{\;R_{\min} = \left(\frac{\gamma_i-\gamma_e}{\gamma_i+\gamma_e}\right)^{2}\;}
\qquad
\boxed{\;\Delta\omega_{\text{FWHM}} = 2(\gamma_i+\gamma_e)\;}
\qquad
Q = \frac{\omega_0}{2(\gamma_i+\gamma_e)} .$$

So the **depth** is governed by the *balance* of the two rates and the **width** by
their *sum*:

| regime | condition | on-resonance dip | width |
|---|---|---|---|
| under-coupled | $\gamma_e<\gamma_i$ | shallow ($R_{\min}>0$) | narrow |
| **critical** | $\gamma_e=\gamma_i$ | **$R_{\min}=0$** (perfect) | medium |
| over-coupled | $\gamma_e>\gamma_i$ | shallow ($R_{\min}>0$) | broad |

(The coupling **angle** is scanned at fixed wavelength, so the resonance is really in the
in-plane wavevector $\beta=n_\text{eff}k_0$, with $n_\text{eff}=\beta/k_0=n_\text{glass}\sin\theta_\text{glass}$
the in-plane effective index; replace $\omega-\omega_0$ by
$v_g(\beta-\beta_0)$ and the algebra is identical. That is why the width is quoted as an
**angular** FWHM $\Delta\theta$ and a momentum quality factor
$Q=n_\text{eff}/\Delta n_\text{eff}$.)

---

## 3. The number of periods is the master knob

The mode leaks to the substrate by tunneling through the Bragg mirror, which is
*evanescent* inside the gap with a Bloch decay constant $\kappa_B$ per period. The
amplitude that survives $N$ periods falls as $e^{-\kappa_B N}$, so the **power leak
rate** is

$$\gamma_e(N) \;\propto\; e^{-2\kappa_B N}.$$

Each added period multiplies $\gamma_e$ by the same factor $e^{-2\kappa_B}$. Meanwhile
$\gamma_i$ (absorption) barely changes with $N$. So sweeping $N$ slides $\gamma_e$ down
through $\gamma_i$ and moves the design across the table above. The substrate-side SiO₂ spacer
is a **fine phase trim** on top — it nudges the field overlap with the leaky channel
without changing the period count.

$\gamma_i$ itself is the standard perturbative loss rate — the material absorption
weighted by how much of the mode sits in each lossy layer,

$$\gamma_i \;\approx\; \omega\,\sum_j \frac{n_j k_j}{n_g}\,f_j ,$$

with $f_j$ the fraction of modal energy in lossy layer $j$ and $n_g$ a group index.
Because the field is well confined to the (low-loss) outer dielectric, $\gamma_i$ is
small here — which is exactly why the critically coupled line is so **narrow**
($Q\approx500$). A lossier surface (a metal film, or a bound analyte layer) raises
$\gamma_i$, broadens the line, and shifts the critical $N$ — which is the very effect a
BSW *sensor* transduces.

> **Why a tiny bit of loss is mandatory in the model.** With $k=0$ the only open channel
> is the substrate; a lossless single-port resonator must reflect *all* the power
> ($|r|=1$), so the computed "dip" is a numerical artifact at the pole, not a
> real absorption dip. Always tune coupling on the **lossy** model.

---

## 4. The two designs (computed, same period + cap bilayer)

Both share `[Ta₂O₅ 118.2 / SiO₂ 169.57]` periods and the `SiO₂ 12 / Ta₂O₅ 48 nm` cap
bilayer; only $N$ and the spacer differ. A representative computed example gives:

| | **Deep & narrow** | **Forgiving** |
|---|---|---|
| periods $N$ | **5** (critical) | **3** (over-coupled) |
| SiO₂ spacer | 70 nm | 100 nm |
| $n_\text{eff}$ ($\theta_\text{glass}$) | 1.201 (52.3°) | 1.204 (52.5°) |
| $R_{\min}$ | **0.005** | 0.58 |
| angular FWHM $\Delta\theta$ | **0.15°** | 0.69° |
| $Q=n_\text{eff}/\Delta n_\text{eff}$ | **497** | 109 |
| surface confinement | 0.78 | 0.78 |
| fringe ripple (std) | 0.023 | **0.008** |

Read across and the physics of §2–3 is right there: dropping from $N=5$ to $N=3$
multiplies $\gamma_e$ up, which **over-couples** the resonance — the dip goes from
near-perfect (0.005) to shallow (0.58) and **4.6× broader** (0.15° → 0.69°), while the
mode shape and confinement are unchanged. As a bonus, fewer layers means a **cleaner
spectrum** — the fringe ripple (the standard deviation of the off-resonance reflectance
baseline, a measure of normal-incidence Fabry–Pérot interference) drops 3×, because
those fringes grow with the number of interfaces.

---

## 5. Which one to use

There is no universally "better" design — it is a three-way trade between **resolution**,
**robustness**, and **spectral cleanliness**:

- **Deep & narrow (critical, $N=5$).** Highest contrast and highest $Q$, so the smallest
  resonance shift is detectable — best **sensing resolution**. With $S$ the resonance
  shift per unit surface-index change (e.g. $\partial\theta/\partial n$), the smallest
  detectable shift scales roughly as $\text{FWHM}/(\text{depth}\times S)$, which this
  design minimizes. Cost: alignment tolerance is only ~0.15°, and it carries the most
  fringes.
- **Forgiving (over-coupled, $N=3$).** ~5× the angular acceptance, so it is far easier to
  find and track in the lab and tolerates large index swings (wider dynamic range), and
  its spectrum is the cleanest. Cost: a shallow, broad dip → coarser resolution.

A practical pattern: prototype and align on the **forgiving** design, then switch to the
**deep & narrow** one for the final measurement.

---

## 6. Recipe to lock critical coupling

1. Fix the mirror period and the cap bilayer; together they open the photonic gap and
   pin the surface-state effective index at $n_\text{eff}\approx1.20$ — the prerequisite
   the coupling tuning holds fixed. (Gap placement and the oblique blue-shift are covered
   in [`bloch_surface_wave_dispersion_analysis.md`](bloch_surface_wave_dispersion_analysis.md);
   the adopted period and cap bilayer are in [`../REPORT.md`](../REPORT.md).)
2. Sweep $N$ on the **lossy** stack and watch $R_{\min}$: it deepens toward 0 as
   $\gamma_e\!\downarrow\!\gamma_i$, hits the floor at critical, then rises again as the stack
   under-couples. Here that floor is $N=5$.
3. At that $N$, sweep the substrate spacer (~60–160 nm) and keep the point with the
   deepest dip whose field still peaks within ~60 nm of the air surface.
4. Sanity-check the chosen $N$ against independent criteria — mirror-gap reflectance
   $R\!\ge\!0.98$, surface confinement of the field, and $R_{\min}$ — because a
   numerically deepest dip can land on a pole or boundary artifact rather than a true
   critical-coupling point.

For a *forgiving* line, just drop $N$ by one or two and accept the shallower, broader dip.
