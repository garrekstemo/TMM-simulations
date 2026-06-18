# Demonstration: numerical optimization of a Bloch-surface-wave structure for 800 nm.
#
# The point of this file is to show the WORKFLOW of optimizing a layered device, not
# to be the final design. The five ingredients (see the analysis notes for physics):
#
#   1. Parametrize  - pick a few design variables; fix the rest from physics.
#   2. Forward model - TransferMatrix.jl maps variables -> observables (R, field).
#   3. Objective     - ONE scalar that encodes every goal: the thing you want
#                      (deep reflectance dip) PLUS the constraints as penalties
#                      (gap confinement, surface confinement) PLUS secondary costs
#                      (spectral fringes). Designing this function is 90% of the work.
#   4. Optimizer     - the landscape is non-smooth and multi-modal, so we use a
#                      derivative-free method from several starts (multistart).
#   5. Re-verify     - independently recompute the optimum; it can sit on a penalty
#                      edge or a numerical artifact.
#
# CRITICAL LESSON: you get exactly what you optimize for. If the objective is "deepest
# reflectance dip", the optimizer drives toward a bulk/grazing resonance near the
# substrate light line (field buried inside, not a surface wave). We prevent that two
# ways: search n_eff only in a restricted window, AND penalize poor surface confinement.

using RefractiveIndex
using TransferMatrix

nm = 1e-3
n_air = RefractiveMaterial("other", "air", "Ciddor")
n_sio2 = RefractiveMaterial("main", "SiO2", "Rodriguez-de_Marcos")
n_ta2o5r = RefractiveMaterial("main", "Ta2O5", "Bright-amorphous")
n_glass = RefractiveMaterial("glass", "soda-lime", "Rubin-clear")[1]
n_ta2o5 = let f = n_ta2o5r; x -> real(f(x)) + 2e-4im; end   # realistic 800 nm loss

lam = 0.800
nH = real(n_ta2o5r(lam)); nL = real(n_sio2(lam)); ns = real(n_glass(lam))

# ---- (1) Parametrize -------------------------------------------------------------
# Free variables p = [a, capL, capH] (nm): substrate-side SiO2 spacer, and the two
# air-side cap thicknesses (SiO2 then Ta2O5). The periodic mirror is fixed by the
# angle-matched quarter-wave for a target n_eff (this pins the gap at 800 nm), N = 5.
qw(n, neff) = 800 / (4 * n * sqrt(1 - (neff / n)^2))
target_neff = 1.18
tH = qw(nH, target_neff)
tL = qw(nL, target_neff)
nper = 5

build(p) = [Layer(n_glass, 0.5), Layer(n_sio2, p[1]*nm),
    repeat([Layer(n_ta2o5, tH*nm), Layer(n_sio2, tL*nm)], nper)...,
    Layer(n_sio2, p[2]*nm), Layer(n_ta2o5, p[3]*nm), Layer(n_air, 0.5)]

# ---- (2) Forward-model observables ----------------------------------------------
function dip(layers; lo=1.08, hi=1.30, npts=140)             # restricted window!
    ne_best = 0.0; R_best = 2.0
    for ne in range(lo, min(hi, 0.997*ns), length=npts)
        R = transfer(lam, layers; θ=asin(ne/ns)).Rss
        R < R_best && (R_best = R; ne_best = ne)
    end
    (neff = ne_best, Rss = R_best)
end

function confine(layers, neff)
    fld = efield(lam, layers; θ=asin(neff/ns), dz=0.002)
    I = abs2.(fld.s[2, :]); I ./= maximum(I)
    zsurf = fld.boundaries[end]; znm = (zsurf .- fld.z) .* 1e3
    (peak_z = znm[argmax(I)], frac = sum(I[(znm .> -150) .& (znm .< 350)]) / sum(I))
end

function gap_Rss(neff)
    mir = [Layer(n_glass, 0.5),
        repeat([Layer(n_ta2o5, tH*nm), Layer(n_sio2, tL*nm)], 30)..., Layer(n_air, 0.5)]
    transfer(lam, mir; θ=asin(neff/ns)).Rss
end

function fringe_std(layers)
    ls = collect(720.0:2.0:880.0)
    T = [transfer(l*nm, layers; θ=0.0).Tss for l in ls]
    w = 8; nT = length(T); sm = similar(T)
    for i in 1:nT
        a = max(1, i-w); b = min(nT, i+w); sm[i] = sum(@view T[a:b]) / (b-a+1)
    end
    sqrt(sum((T .- sm).^2) / nT)
end

# ---- (3) Objective ---------------------------------------------------------------
# Minimize: reflectance dip + fringe ripple + penalties for violating the gates.
lb = [40.0, 0.0, 0.0]
ub = [400.0, 120.0, 120.0]

function loss(p)
    pc = clamp.(p, lb, ub)
    box = 100.0 * sum(abs2, p .- pc)                  # soft box constraint
    layers = build(pc)
    d = dip(layers)
    c = confine(layers, d.neff)
    g = gap_Rss(d.neff)
    pen = (g < 0.98       ? 20.0 * (0.98 - g)              : 0.0) +
          (c.frac < 0.6   ? 5.0  * (0.6 - c.frac)          : 0.0) +   # demand confinement
          (abs(c.peak_z) > 50 ? 0.02 * (abs(c.peak_z) - 50) : 0.0)
    return d.Rss + 0.5 * fringe_std(layers) + pen + box
end

# ---- (4) Optimizer: a minimal derivative-free pattern (compass) search ----------
# Try +/- step along each coordinate; step to any improvement, else shrink the step.
# Robust for a few non-smooth variables. In production swap in Optim.jl's NelderMead()
# or a global method (ParticleSwarm / BBO) - the surrounding workflow is identical.
function pattern_search(f, x0, lb, ub; step0=64.0, shrink=0.5, tol=0.5)
    x = clamp.(x0, lb, ub); fx = f(x); step = step0
    while step > tol
        improved = false
        for k in eachindex(x), s in (step, -step)
            cand = clamp.(setindex!(copy(x), x[k] + s, k), lb, ub)
            fc = f(cand)
            fc < fx && (x = cand; fx = fc; improved = true)
        end
        improved || (step *= shrink)
    end
    (x = x, f = fx)
end

starts = [[120.0, 22.0, 17.0], [200.0, 8.0, 6.0], [300.0, 45.0, 30.0],
          [80.0, 60.0, 10.0], [160.0, 0.0, 40.0]]
best_x = starts[1]; best_f = Inf
for p0 in starts
    r = pattern_search(loss, p0, lb, ub)
    println("  start $(round.(p0, digits=1)) -> loss $(round(r.f, digits=4)) at $(round.(r.x, digits=1))")
    r.f < best_f && (global best_f = r.f; global best_x = r.x)
end

# ---- (5) Re-verify the optimum independently -------------------------------------
p = best_x
layers = build(p)
d = dip(layers; npts = 600)
c = confine(layers, d.neff)
println("\n=== Optimized 800 nm BSW (angle-matched QW period, N=$(nper)) ===")
println("periodic : Ta2O5 $(round(tH, digits=1)) nm / SiO2 $(round(tL, digits=1)) nm")
println("spacer a : $(round(p[1], digits=1)) nm")
println("caps     : SiO2 $(round(p[2], digits=1)) nm / Ta2O5 $(round(p[3], digits=1)) nm")
println("mode     : n_eff = $(round(d.neff, digits=4))  (theta_glass = $(round(rad2deg(asin(d.neff/ns)), digits=1)) deg)")
println("gap Rss  : $(round(gap_Rss(d.neff), digits=4))   (>=0.98 -> gap-confined)")
println("surface  : peak z = $(round(c.peak_z, digits=1)) nm, outer-energy frac = $(round(c.frac, digits=3))")
println("dip      : Rss_min = $(round(d.Rss, digits=4))   fringe_std = $(round(fringe_std(layers), digits=5))")

# ---- With a library instead of the hand-rolled search (if instantiated) ----------
# using Optimization, OptimizationOptimJL
# prob = OptimizationProblem(OptimizationFunction((u, _) -> loss(u)), best_x; lb=lb, ub=ub)
# sol  = solve(prob, ParticleSwarm(lower=lb, upper=ub, n_particles=40); maxiters=60)
# best_x = sol.u
