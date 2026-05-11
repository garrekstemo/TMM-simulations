# Bloch Surface Wave (BSW) on a Ta2O5 / SiO2 truncated DBR, BSW resonance ~800 nm.
#
# Geometry (Kretschmann, incident → cover):
#   SiO2 prism (semi-∞)
#     [ Ta2O5 (QW) | SiO2 (QW) ] × N      quarter-wave stack at design λ
#     Ta2O5 truncation layer (tuned)
#     SiO2 cap (tuned)
#   air (semi-∞)
#
# Key design point: the BSW lives inside the photonic bandgap. For TE
# polarization on a *normally-designed* QW stack, the bandgap shifts to
# shorter wavelengths as the in-plane wavevector k∥ grows. So if we want a
# BSW resonance at λ_0 ≈ 800 nm at oblique angle, the QW design wavelength
# λ_d must be *longer* than 800 nm. We tune λ_d so the BSW lands on λ_0.

using RefractiveIndex
using TransferMatrix
using CairoMakie
CairoMakie.activate!()

# ---- Materials ------------------------------------------------------------
n_sio2  = RefractiveMaterial("main", "SiO2",  "Rodriguez-de_Marcos")
n_ta2o5 = RefractiveMaterial("main", "Ta2O5", "Bright-amorphous")
n_air   = RefractiveMaterial("other", "air",  "Ciddor")

# ---- Targets --------------------------------------------------------------
λ_0       = 0.800              # μm, target BSW resonance wavelength
nperiods  = 12                 # DBR periods

# ---- Helpers --------------------------------------------------------------
prism = Layer(n_sio2, 0.5)
air   = Layer(n_air, 0.5)

function build_layers(λ_d, t_trunc, t_cap)
    t_H = λ_d / (4 * real(n_ta2o5(λ_d)))
    t_L = λ_d / (4 * real(n_sio2(λ_d)))
    return [prism,
            repeat([Layer(n_ta2o5, t_H), Layer(n_sio2, t_L)], nperiods)...,
            Layer(n_ta2o5, t_trunc),
            Layer(n_sio2, t_cap),
            air]
end

# Find the global Rss minimum in a (λ, k∥/k0) box. This is the BSW (if any).
function find_bsw(layers; λ_lo, λ_hi, k_lo=1.04, k_hi=1.44, nλ=70, nk=280)
    R_best = Inf
    λ_best, k_best = (λ_lo + λ_hi)/2, (k_lo + k_hi)/2
    for λ in range(λ_lo, λ_hi, length=nλ)
        np = real(n_sio2(λ))
        k_max = min(k_hi, np - 1e-3)
        ks_local = range(k_lo, k_max, length=nk)
        for k in ks_local
            R = transfer(λ, layers; θ=asin(k/np)).Rss
            if R < R_best
                R_best, λ_best, k_best = R, λ, k
            end
        end
    end
    return R_best, λ_best, k_best
end

# ---- Step 1: auto-tune λ_d so the BSW lands at λ_0 ------------------------
# Use a Newton-like fixed-point iteration. Each step rescales λ_d by the
# ratio λ_0 / λ_BSW found at the current design.
println("--- Auto-tuning DBR design wavelength so BSW @ λ_0 = $(λ_0*1e3) nm ---")
λ_d = 1.05 * λ_0                         # initial guess (slightly longer than λ_0)
t_trunc_seed_frac = 0.5                  # fraction of Ta2O5 QW for trial truncation
t_cap_seed_frac   = 0.3                  # fraction of SiO2 QW for trial cap

for iter in 1:5
    t_H = λ_d / (4 * real(n_ta2o5(λ_d)))
    t_L = λ_d / (4 * real(n_sio2(λ_d)))
    layers_trial = build_layers(λ_d, t_trunc_seed_frac * t_H, t_cap_seed_frac * t_L)
    R, λ_b, k_b = find_bsw(layers_trial; λ_lo=0.50, λ_hi=1.10, k_lo=1.04, k_hi=1.44)
    println("  iter $iter: λ_d=$(round(λ_d*1e3, digits=2)) nm → BSW λ=$(round(λ_b*1e3, digits=2)) nm, k/k₀=$(round(k_b, digits=4)), R=$(round(R, digits=4))")
    # Damped fixed-point update: scale toward λ_0 but only halfway each step,
    # to avoid oscillating between two grid-resolution settling points.
    ratio = λ_0 / λ_b
    global λ_d = λ_d * (1 + 0.5 * (ratio - 1))
end
println("Final λ_d = $(round(λ_d*1e3, digits=2)) nm")

t_H = λ_d / (4 * real(n_ta2o5(λ_d)))
t_L = λ_d / (4 * real(n_sio2(λ_d)))
println("t_Ta2O5 (QW) = $(round(t_H*1e3, digits=2)) nm")
println("t_SiO2  (QW) = $(round(t_L*1e3, digits=2)) nm")

# ---- Step 2: fine grid over (t_trunc, t_cap) ------------------------------
# Score: deep dip near λ_0 → small score. Penalize BSW position drift from λ_0.
function score(R, λ_b, λ_0)
    return R + 50.0 * (λ_b - λ_0)^2
end

println("\n--- Truncation grid search ---")
t_trunc_grid = range(0.0, 1.5, length=22) .* t_H
t_cap_grid   = range(0.0, 1.5, length=22) .* t_L

function grid_search(λ_d, t_trunc_grid, t_cap_grid, λ_0)
    best = (s=Inf, R=Inf, λ_b=λ_0, k_b=1.1, tt=first(t_trunc_grid), tc=first(t_cap_grid))
    for tt in t_trunc_grid, tc in t_cap_grid
        R, λ_b, k_b = find_bsw(build_layers(λ_d, tt, tc);
                               λ_lo=λ_0-0.06, λ_hi=λ_0+0.06,
                               nλ=20, nk=180)
        s = score(R, λ_b, λ_0)
        if s < best.s
            best = (s=s, R=R, λ_b=λ_b, k_b=k_b, tt=tt, tc=tc)
        end
    end
    return best
end
gs = grid_search(λ_d, t_trunc_grid, t_cap_grid, λ_0)
println("Best: t_Ta2O5_trunc = $(round(gs.tt*1e3, digits=2)) nm,  t_SiO2_cap = $(round(gs.tc*1e3, digits=2)) nm")
println("BSW:  λ = $(round(gs.λ_b*1e3, digits=2)) nm,  k/k₀ = $(round(gs.k_b, digits=4)),  R = $(round(gs.R, digits=4))")

# Optimized stack
t_trunc, t_cap = gs.tt, gs.tc
layers = build_layers(λ_d, t_trunc, t_cap)
λ_bsw, k_bsw, R_bsw = gs.λ_b, gs.k_b, gs.R
θ_bsw = asin(k_bsw / real(n_sio2(λ_bsw)))
println("\nθ_prism @ BSW = $(round(rad2deg(θ_bsw), digits=3))°,  total layers = $(length(layers))")

# ---- Step 3: full (k∥/k0, λ) sweep for the plot ---------------------------
λs = range(0.65, 0.95, length=280)
ks = range(1.02, 1.45, length=320)

Rss = Matrix{Float64}(undef, length(ks), length(λs))
Threads.@threads for i in eachindex(ks)
    for j in eachindex(λs)
        np = real(n_sio2(λs[j]))
        s = ks[i] / np
        Rss[i, j] = s < 1.0 ? transfer(λs[j], layers; θ=asin(s)).Rss : NaN
    end
end

# Trace the BSW branch starting from the design point. Stop walking when the
# minimum R within the search window exceeds `R_cut` — the BSW has left the
# bandgap (or the branch has died) and the tracker would otherwise wander
# onto an unrelated feature.
function trace_dispersion(Rss, ks, λs, j0, i0; window=12, R_cut=0.5)
    k_line = fill(NaN, length(λs))
    k_line[j0] = ks[i0]
    function step(j, i_prev)
        col = Rss[:, j]
        lo = max(1, i_prev - window); hi = min(length(ks), i_prev + window)
        best_R, best_i = Inf, i_prev
        for i in lo:hi
            if !isnan(col[i]) && col[i] < best_R
                best_R, best_i = col[i], i
            end
        end
        return best_i, best_R
    end
    # Walk right, stopping once the local minimum gets too shallow.
    i_prev = i0
    for j in (j0+1):length(λs)
        i_prev, R_here = step(j, i_prev)
        if R_here > R_cut; break; end
        k_line[j] = ks[i_prev]
    end
    # Walk left
    i_prev = i0
    for j in (j0-1):-1:1
        i_prev, R_here = step(j, i_prev)
        if R_here > R_cut; break; end
        k_line[j] = ks[i_prev]
    end
    return k_line
end

j0 = argmin(abs.(λs .- λ_bsw))
i0 = argmin(abs.(ks .- k_bsw))
bsw_k_line = trace_dispersion(Rss, ks, λs, j0, i0; window=14, R_cut=0.5)

# ---- Step 4: E-field at the BSW resonance ---------------------------------
field = efield(λ_bsw, layers; θ=θ_bsw, dz=0.0005)
Ey = field.s[2, :]
I_field = abs2.(Ey)
ns = [real(layer.dispersion(λ_bsw)) for layer in layers]
bounds_z = [-layers[1].thickness, field.boundaries..., field.boundaries[end] + layers[end].thickness]
pushfirst!(ns, ns[1])

# Diagnostic column at λ_bsw
np_b = real(n_sio2(λ_bsw))
ks_col = collect(range(1.04, min(1.44, np_b - 1e-3), length=1200))
R_col = [transfer(λ_bsw, layers; θ=asin(k/np_b)).Rss for k in ks_col]

# ---- Figure ---------------------------------------------------------------
fig = Figure(size=(960, 1050))

ax0 = Axis(fig[1, 1:2],
    xlabel = "k∥ / k₀",
    ylabel = "Rss",
    title  = "Rss vs k∥/k₀ at λ_BSW = $(round(λ_bsw*1e3, digits=1)) nm — optimized design",
    yticks = LinearTicks(6),
    titlesize = 13,
)
lines!(ax0, ks_col, R_col, color=:royalblue, linewidth=1.4)
scatter!(ax0, [k_bsw], [R_bsw], color=:red, markersize=11, marker=:xcross,
         label="BSW:  R = $(round(R_bsw, digits=4)),  k/k₀ = $(round(k_bsw, digits=4))")
axislegend(ax0, position=:rt)

ax1 = Axis(fig[2, 1:2],
    xlabel = "Wavelength (nm)",
    ylabel = "k∥ / k₀",
    title  = "Rss(λ, k∥/k₀)   |   λ_d = $(round(λ_d*1e3, digits=0)) nm,  Ta₂O₅/SiO₂ ×$(nperiods)  +  Ta₂O₅ $(round(t_trunc*1e3, digits=1)) nm + SiO₂ $(round(t_cap*1e3, digits=1)) nm",
    xticks = LinearTicks(6),
    yticks = LinearTicks(6),
    titlesize = 12,
)
hm = heatmap!(ax1, λs .* 1e3, collect(ks), Rss',
              colormap=:inferno, colorrange=(0, 1))
Colorbar(fig[2, 3], hm, label="Rss")
hlines!(ax1, [1.0], color=:cyan, linestyle=:dash, linewidth=1.5, label="air light line")
hlines!(ax1, [real(n_sio2(λ_0))], color=:white, linestyle=:dot, linewidth=1.5, label="n_SiO₂(λ₀)")
lines!(ax1, λs .* 1e3, bsw_k_line, color=(:lime, 0.85), linewidth=1.8, label="BSW dispersion")
scatter!(ax1, [λ_bsw * 1e3], [k_bsw], color=:red, markersize=14, marker=:xcross, label="BSW @ λ_0")
axislegend(ax1, position=:rb, framevisible=true, backgroundcolor=(:black, 0.45),
           labelcolor=:white, padding=(6, 6, 4, 4))

ax2 = Axis(fig[3, 1:2],
    xlabel = "z (μm)",
    ylabel = "|E_y|²  (a.u.)",
    title  = "TE field intensity at BSW resonance",
    titlesize = 13,
)
lines!(ax2, field.z, I_field, color=:royalblue, linewidth=1.4)

ax2b = Axis(fig[3, 1:2],
    ylabel = "n (real)",
    yaxisposition = :right,
    yticklabelcolor = :firebrick,
    ylabelcolor = :firebrick,
)
hidespines!(ax2b)
hidexdecorations!(ax2b)
linkxaxes!(ax2, ax2b)
stairs!(ax2b, bounds_z, ns, color=:firebrick, linewidth=1.0, step=:post)

for b in field.boundaries
    vlines!(ax2, [b], color=(:gray60, 0.18), linewidth=0.5)
end
vlines!(ax2, [field.boundaries[end]], color=(:black, 0.55), linewidth=1, linestyle=:dash)

text!(ax2, 0.02, 0.97,
      text="λ = $(round(λ_bsw*1e3, digits=1)) nm\n" *
           "k∥/k₀ = $(round(k_bsw, digits=4))\n" *
           "θ_prism = $(round(rad2deg(θ_bsw), digits=2))°\n" *
           "R_ss = $(round(R_bsw, digits=4))",
      space=:relative, align=(:left, :top), fontsize=11)

rowsize!(fig.layout, 1, Auto(0.55))
rowsize!(fig.layout, 2, Auto(1.1))
rowsize!(fig.layout, 3, Auto(0.85))

mkpath("figures")
save("figures/bloch_surface_wave_Ta2O5_SiO2_800nm.pdf", fig)
save("figures/bloch_surface_wave_Ta2O5_SiO2_800nm.png", fig, px_per_unit=2)

println("\nSaved: figures/bloch_surface_wave_Ta2O5_SiO2_800nm.{pdf,png}")
fig
