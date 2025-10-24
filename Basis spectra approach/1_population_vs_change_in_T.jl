using GLMakie
using Peaks
include("../src/functions.jl")
include("cavity_transmittance.jl")

# Molecular oscillator parameters
ν₁ = 1983.0
ν₂ = 1968.0

A0_1 = 2309
A0_2 = 243
A0_3 = 53
A_total = sum([A0_1, A0_2, A0_3])  # cm⁻²

Γ₁ = 8.0
Γ₂ = 11.0

ν_osc = [ν₁, ν₂]
Γ_osc = [Γ₁, Γ₂]

# Cavity parameters
R = 0.92      # Reflectivity
L = 12.0e-4   # Cavity length (cm), converted from 12 μm
n_bg = 1.3    # Background refractive index
ϕ = 2.56      # Phase shift

# Frequency range for plotting (in cm⁻¹)
νs = range(1930, 2020, length=500)

# Helper function: compute transmittance for two-state system
function compute_transmittance(νs, A₁, A₂)
    A_osc = [A₁, A₂]
    return compute_cavity_transmittance(νs, ν_osc, Γ_osc, A_osc, R, L, n_bg, ϕ)
end

# Find extrema in a spectrum using Peaks.jl
find_extrema(ΔT) = (argmaxima(ΔT), argminima(ΔT))

# Ground state reference (100% population in ground state)
T_ground = compute_transmittance(νs, A_total, 0.0)

# ============================================================================
# ANALYSIS 1: GROUND STATE REDUCTION (NO EXCITED STATE)
# ============================================================================
# Reduce ground state amplitude without populating excited state
# This simulates "bleaching" or loss of oscillator strength

println("=" ^ 70)
println("Analysis 1: Ground State Reduction (No Excited State)")
println("=" ^ 70)

reduction_fractions = 0.01:0.01:0.1  # 1% to 10% reduction


spectra_gs_reduction = Dict{Float64, Vector{Float64}}()
for frac in reduction_fractions

    A₁_reduced = A_total * (1 - frac)
    A₂_excited = 0.0  # NO excited state population

    T_reduced = compute_transmittance(νs, A₁_reduced, A₂_excited)
    ΔT = T_reduced .- T_ground
    spectra_gs_reduction[frac] = ΔT
end

max_reduction = maximum(keys(spectra_gs_reduction))
maxima_idx_gs, minima_idx_gs = find_extrema(spectra_gs_reduction[max_reduction])

println("Found $(length(maxima_idx_gs)) maxima and $(length(minima_idx_gs)) minima")
println("Frequencies of extrema:")
for idx in maxima_idx_gs
    println("  Maximum at $(round(νs[idx], digits=1)) cm⁻¹")
end
for idx in minima_idx_gs
    println("  Minimum at $(round(νs[idx], digits=1)) cm⁻¹")
end
println()

# Track extrema values vs reduction percentage
gs_reduction_percent = Float64[]
gs_max_values = [Float64[] for _ in eachindex(maxima_idx_gs)]
gs_min_values = [Float64[] for _ in eachindex(minima_idx_gs)]

for frac in sort(collect(keys(spectra_gs_reduction)))
    push!(gs_reduction_percent, frac * 100)

    for (j, idx) in enumerate(maxima_idx_gs)
        push!(gs_max_values[j], spectra_gs_reduction[frac][idx])
    end

    for (j, idx) in enumerate(minima_idx_gs)
        push!(gs_min_values[j], spectra_gs_reduction[frac][idx])
    end
end

# ============================================================================
# ANALYSIS 2: FIRST EXCITED STATE POPULATION
# ============================================================================
# Transfer population from ground state to first excited state

println("=" ^ 70)
println("Analysis 2: First Excited State Population")
println("=" ^ 70)

excitation_fractions = 0.01:0.01:0.1  # 0% to 10% excited

spectra_excited = Dict{Float64, Vector{Float64}}()
for frac in excitation_fractions
    # Transfer population to excited state
    A₁_ground = A_total * (1 - frac)
    A₂_excited = A_total * frac

    T_excited = compute_transmittance(νs, A₁_ground, A₂_excited)
    ΔT = T_excited .- T_ground
    spectra_excited[frac] = ΔT
end

# Find the large negative feature near the lower polariton (LP)
max_excitation = maximum(keys(spectra_excited))
ΔT_max_excited = spectra_excited[max_excitation]

# Find the frequency range for the LP region
lp_range_mask = (νs .>= 1945) .& (νs .<= 1970)
lp_freq_indices = findall(lp_range_mask)

# Find the minimum (most negative) feature in this range
lp_signal = ΔT_max_excited[lp_freq_indices]
lp_min_local_idx = argmin(lp_signal)
lp_min_idx = lp_freq_indices[lp_min_local_idx]

println("Large negative feature near LP:")
println("  Frequency: $(round(νs[lp_min_idx], digits=1)) cm⁻¹")
println("  ΔT at max excitation: $(round(ΔT_max_excited[lp_min_idx], digits=6))")
println()

# Track LP negative feature vs excitation percentage
excitation_percent = Float64[]
lp_feature_values = Float64[]

for frac in sort(collect(keys(spectra_excited)))
    push!(excitation_percent, frac * 100)
    push!(lp_feature_values, spectra_excited[frac][lp_min_idx])
end



fig = Figure(size=(1600, 900))
DataInspector()

ax1 = Axis(fig[1, 1],
    xlabel="Frequency (cm⁻¹)",
    ylabel="ΔT",
    title="Ground State Reduction (No Excited State)")

colors1 = cgrad(:Egypt, length(reduction_fractions), categorical=true)

for (idx, frac) in enumerate(reduction_fractions)
    label = "$(round(frac * 100, digits=0))%"
    lines!(ax1, νs, spectra_gs_reduction[frac],
           label=label,
           linewidth=2.5,
           color=colors1[idx])
end

# Mark extrema on maximum reduction spectrum
scatter!(ax1, νs[maxima_idx_gs], spectra_gs_reduction[max_reduction][maxima_idx_gs],
         marker=:circle, markersize=12, color=:firebrick3, strokewidth=2, strokecolor=:black)
scatter!(ax1, νs[minima_idx_gs], spectra_gs_reduction[max_reduction][minima_idx_gs],
         marker=:circle, markersize=12, color=:steelblue3, strokewidth=2, strokecolor=:black)

hlines!(0, linestyle=:dot, color=:black, linewidth=1)
vlines!([ν₁], linestyle=:dash, color=:gray, alpha=0.5, linewidth=1)
text!(ν₁, maximum(spectra_gs_reduction[max_reduction])*0.9,
      text="ν₁ (ground)", align=(:center, :bottom))

axislegend(ax1, position=:lt, nbanks=2)


ax1a = Axis(fig[1, 2],
    xlabel="Ground State Reduction (%)",
    ylabel="ΔT at Extremum",
    title="Extrema Decay vs Ground State Reduction")

# Plot maxima
for (j, idx) in enumerate(maxima_idx_gs)
    freq_label = "$(round(Int, νs[idx])) cm⁻¹"
    lines!(ax1a, gs_reduction_percent, gs_max_values[j],
           color=:firebrick3, linewidth=2, label=freq_label)
end

# Plot minima
for (j, idx) in enumerate(minima_idx_gs)
    freq_label = "$(round(Int, νs[idx])) cm⁻¹"
    lines!(ax1a, gs_reduction_percent, gs_min_values[j],
           color=:steelblue3, linewidth=2, label=freq_label)
end

hlines!(ax1a, 0, linestyle=:dot, color=:black, linewidth=1)
axislegend(ax1a, position=:lt, nbanks=2)


ax2 = Axis(fig[2, 1],
    xlabel="Frequency (cm⁻¹)",
    ylabel="ΔT",
    title="First Excited State Population")

plot_fractions = [0.0, 0.02, 0.05, 0.10, 0.15, 0.20]
colors2 = cgrad(:Egypt, length(plot_fractions), categorical=true)

for (idx, frac) in enumerate(plot_fractions)
    if frac in keys(spectra_excited)
        label = "$(round(frac * 100, digits=0))%"
        lines!(ax2, νs, spectra_excited[frac],
               label=label,
               linewidth=2.5,
               color=colors2[idx])
    end
end

# Mark the LP negative feature
scatter!(ax2, [νs[lp_min_idx]], [ΔT_max_excited[lp_min_idx]],
         marker=:star5, markersize=20, color=:red, strokewidth=2, strokecolor=:black)

hlines!(0, linestyle=:dot, color=:black, linewidth=1)
vlines!([ν₁, ν₂], linestyle=:dash, color=:gray, alpha=0.5, linewidth=1)
text!(ν₁, maximum(ΔT_max_excited)*0.9, text="ν₁ (ground)", align=(:center, :bottom))
text!(ν₂, maximum(ΔT_max_excited)*0.9, text="ν₂ (excited)", align=(:center, :bottom))

vspan!(ax2, 1955, 1970, color=(:red, 0.1), label="LP region")

axislegend(ax2, position=:lt, nbanks=2)


ax2a = Axis(fig[2, 2],
    xlabel="First Excited State Population (%)",
    ylabel="ΔT at LP minimum",
    title="LP Feature vs Excited State Population\n(freq = $(round(νs[lp_min_idx], digits=1)) cm⁻¹)")

lines!(ax2a, excitation_percent, lp_feature_values,
       color=:purple, linewidth=3)

hlines!(ax2a, 0, linestyle=:dot, color=:black, linewidth=1)

fig
