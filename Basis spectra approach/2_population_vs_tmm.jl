using GLMakie
include("../src/functions.jl")
include("cavity_transmittance.jl")

# Two-state system: Ground state (ν₁) and First excited state (ν₂)
ν₁ = 1983.0
ν₂ = 1968.0

# Total oscillator strength
A_total = 2309.0  # cm⁻²

# Linewidths
Γ₁ = 8.0
Γ₂ = 11.0

# Oscillator parameters as arrays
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

# Ground state (t=0): all population in ground state
T_ground = compute_transmittance(νs, A_total, 0.0)

# Time-resolved differential transmission
# Model excited state population decaying back to ground state
time_delays = 0.0:0.1:0.9  # Normalized time (0 = fully excited, 1 = back to ground)

# Initialize storage for spectra at different time delays
spectra = Dict{Float64, Vector{Float64}}()

# Maximum excited state population (at t=0, just after excitation)
max_population_transfer = 0.1  # 10% of molecules excited

for t in time_delays
    # Population in excited state decreases linearly with time
    # At t=0: maximum excited population
    # At t=1: back to ground state
    population_in_excited = max_population_transfer * (1 - t)

    # Compute amplitudes for this time point
    A₁_t = A_total * (1 - population_in_excited)  # Ground state amplitude
    A₂_t = A_total * population_in_excited         # Excited state amplitude

    # Compute transmittance at this time delay
    T_t = compute_transmittance(νs, A₁_t, A₂_t)

    # Differential transmittance relative to ground state
    ΔT = T_t .- T_ground

    spectra[t] = ΔT
end

# Find extrema in the first spectrum (maximum excited state population)
function find_extrema(ΔT)
    # Find local maxima and minima
    maxima_idx = Int[]
    minima_idx = Int[]

    for i in 2:(length(ΔT)-1)
        if ΔT[i] > ΔT[i-1] && ΔT[i] > ΔT[i+1]
            push!(maxima_idx, i)
        elseif ΔT[i] < ΔT[i-1] && ΔT[i] < ΔT[i+1]
            push!(minima_idx, i)
        end
    end

    return maxima_idx, minima_idx
end

# Find extrema from the spectrum with maximum excited state population
# (i.e., the time point with minimum t value, which has maximum population)
t_max_excited = minimum(keys(spectra))
maxima_idx, minima_idx = find_extrema(spectra[t_max_excited])

# Track extrema values at each time delay
excited_populations = Float64[]
max_values = [Float64[] for _ in 1:length(maxima_idx)]
min_values = [Float64[] for _ in 1:length(minima_idx)]

for t in sort(collect(keys(spectra)))
    population_in_excited = max_population_transfer * (1 - t)
    push!(excited_populations, population_in_excited * 100)  # Convert to percentage

    for (j, idx) in enumerate(maxima_idx)
        push!(max_values[j], spectra[t][idx])
    end

    for (j, idx) in enumerate(minima_idx)
        push!(min_values[j], spectra[t][idx])
    end
end


fig = Figure(size=(1200, 700))
DataInspector()

colors = cgrad(:roma, length(time_delays), categorical=true)

ax1 = Axis(fig[1, 1],
    xlabel="Frequency (cm⁻¹)",
    ylabel="ΔT",
    title="Time-Resolved Differential Transmission\n(Excited state population decaying to ground state)")

for (idx, t) in enumerate(time_delays)
    pop_percent = max_population_transfer * (1 - t) * 100
    label = "$(round(pop_percent, digits=1))%"
    lines!(ax1, νs, spectra[t],
           label=label,
           linewidth=2.5,
           color=colors[idx])
end

# Mark the extrema on the maximum excited state spectrum
scatter!(ax1, νs[maxima_idx], spectra[t_max_excited][maxima_idx],
         marker=:circle, markersize=12, color=:firebrick3, strokewidth=2, strokecolor=:black)
scatter!(ax1, νs[minima_idx], spectra[t_max_excited][minima_idx],
         marker=:circle, markersize=12, color=:steelblue3, strokewidth=2, strokecolor=:black)

hlines!(ax1, 0, linestyle=:dot, color=:black, linewidth=1)

vlines!(ax1, [ν₁, ν₂], linestyle=:dash, color=:gray, alpha=0.5, linewidth=1)
text!(ax1, ν₁, maximum(spectra[t_max_excited])*0.9, text="ν₁ (ground)", align=(:center, :bottom), fontsize=10)
text!(ax1, ν₂, maximum(spectra[t_max_excited])*0.9, text="ν₂ (excited)", align=(:center, :bottom), fontsize=10)

axislegend(ax1, position=:rb)


ax2 = Axis(fig[1, 2],
    xlabel="Excited State Population (%)",
    ylabel="ΔT at Extremum",
    title="Extrema vs Excited State Population")

# Plot maxima and minima
for (j, idx) in enumerate(maxima_idx)
    freq_label = "$(round(Int, νs[idx]))"
    scatter!(ax2, excited_populations, max_values[j],
             marker=:circle, markersize=10, color=:firebrick3, label="$freq_label")
end

for (j, idx) in enumerate(minima_idx)
    freq_label = "$(round(Int, νs[idx]))"
    scatter!(ax2, excited_populations, min_values[j],
             marker=:circle, markersize=10, color=:steelblue3, label="$freq_label")
end

hlines!(ax2, 0, linestyle=:dot, color=:black, linewidth=1)
axislegend(ax2, position=:rc)

fig
