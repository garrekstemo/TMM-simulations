using TransferMatrix
using RefractiveIndex
using GLMakie
using Peaks
include("../src/functions.jl")

function groundstate(X, A₀, ω₀, Γ, n_bg)
    ε1 = dielectric_real.(X, A₀, ω₀, Γ) .+ n_bg^2
    ε2 = dielectric_imag.(X, A₀, ω₀, Γ)
    n = @. sqrt((sqrt(abs2(ε1) + abs2(ε2)) + ε1) / 2)
    k = @. sqrt((sqrt(abs2(ε1) + abs2(ε2)) - ε1) / 2)
    return n, k
end

λ_0 = 4.85
λs = range(4.65, 5.05, length = 200)
νs = 1e4 ./ λs

ω₀₁ = 1e4 / λ_0
Γ₀₁ = 20
n_bg = 1.3

n1 = 1.5
n2 = 2.3
t1 = λ_0 / (4 * n1)
t2 = λ_0 / (4 * n2)
t_cav = λ_0 / (2 * n_bg) - 0.006

# Single Rabi splitting case
A01 = 3e4  # in cm⁻²

# Ground state reduction fraction (no excited state population)
reduction_fraction = 0.1  # 10% reduction in ground state

# Reduce ground state amplitude without populating excited state
A01_reduced = A01 * (1 - reduction_fraction)

layer1 = Layer(λs, fill(n1, length(λs)), zeros(length(λs)), t1)
layer2 = Layer(λs, fill(n2, length(λs)), zeros(length(λs)), t2)
air = Layer(λs, fill(1.0, length(λs)), zeros(length(λs)), 1.0)
n_ground, k_ground = groundstate(νs, A01, ω₀₁, Γ₀₁, n_bg)
n_reduced, k_reduced = groundstate(νs, A01_reduced, ω₀₁, Γ₀₁, n_bg)

ground = Layer(λs, n_ground, k_ground, t_cav)
reduced = Layer(λs, n_reduced, k_reduced, t_cav)
nperiods = 6
unit = [layer1, layer2]

probe = [air, repeat(unit, nperiods)..., ground, repeat(reverse(unit), nperiods)..., air]
pump = [air, repeat(unit, nperiods)..., reduced, repeat(reverse(unit), nperiods)..., air]

Tpp = []
Tpp_reduced = []

for λ in λs
    tr_probe = transfer(λ, probe)
    Tpp_, Tss_, Rpp_, Rss_ = tr_probe.Tpp, tr_probe.Tss, tr_probe.Rpp, tr_probe.Rss
    tr_pump = transfer(λ, pump)
    Tpp_red, Tss_red, Rpp_red, Rss_red = tr_pump.Tpp, tr_pump.Tss, tr_pump.Rpp, tr_pump.Rss

    push!(Tpp, Tpp_)
    push!(Tpp_reduced, Tpp_red)
end

# Store results
ΔT = Tpp_reduced .- Tpp



fig = Figure(size = (800, 900), fontsize = 26)
DataInspector()

# Find polariton peaks in ground state (full population) spectrum
Tpp_ground_vec = collect(Tpp)
maxima_idx_ground = argmaxima(Tpp_ground_vec)

# Get the two strongest peaks for ground state
if length(maxima_idx_ground) >= 2
    peak_intensities_ground = [Tpp_ground_vec[i] for i in maxima_idx_ground]
    sorted_indices_ground = sortperm(peak_intensities_ground, rev=true)
    top_two_ground = maxima_idx_ground[sorted_indices_ground[1:2]]
    sort!(top_two_ground)  # Sort by frequency
    lp_idx_ground, up_idx_ground = top_two_ground[1], top_two_ground[2]
    ΩR_ground = abs(νs[up_idx_ground] - νs[lp_idx_ground])
else
    lp_idx_ground = argmax(Tpp_ground_vec)
    up_idx_ground = lp_idx_ground
    ΩR_ground = 0.0
end

# Find polariton peaks in reduced population spectrum
Tpp_reduced_vec = collect(Tpp_reduced)
maxima_idx_reduced = argmaxima(Tpp_reduced_vec)

# Get the two strongest peaks for reduced population
if length(maxima_idx_reduced) >= 2
    peak_intensities_reduced = [Tpp_reduced_vec[i] for i in maxima_idx_reduced]
    sorted_indices_reduced = sortperm(peak_intensities_reduced, rev=true)
    top_two_reduced = maxima_idx_reduced[sorted_indices_reduced[1:2]]
    sort!(top_two_reduced)  # Sort by frequency
    lp_idx_reduced, up_idx_reduced = top_two_reduced[1], top_two_reduced[2]
    ΩR_reduced = abs(νs[up_idx_reduced] - νs[lp_idx_reduced])
else
    lp_idx_reduced = argmax(Tpp_reduced_vec)
    up_idx_reduced = lp_idx_reduced
    ΩR_reduced = 0.0
end

# Top row: ΔT difference spectrum
ax1 = Axis(fig[1, 1],
    xlabel = "Probe Frequency (cm⁻¹)",
    ylabel = "−ΔT",
)

lines!(ax1, νs, -ΔT, linewidth = 3, color = :purple, label = "ΔT (Reduced - Ground)")

# Bottom row: Steady-state transmission showing splitting contraction
ax2 = Axis(fig[2, 1],
    xlabel = "Probe Frequency (cm⁻¹)",
    ylabel = "Transmission",
)

lines!(ax2, νs, Tpp, linewidth = 3, color = :black, label = "Full population")
lines!(ax2, νs, Tpp_reduced, linewidth = 3, color = :deepskyblue2, label = "Reduced population")

ylims!(ax2, 0.0, 0.12)
axislegend(ax2, position = :rt)
hidexdecorations!.([ax1, ax2], ticks = false, label = false, ticklabels = false)
hideydecorations!.([ax1, ax2], ticks = false, label = false, ticklabels = false)
fig

##
save("figures/TMM_splitting_contraction.png", fig)