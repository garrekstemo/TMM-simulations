using GLMakie
using Printf
using CurveFit
using DifferentialEquations
include("../src/functions.jl")
include("cavity_transmittance.jl")

# ============================================================================
# SYSTEM PARAMETERS
# ============================================================================

# Transition frequencies (cm⁻¹)
ν0 = 1983.0
ν1 = 1968.0
ν2 = 1953.0

# Linewidths (cm⁻¹)
Γ0 = 8.0
Γ1 = 11.0
Γ2 = 14.0

ν_osc = [ν0, ν1, ν2]
Γ_osc = [Γ0, Γ1, Γ2]

# Oscillator strengths (cm⁻²)
A0 = 2309.0
A1 = 243.0
A2 = 53.0
A_total = sum([A0, A1, A2])

# Cavity parameters
R = 0.92
L = 12.0e-4
n_bg = 1.3
ϕ = 2.56

νs = range(1930, 2020, length=500)

# ============================================================================
# KINETICS PARAMETERS
# ============================================================================

# Rate constants (ps⁻¹)
k1_true = 1/140.0
k2_true = 1/70.0

# Initial conditions (populations as fractions)
initial_excitation = 0.1
pop_A1_initial = initial_excitation * (A1 / (A1 + A2))
pop_A2_initial = initial_excitation * (A2 / (A1 + A2))
pop_A3_initial = 0.0

times = range(0, 270, length=100)

# ============================================================================
# RATE EQUATION SOLVER
# ============================================================================

function solve_rate_equations(times, k1, k2, A2_0, A1_0, A3_0)
    function rate_eqs!(du, u, p, _)
        A2, A1 = u[1], u[2]
        _k1, _k2 = p
        du[1] = -_k2 * A2
        du[2] = _k2 * A2 - _k1 * A1
        du[3] = _k2 * A2 * A1 - _k1 * A1 * A1
    end

    u0 = [A2_0, A1_0, A3_0]
    p = [k1, k2]
    tspan = (first(times), last(times))

    prob = ODEProblem(rate_eqs!, u0, tspan, p)
    sol = solve(prob, saveat=times)

    A2_t = [sol.u[i][1] for i in 1:length(times)]
    A1_t = [sol.u[i][2] for i in 1:length(times)]
    A3_t = [sol.u[i][3] for i in 1:length(times)]
    A0_t = 1.0 .- A1_t .- A2_t .- A3_t

    return A0_t, A1_t, A2_t, A3_t
end

# ============================================================================
# HELPER FUNCTIONS
# ============================================================================

function compute_transmittance(νs, A0, A1, A2)
    A_osc = [A0, A1, A2]
    return compute_cavity_transmittance(νs, ν_osc, Γ_osc, A_osc, R, L, n_bg, ϕ)
end

# ============================================================================
# GENERATE SYNTHETIC DATA
# ============================================================================

# Solve rate equations to get population dynamics
A0_true, A1_true, A2_true, A3_true = solve_rate_equations(
    times, k1_true, k2_true,
    pop_A2_initial, pop_A1_initial, pop_A3_initial
)

# Convert populations to amplitudes
A0_amplitudes = A_total .* A0_true
A1_amplitudes = A_total .* A1_true
A2_amplitudes = A_total .* A2_true

# Pump-off reference: all population in ground state
T_pump_off = compute_transmittance(νs, A_total, 0.0, 0.0)

println("\n" * "="^60)
println("DATA GENERATION DIAGNOSTICS")
println("="^60)
println("A3_true at t=0: $(A3_true[1])")
println("A3_true at max: $(maximum(A3_true))")
println("A1_true at max: $(maximum(A1_true))")
println("A2_true at max: $(maximum(A2_true))")
println("="^60 * "\n")

# ============================================================================
# CALCULATE BASIS SPECTRA (Numerical Derivatives)
# ============================================================================

# Perturbation sizes matching actual amplitude changes at t=0
δ1 = A_total * initial_excitation * (A1 / (A1 + A2))
δ2 = A_total * initial_excitation * (A2 / (A1 + A2))

T_ref = compute_transmittance(νs, A_total, 0.0, 0.0)

# Basis 1: ∂TMM/∂A1
T_plus_A1 = compute_transmittance(νs, A_total - δ1, δ1, 0.0)
basis_1 = (T_plus_A1 .- T_ref) ./ δ1

# Basis 2: ∂TMM/∂A2
T_plus_A2 = compute_transmittance(νs, A_total - δ2, 0.0, δ2)
basis_2 = (T_plus_A2 .- T_ref) ./ δ2

# Basis 3: ∂²TMM/∂A1²
T_plus_2A1 = compute_transmittance(νs, A_total - 2*δ1, 2*δ1, 0.0)
basis_3 = (T_plus_2A1 .- 2.0 .* T_plus_A1 .+ T_ref) ./ (δ1^2)

# Diagnostic: Check what basis_3 actually looks like
println("\n" * "="^60)
println("BASIS SPECTRA DIAGNOSTICS")
println("="^60)
println("\nBasis spectrum magnitudes:")
println("  max(|basis_1|) = $(round(maximum(abs.(basis_1)), sigdigits=4))")
println("  max(|basis_2|) = $(round(maximum(abs.(basis_2)), sigdigits=4))")
println("  max(|basis_3|) = $(round(maximum(abs.(basis_3)), sigdigits=4))")
println("\nRelative to basis_1:")
println("  basis_2/basis_1 = $(round(maximum(abs.(basis_2))/maximum(abs.(basis_1)), sigdigits=3))")
println("  basis_3/basis_1 = $(round(maximum(abs.(basis_3))/maximum(abs.(basis_1)), sigdigits=3))")
println("\nCheck if basis_3 is essentially zero: $(maximum(abs.(basis_3)) < 1e-10)")
println("="^60 * "\n")

# ============================================================================
# GENERATE ΔT DATA (using FULL TMM - ground truth)
# ============================================================================

# Generate ΔT(ν,t) using FULL TMM (ground truth physics)
ΔT_matrix = zeros(length(νs), length(times))

for (j, t) in enumerate(times)
    # Use full TMM calculation with actual populations
    T_pump_on = compute_transmittance(νs, A0_amplitudes[j], A1_amplitudes[j], A2_amplitudes[j])
    ΔT_matrix[:, j] = T_pump_on .- T_pump_off
end

println("Generated ground truth ΔT matrix using FULL TMM")
println("  (Fit will use Taylor expansion to approximate this)")
println()

# ============================================================================
# GLOBAL FIT: Extract Rate Constants
# ============================================================================

function global_fit_model(p, times)
    k1, k2 = p

    _, A1_pop, A2_pop, _ = solve_rate_equations(
        times, k1, k2,
        pop_A2_initial, pop_A1_initial, pop_A3_initial
    )

    A1_amp = A_total .* A1_pop
    A2_amp = A_total .* A2_pop
    A3_amp = (A_total .* A1_pop).^2 ./ (2)

    ΔT_model = zeros(length(νs), length(times))
    for (j, t) in enumerate(times)
        ΔT_model[:, j] = basis_1 .* A1_amp[j] .+ basis_2 .* A2_amp[j] .+ basis_3 .* A3_amp[j]
    end

    return vec(ΔT_model)
end

ΔT_data_flat = vec(ΔT_matrix)
p0 = [1/140.0, 1/50.0]

fit_result = solve(NonlinearCurveFitProblem(global_fit_model, p0, collect(times), ΔT_data_flat;
                                            lb=[0.0, 0.0], ub=[Inf, Inf]))

k1_fit, k2_fit = coef(fit_result)
τ1_fit = 1/k1_fit
τ2_fit = 1/k2_fit

println("\n" * "="^60)
println("FIT RESULTS")
println("="^60)
println("\nFitted rate constants:")
println("  k1 = $(round(k1_fit, digits=6)) ps⁻¹ (τ1 = $(round(τ1_fit, digits=1)) ps)")
println("  k2 = $(round(k2_fit, digits=6)) ps⁻¹ (τ2 = $(round(τ2_fit, digits=1)) ps)")
println("\nTrue values:")
println("  k1 = $(round(k1_true, digits=6)) ps⁻¹ (τ1 = $(round(1/k1_true, digits=1)) ps)")
println("  k2 = $(round(k2_true, digits=6)) ps⁻¹ (τ2 = $(round(1/k2_true, digits=1)) ps)")
println("\nErrors:")
println("  Δk1 = $(round(abs(k1_fit - k1_true) / k1_true * 100, digits=2))%")
println("  Δk2 = $(round(abs(k2_fit - k2_true) / k2_true * 100, digits=2))%")

# Diagnostic: Check relative contributions
A1_max = maximum(abs.(A_total .* A1_true))
A2_max = maximum(abs.(A_total .* A2_true))
A3_max = maximum(abs.((A_total .* A1_true).^2 ./ (2 * A_total)))
println("\nDiagnostics - Maximum amplitudes:")
println("  A1: $(round(A1_max, digits=2)) cm⁻²")
println("  A2: $(round(A2_max, digits=2)) cm⁻²")
println("  A3: $(round(A3_max, digits=2)) cm⁻² ($(round(A3_max/A1_max*100, digits=1))% of A1)")

# Check basis spectrum magnitudes
println("\nBasis spectra max values:")
println("  basis_1: $(round(maximum(abs.(basis_1)), digits=8))")
println("  basis_2: $(round(maximum(abs.(basis_2)), digits=8))")
println("  basis_3: $(round(maximum(abs.(basis_3)), digits=8))")
println("="^60 * "\n")

# Generate fitted populations for visualization
A0_fit, A1_fit, A2_fit, A3_fit = solve_rate_equations(
    times, k1_fit, k2_fit,
    pop_A2_initial, pop_A1_initial, pop_A3_initial
)
A1_fit_amp = A_total .* A1_fit
A2_fit_amp = A_total .* A2_fit

# Reconstruct fitted 2D data for visualization
ΔT_fitted = reshape(global_fit_model([k1_fit, k2_fit], times), length(νs), length(times))

# ============================================================================
# EXTRACT SPECIES SPECTRA FROM GLOBAL FIT
# ============================================================================

# Build design matrix using fitted kinetics
A3_fit_amp = 0.5 .* (A1_fit_amp).^2

# Design matrix: X[i,j] is the amplitude of basis j at time i
X = hcat(A1_fit_amp, A2_fit_amp, A3_fit_amp)  # size: (n_times, 3)

# Solve for species spectra at each frequency using linear regression
species_1 = zeros(length(νs))
species_2 = zeros(length(νs))
species_3 = zeros(length(νs))

for i in 1:length(νs)
    # Solve least squares: X * β = ΔT_matrix[i, :]
    β = X \ ΔT_matrix[i, :]
    species_1[i] = β[1]
    species_2[i] = β[2]
    species_3[i] = β[3]
end

println("\n" * "="^60)
println("SPECIES SPECTRA DIAGNOSTICS")
println("="^60)
println("\nSpecies spectrum magnitudes:")
println("  max(|species_1|) = $(round(maximum(abs.(species_1)), sigdigits=4))")
println("  max(|species_2|) = $(round(maximum(abs.(species_2)), sigdigits=4))")
println("  max(|species_3|) = $(round(maximum(abs.(species_3)), sigdigits=4))")
println("="^60 * "\n")

# ============================================================================
# VISUALIZATION
# ============================================================================

fig = Figure(size=(1000, 1200))
DataInspector()

# 1. Basis Spectra vs Species Spectra Comparison
ax1 = Axis(fig[1, 1:2],
    xlabel="Frequency (cm⁻¹)",
    ylabel="Normalized Amplitude",
    title="Basis Spectra (Theory) vs Species Spectra (Fitted)"
)

# Normalize each for visualization
basis_1_viz = basis_1 ./ maximum(abs.(basis_1))
basis_2_viz = basis_2 ./ maximum(abs.(basis_2))
basis_3_viz = basis_3 ./ maximum(abs.(basis_3))

species_1_viz = species_1 ./ maximum(abs.(species_1))
species_2_viz = species_2 ./ maximum(abs.(species_2))
species_3_viz = species_3 ./ maximum(abs.(species_3))

# Plot theoretical (basis) as scatter points
scatter!(ax1, νs, basis_1_viz, label="∂T/∂A₁ (theory)", color=:red, markersize=4, alpha=0.5)
scatter!(ax1, νs, basis_2_viz, label="∂T/∂A₂ (theory)", color=:blue, markersize=4, alpha=0.5)
scatter!(ax1, νs, basis_3_viz, label="∂²T/∂A₁² (theory)", color=:green, markersize=4, alpha=0.5)

# Plot fitted (species) as lines
lines!(ax1, νs, species_1_viz, label="Species 1 (fitted)", color=:red, linewidth=2)
lines!(ax1, νs, species_2_viz, label="Species 2 (fitted)", color=:blue, linewidth=2)
lines!(ax1, νs, species_3_viz, label="Species 3 (fitted)", color=:green, linewidth=2)

axislegend(ax1, position=:rb, nbanks=2)

# 2. Heatmap of ΔT(ν,t)
ax2 = Axis(fig[2, 1],
    title="ΔT(ν,t) Data",
    ylabel="Time (ps)",
    yticks=LinearTicks(5)
)

hm1 = heatmap!(ax2, νs, times, ΔT_matrix,
              colormap=:RdBu,
              colorrange=(-maximum(abs.(ΔT_matrix)), maximum(abs.(ΔT_matrix))))
Colorbar(fig[2, 2], hm1, label="ΔT")

# 3. Spectral cuts at different times
ax3 = Axis(fig[3, 1:2],
    xlabel="Frequency (cm⁻¹)",
    ylabel="ΔT",
    title="Spectral Cuts: Data vs Fit"
)

linkxaxes!(ax2, ax3)

idx_10ps = argmin(abs.(times .- 10))
idx_240ps = argmin(abs.(times .- 240))

lines!(ax3, νs, ΔT_matrix[:, idx_10ps] ./ maximum(abs.(ΔT_matrix[:, idx_10ps])), label="10 ps (data)", color=:firebrick3, linewidth=2)
lines!(ax3, νs, ΔT_fitted[:, idx_10ps] ./ maximum(abs.(ΔT_fitted[:, idx_10ps])), label="10 ps (fit)", color=:firebrick3, linewidth=2, linestyle=:dash)
lines!(ax3, νs, ΔT_matrix[:, idx_240ps] ./ maximum(abs.(ΔT_matrix[:, idx_240ps])), label="240 ps (data)", color=:steelblue3, linewidth=2)
lines!(ax3, νs, ΔT_fitted[:, idx_240ps] ./ maximum(abs.(ΔT_fitted[:, idx_240ps])), label="240 ps (fit)", color=:steelblue3, linewidth=2, linestyle=:dash)

axislegend(ax3, position=:rb, nbanks=2)

fig
