using GLMakie
using CurveFit
using DifferentialEquations
using ForwardDiff
using LinearAlgebra
using Statistics

include("../src/functions.jl")
include("cavity_transmittance.jl")

νs = range(1930.0, 2020.0, length=500)
times = range(0.0, 250.0, length=100)

ν0 = 1983.0
ν1 = 1968.0
ν2 = 1953.0

Γ0 = 8.0
Γ1 = 11.0
Γ2 = 14.0

R = 0.92
L = 12.0e-4
n_bg = 1.3
ϕ = 2.553

f_total = 2309.0 + 243.0 + 53.0

# Model 1: Initial excited state populations (10% total)
S1_init = 0.07
S2_init = 0.1 - S1_init

# Decay rates from paper
k₁ = 1 / 140.0   # First excited state decay rate (ps⁻¹)
k₂ = 1 / 70.0  # Second excited state decay rate (ps⁻¹)

function rate_equations!(du, u, p, _)
    S₂ = u[1]
    S₁ = u[2]
    k₁ = p[1]
    k₂ = p[2]

    du[1] = -k₂ * S₂
    du[2] = k₂ * S₂ - k₁ * S₁
end

function population_fractions(times; k₁=k₁, k₂=k₂, S1_init=S1_init, S2_init=S2_init)
    u0 = [S2_init, S1_init]
    params = [k₁, k₂]
    problem = ODEProblem(rate_equations!, u0, (first(times), last(times)), params)
    solution = solve(problem, saveat = times)

    S₂ = Array(solution[1, :])
    S₁ = Array(solution[2, :])
    S₀ = 1 .- S₁ .- S₂

    return S₀, S₁, S₂
end

function amplitudes_from_fractions(S₀, S₁, S₂)
    A₀ = f_total .* S₀
    A₁ = f_total .* S₁
    A₂ = f_total .* S₂
    return A₀, A₁, A₂
end

function cavity_transmittance(ν, A₀, A₁, A₂)
    νs_transition = [ν0, ν1, ν2]
    Γs = [Γ0, Γ1, Γ2]
    As = [A₀, A₁, A₂]  # Vector, not tuple, for eachindex compatibility
    return compute_cavity_transmittance(
        ν,
        νs_transition,
        Γs,
        As,
        R,
        L,
        n_bg,
        ϕ,
    )
end

function compute_transmittance_basis(νs)
    ∂T_∂A₁ = zeros(length(νs))
    ∂T_∂A₂ = similar(∂T_∂A₁)
    ∂²T_∂A₁² = similar(∂T_∂A₁)

    for (i, ν) in enumerate(νs)
        # Derivatives with respect to amplitudes
        T_vs_A₁(A) = cavity_transmittance(ν, f_total - A, A, 0.0)
        T_vs_A₂(A) = cavity_transmittance(ν, f_total - A, 0.0, A)

        ∂T_∂A₁[i] = ForwardDiff.derivative(T_vs_A₁, 0.0)
        ∂T_∂A₂[i] = ForwardDiff.derivative(T_vs_A₂, 0.0)
        ∂²T_∂A₁²[i] = ForwardDiff.derivative(A -> ForwardDiff.derivative(T_vs_A₁, A), 0.0)
    end

    return ∂T_∂A₁, ∂T_∂A₂, ∂²T_∂A₁²
end

function delta_transmittance_matrix(νs, times, A₀, A₁, A₂, T₀)
    ΔT = zeros(length(νs), length(times))

    for i in eachindex(times)
        Tᵢ = cavity_transmittance(νs, A₀[i], A₁[i], A₂[i])
        ΔT[:, i] = Tᵢ .- T₀
    end

    return ΔT
end

function delta_T_model(times, params, ∂T_∂A₁, ∂T_∂A₂, ∂²T_∂A₁²)
    k₁, k₂, α = params
    S₀, S₁, S₂ = population_fractions(times; k₁=k₁, k₂=k₂)
    A₀, A₁, A₂ = amplitudes_from_fractions(S₀, S₁, S₂)
    A₁² = 0.5 .* (A₁ .^ 2)

    result = zeros(length(νs), length(times))

    for i in eachindex(times)
        # Paper's Eq. 3: ΔT = ∂T/∂A₁·A₁ + ∂T/∂A₂·A₂ + (1/2)·∂²T/∂A₁²·A₁²
        result[:, i] = α .* (
            ∂T_∂A₁ .* A₁[i] .+
            ∂T_∂A₂ .* A₂[i] .+
            ∂²T_∂A₁² .* A₁²[i]
        )
    end

    return vec(result)
end

normalize(x) = (m = maximum(abs.(x)); m == 0 ? zeros(length(x)) : x ./ m)

time_index(times, t_target) = argmin(abs.(times .- t_target))

∂T_∂A₁, ∂T_∂A₂, ∂²T_∂A₁² = compute_transmittance_basis(νs)

S₀_true, S₁_true, S₂_true = population_fractions(times)
A₀_true, A₁_true, A₂_true = amplitudes_from_fractions(S₀_true, S₁_true, S₂_true)

T₀ = cavity_transmittance(νs, f_total, 0.0, 0.0)
ΔT_data = delta_transmittance_matrix(νs, times, A₀_true, A₁_true, A₂_true, T₀)

model = (p, t) -> delta_T_model(t, p, ∂T_∂A₁, ∂T_∂A₂, ∂²T_∂A₁²)
y_data = vec(ΔT_data)
p_guess = [1 / 143.0, 1 / 72.0, 1.0]

fit = solve(NonlinearCurveFitProblem(model, p_guess, times, y_data))
k₁_fit, k₂_fit, α_fit = coef(fit)
k₁_error, k₂_error, α_error = stderror(fit)

τ₁_fit = 1 / k₁_fit
τ₂_fit = 1 / k₂_fit
τ₁_error = k₁_error / k₁_fit^2
τ₂_error = k₂_error / k₂_fit^2

S₀_fit, S₁_fit, S₂_fit = population_fractions(times; k₁=k₁_fit, k₂=k₂_fit)
A₀_fit, A₁_fit, A₂_fit = amplitudes_from_fractions(S₀_fit, S₁_fit, S₂_fit)
ΔT_fit = reshape(model(coef(fit), times), length(νs), length(times))

A₁²_fit = 0.5 .* (A₁_fit .^ 2)
X = hcat(A₁_fit, A₂_fit, A₁²_fit)

∂T_∂A₁_fit = zeros(length(νs))
∂T_∂A₂_fit = similar(∂T_∂A₁_fit)
∂²T_∂A₁²_fit = similar(∂T_∂A₁_fit)

for i in eachindex(νs)
    β = X \ ΔT_data[i, :]
    ∂T_∂A₁_fit[i] = β[1]
    ∂T_∂A₂_fit[i] = β[2]
    ∂²T_∂A₁²_fit[i] = β[3]
end

∂T_∂A₁_norm = normalize(∂T_∂A₁)
∂T_∂A₂_norm = normalize(∂T_∂A₂)
∂²T_∂A₁²_norm = normalize(∂²T_∂A₁²)

∂T_∂A₁_fit_norm = normalize(∂T_∂A₁_fit)
∂T_∂A₂_fit_norm = normalize(∂T_∂A₂_fit)
∂²T_∂A₁²_fit_norm = normalize(∂²T_∂A₁²_fit)

coef(fit)
sigma = stderror(fit)

println("=" ^ 70)
println()
println("Kinetic Fit:")
println("  k₁ = ", round(k₁_fit, digits=4), " ± ", round(k₁_error, digits=4), " ps⁻¹")
println("  τ₁ = ", round(τ₁_fit, digits=2), " ± ", round(τ₁_error, digits=2), " ps")
println("  α = ", round(α_fit, digits=3), " ± ", round(α_error, digits=3))
println()
println("Excited State Population:")
println("  S₁(t=0) = ", S1_init)
println("  S₁(t=1ps) = ", S₁_fit[1])
println("  S₁(t=250ps) = ", S₁_fit[end])
println()
println("Fit Quality:")
# println("  Residual norm = ", round(results.residual_norm, digits=4))
# println("  R² = ", round(results.r_squared, digits=6))
println("=" ^ 70)

fig = Figure(size = (900, 1100))

ax_basis = Axis(
    fig[1, 1];
    xlabel = "Frequency (cm⁻¹)",
    ylabel = "Normalized amplitude",
    title = "Basis Spectra\nFitted: τ₁ = $(round(τ₁_fit, digits=1)) ps, τ₂ = $(round(τ₂_fit, digits=1)) ps",
)

# More organic color palette - warm/cool contrast
color1 = "#D35400"  # Burnt orange
color2 = "#2E86AB"  # Deep blue
color3 = "#A23B72"  # Plum/magenta

# Fit lines - solid, thicker
lines!(ax_basis, νs, ∂T_∂A₁_fit_norm, label = "Species 1",
       color = (color1, 0.9), linewidth = 2.5)
lines!(ax_basis, νs, ∂T_∂A₂_fit_norm, label = "Species 2",
       color = (color2, 0.9), linewidth = 2.5)
lines!(ax_basis, νs, ∂²T_∂A₁²_fit_norm, label = "Species 3",
       color = (color3, 0.9), linewidth = 2.5)

# Theory - scatter points
scatter!(ax_basis, νs[1:8:end], ∂T_∂A₁_norm[1:8:end], label = "∂T/∂A₁",
       color = (color1, 0.7), marker = :circle, markersize = 10)
scatter!(ax_basis, νs[1:8:end], ∂T_∂A₂_norm[1:8:end], label = "∂T/∂A₂",
       color = (color2, 0.7), marker = :utriangle, markersize = 10)
scatter!(ax_basis, νs[1:8:end], ∂²T_∂A₁²_norm[1:8:end], label = "∂²T/∂A₁²",
       color = (color3, 0.7), marker = :diamond, markersize = 10)

axislegend(ax_basis, position = :rb, nbanks = 3)

ax_heatmap = Axis(
    fig[2, 1];
    xlabel = "Frequency (cm⁻¹)",
    ylabel = "Time (ps)",
    title = "ΔT data",
)

ΔT_lim = maximum(abs.(ΔT_data))
hm = heatmap!(ax_heatmap, νs, times, ΔT_data; colormap = :RdBu, colorrange = (-ΔT_lim, ΔT_lim))
Colorbar(fig[2, 2], hm; label = "ΔT")

ax_cuts = Axis(
    fig[3, 1];
    xlabel = "Frequency (cm⁻¹)",
    ylabel = "ΔT (normalized)",
    title = "Spectral cuts",
)

i_10ps = time_index(times, 10.0)
i_240ps = time_index(times, 240.0)

# Pump off (ground state) spectrum as reference
lines!(ax_cuts, νs, normalize(T₀), label = "Pump off", color = (:gray, 0.3), linewidth = 2)

lines!(ax_cuts, νs, normalize(ΔT_data[:, i_10ps]), label = "10 ps data", color = :firebrick3)
# lines!(ax_cuts, νs, normalize(ΔT_fit[:, i_10ps]), label = "10 ps fit", color = :firebrick3, linestyle = :dash)
lines!(ax_cuts, νs, normalize(ΔT_data[:, i_240ps]), label = "240 ps data", color = :steelblue3)
# lines!(ax_cuts, νs, normalize(ΔT_fit[:, i_240ps]), label = "240 ps fit", color = :steelblue3, linestyle = :dash)

axislegend(ax_cuts, position = :rb, nbanks=2)

fig
