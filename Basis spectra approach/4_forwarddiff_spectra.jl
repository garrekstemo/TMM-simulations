using ForwardDiff
using GLMakie

include("../src/functions.jl")
include("cavity_transmittance.jl")

# Frequency range for plotting (in cm⁻¹)
νs = range(1930.0, 2020.0, length=500)

# Transition frequencies
ν0 = 1983.0  # cm⁻¹ - ν=1←0 transition (ground state absorption)
ν1 = 1968.0  # cm⁻¹ - ν=2←1 transition (1st excited state absorption)
ν2 = 1953.0  # cm⁻¹ - ν=3←2 transition (2nd excited state absorption)

# Linewidths for each transition
Γ0 = 8.0   # cm⁻¹ - ground state transition width
Γ1 = 11.0  # cm⁻¹ - 1st excited state transition width
Γ2 = 14.0  # cm⁻¹ - 2nd excited state transition width

# Cavity parameters
R = 0.92      # Reflectivity
L = 12.0e-4   # Cavity length (cm), converted from 12 μm
n_bg = 1.3    # Background refractive index
ϕ = 2.56      # Phase shift

# Total oscillator strength (conserved)
f_total = 2309.0  # cm⁻² - all population starts in ground state

function cavity_transmittance(ν, A₀, A₁, A₂)
    νs_transition = [ν0, ν1, ν2]
    Γs = [Γ0, Γ1, Γ2]
    As = [A₀, A₁, A₂]
    return compute_cavity_transmittance(ν, νs_transition, Γs, As, R, L, n_bg, ϕ)
end

function compute_transmittance_basis(νs)
    ∂T_∂A₁ = zeros(length(νs))
    ∂T_∂A₂ = similar(∂T_∂A₁)
    ∂²T_∂A₁² = similar(∂T_∂A₁)

    for (i, ν) in enumerate(νs)
        # Derivatives with respect to AMPLITUDES
        T_vs_A₁(A) = cavity_transmittance(ν, f_total - A, A, 0.0)
        T_vs_A₂(A) = cavity_transmittance(ν, f_total - A, 0.0, A)

        ∂T_∂A₁[i] = ForwardDiff.derivative(T_vs_A₁, 0.0)
        ∂T_∂A₂[i] = ForwardDiff.derivative(T_vs_A₂, 0.0)
        ∂²T_∂A₁²[i] = ForwardDiff.derivative(A -> ForwardDiff.derivative(T_vs_A₁, A), 0.0)
    end

    return ∂T_∂A₁, ∂T_∂A₂, ∂²T_∂A₁²
end

# Compute derivative basis spectra
∂T_∂A₁, ∂T_∂A₂, ∂²T_∂A₁² = compute_transmittance_basis(νs)

# Ground state (all population in ground state)
T_ground = cavity_transmittance(νs, f_total, 0.0, 0.0)

# Excited state (population transferred to excited states)
population_transfer = 0.02
A₁_excited = f_total * population_transfer  # Population in ν=1 (1st excited state)
A₂_excited = 0.0                            # Population in ν=2 (2nd excited state)
A₀_excited = f_total - A₁_excited - A₂_excited  # Ground state (dependent variable)

T_excited = cavity_transmittance(νs, A₀_excited, A₁_excited, A₂_excited)

# Direct differential transmittance
ΔT_direct = T_excited .- T_ground

# Changes in amplitudes
ΔA₁ = A₁_excited - 0.0
ΔA₂ = A₂_excited - 0.0

# Taylor expansion approximation
ΔT_derivative = ∂T_∂A₁ .* ΔA₁ .+ ∂T_∂A₂ .* ΔA₂ .+ 0.5 .* ∂²T_∂A₁² .* (ΔA₁^2)

fig = Figure(size=(800, 1000))
DataInspector()
Label(fig[0, 1], "Derivatives via ForwardDiff", tellwidth=false, padding=10, fontsize=20)

ax1 = Axis(fig[1, 1],
    xlabel="Frequency (cm⁻¹)",
    ylabel="Transmittance",
    title="Cavity Transmittance"
)
lines!(ax1, νs, T_ground, label="Ground state", linewidth=2)
lines!(ax1, νs, T_excited, label="Excited state", linewidth=2)
axislegend(ax1, position=:rb)

ax2 = Axis(fig[2, 1],
    xlabel="Frequency (cm⁻¹)",
    ylabel="First Derivative",
    title="First-Order Derivatives (w.r.t. excited state populations)"
)
lines!(ax2, νs, ∂T_∂A₁, label="∂T/∂A₁ (1st excited state)", linewidth=2)
lines!(ax2, νs, ∂T_∂A₂, label="∂T/∂A₂ (2nd excited state)", linewidth=2)
hlines!(ax2, 0, linestyle=:dot, color=:black)
axislegend(ax2, position=:rb)

ax3 = Axis(fig[3, 1],
    xlabel="Frequency (cm⁻¹)",
    ylabel="Second Derivative",
    title="Second-Order Derivative (w.r.t. A₁)"
)
lines!(ax3, νs, ∂²T_∂A₁², label="∂²T/∂A₁²", color=:green, linewidth=2)
hlines!(ax3, 0, linestyle=:dot, color=:black)
axislegend(ax3, position=:rt)

ax4 = Axis(fig[4, 1],
    xlabel="Frequency (cm⁻¹)",
    ylabel="ΔT",
    title="Total ΔT: Direct vs Derivative"
)
lines!(ax4, νs, ΔT_direct, label="Direct", linewidth=2)
lines!(ax4, νs, ΔT_derivative, label="Derivative expansion", linestyle=:dash, linewidth=2)
hlines!(ax4, 0, linestyle=:dot, color=:black)
axislegend(ax4, position=:rb)

fig
