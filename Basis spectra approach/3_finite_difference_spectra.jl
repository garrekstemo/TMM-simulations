using GLMakie
include("../src/functions.jl")
include("cavity_transmittance.jl")


# Transition frequencies (cm⁻¹)
ν0 = 1983.0  # ν=1←0
ν1 = 1968.0  # ν=2←1
ν2 = 1953.0  # ν=3←2

# Total oscillator strength in cm⁻² (conserved)
A_total = 2309.0

# Linewidths (cm⁻¹)
Γ0 = 8.0
Γ1 = 11.0
Γ2 = 14.0

# Oscillator parameters as arrays
ν_osc = [ν0, ν1, ν2]
Γ_osc = [Γ0, Γ1, Γ2]

# Cavity parameters
R = 0.92      # Reflectivity
L = 12.0e-4   # Cavity length (cm), converted from 12 μm
n_bg = 1.3    # Background refractive index
ϕ = 2.56      # Phase shift

# Frequency range for plotting (in cm⁻¹)
νs = range(1930, 2020, length=500)

# Helper function: compute transmittance for three-state system
function compute_transmittance(νs, A0, A1, A2)
    A_osc = [A0, A1, A2]
    return compute_cavity_transmittance(νs, ν_osc, Γ_osc, A_osc, R, L, n_bg, ϕ)
end

# Calculate derivatives numerically at t=0 (ground state)
function compute_derivatives(νs)
    dT_dA1 = zeros(length(νs))
    dT_dA2 = zeros(length(νs))
    d2T_dA1_2 = zeros(length(νs))

    h = 1 #A₁_total * 1e-3  # Small perturbation

    for (i, ν) in enumerate(νs)
        T0 = compute_transmittance(ν, A₁_total, 0.0, 0.0)

        T_plus = compute_transmittance(ν, A₁_total + h, 0.0, 0.0)
        T_minus = compute_transmittance(ν, A₁_total - h, 0.0, 0.0)
        dT_dA1[i] = (T_plus - T_minus) / (2h)

        d2T_dA1_2[i] = (T_plus - 2*T0 + T_minus) / (h^2)

        # First derivative with respect to A₂ (evaluated at A₂=0)
        # Use forward difference since A₂ = 0 at ground state
        T_A2_plus = compute_transmittance(ν, A₁_total, h, 0.0)
        dT_dA2[i] = (T_A2_plus - T0) / h
    end

    return dT_dA1, dT_dA2, d2T_dA1_2
end


# Ground state (t<0, before excitation): all population in ν=0
# A0 = A_total (ground state), A1 = 0 (1st excited), A2 = 0 (2nd excited)
T_ground = compute_transmittance(νs, A_total, 0.0, 0.0)

# Excited state (t>0, after excitation): population transferred to excited states
# Following paper: A1 and A2 are the INDEPENDENT variables
population_transfer = 0.02
A1_excited = A_total * population_transfer  # Population in ν=1 (1st excited state)
A2_excited = 0.0                             # Population in ν=2 (2nd excited state)
A0_excited = A_total - A1_excited - A2_excited  # Ground state (dependent variable)

T_excited = compute_transmittance(νs, A0_excited, A1_excited, A2_excited)

# ----------------------------------------------------------------
# Differential transmittance (direct calculation)
ΔT = T_excited .- T_ground

# Changes in INDEPENDENT amplitudes (A1 and A2)
# A0 is dependent, so we don't need ΔA0
ΔA1 = A1_excited - 0.0  # Positive (population arrives in 1st excited state)
ΔA2 = A2_excited - 0.0  # Zero (no population in 2nd excited state for this example)

# Individual contributions (species-specific spectra)
# ΔT_A1_linear = dT_dA1 * ΔA₁        # Linear term from A₁ (ground state depletion)
# ΔT_A2_linear = dT_dA2 * ΔA₂        # Linear term from A₂ (excited state population)
# ΔT_A1_quadratic = 0.5 * d2T_dA1_2 * ΔA₁^2  # Quadratic term from A₁

# Total derivative-based ΔT
# ΔT_derivative = ΔT_A1_linear .+ ΔT_A2_linear .+ ΔT_A1_quadratic
# ----------------------------------------------------------------

h1 = 1.0  # Step size for A1 derivative
h2 = 1.0  # Step size for A2 derivative

# Derivatives are with respect to INDEPENDENT variables A1 and A2
# A0 = A_total - A1 - A2 (dependent variable)
# Reference point: ground state where A1=0, A2=0, A0=A_total

# Use ABSORPTION (Abs = -log10(T)) instead of transmittance for derivatives
# This gives physically meaningful positive derivatives for bleach signals

# Helper functions for finite difference calculations
# When we perturb A1 or A2, A0 must change accordingly (A0 = A_total - A1 - A2)
Abs_ref(ν) = -log10(compute_transmittance(ν, A_total, 0.0, 0.0))
Abs_A1(ν, x) = -log10(compute_transmittance(ν, A_total - x, x, 0.0))  # Perturb A1, A0 adjusts
Abs_A2(ν, x) = -log10(compute_transmittance(ν, A_total - x, 0.0, x))  # Perturb A2, A0 adjusts

# Central differences - derivatives of ABSORPTION with respect to independent amplitudes
dAbs_dA1(ν) = (Abs_A1(ν, h1) - Abs_A1(ν, -h1)) / (2h1)
dAbs_dA2(ν) = (Abs_A2(ν, h2) - Abs_A2(ν, -h2)) / (2h2)
d2Abs_dA1_2(ν) = (Abs_A1(ν, h1) - 2Abs_ref(ν) + Abs_A1(ν, -h1)) / (h1^2)

# Convert back to transmittance derivatives for ΔT calculation
# Since ΔT ≈ -T₀ * ΔAbs (for small changes), we have: dT/dAᵢ = -T₀ * dAbs/dAᵢ
T_ref(ν) = compute_transmittance(ν, A_total, 0.0, 0.0)
dT_dA1(ν) = -T_ref(ν) * dAbs_dA1(ν)
dT_dA2(ν) = -T_ref(ν) * dAbs_dA2(ν)
d2T_dA1_2(ν) = -T_ref(ν) * d2Abs_dA1_2(ν)

# Taylor expansion: ΔT ≈ (∂T/∂A1)ΔA1 + (∂T/∂A2)ΔA2 + (1/2)(∂²T/∂A1²)ΔA1²
ΔT_approx(ν) = dT_dA1(ν)*ΔA1 + dT_dA2(ν)*ΔA2 + 0.5*d2T_dA1_2(ν)*(ΔA1^2)
ΔT_derivative = [ΔT_approx(ν) for ν in νs]


fig = Figure(size=(800, 1000))
DataInspector()
Label(fig[0, 1], "Derivatives via Finite Difference", tellwidth=false, padding=10, fontsize=20)

ax1 = Axis(fig[1, 1],
    xlabel="Frequency (cm⁻¹)",
    ylabel="Transmittance",
    title="Cavity Transmittance"
    )
lines!(ax1, νs, T_ground, label="Ground state (t=0)", linewidth=2)
lines!(ax1, νs, T_excited, label="Excited state (t>0)", linewidth=2)
axislegend(ax1, position=:rb)

ax2 = Axis(fig[2, 1],
    xlabel="Frequency (cm⁻¹)",
    ylabel="First Derivative",
    title="First-Order Derivatives (w.r.t. excited state populations)"
    )
lines!(νs, dT_dA1, label="∂T/∂A₁ (1st excited state)")
lines!(νs, dT_dA2, label="∂T/∂A₂ (2nd excited state)")
hlines!(0, linestyle=:dot, color=:black)
axislegend(ax2, position=:rb)

ax3 = Axis(fig[3, 1],
    xlabel="Frequency (cm⁻¹)",
    ylabel="Second Derivative",
    title="Second-Order Derivative (w.r.t. A₁)"
    )
lines!(νs, d2T_dA1_2, label="∂²T/∂A₁²", color=:green)
hlines!([0], linestyle=:dot, color=:black)
axislegend(ax3, position=:rt)

ax4 = Axis(fig[4, 1],
    xlabel="Frequency (cm⁻¹)",
    ylabel="ΔT",
    title="Total ΔT: Direct vs Derivative"
    )
lines!(νs, ΔT, label="Direct")
lines!(νs, ΔT_derivative, label="Derivative expansion", linestyle=:dash)
hlines!(0, linestyle=:dot, color=:black)
axislegend(ax4, position=:rb)

fig
