# Common functions for computing cavity transmittance with multiple Lorentzian oscillators
# Simple functional API - fully compatible with ForwardDiff automatic differentiation

"""
    compute_cavity_transmittance(ν, ν0s, Γs, As, R, L, n_bg, ϕ)

Compute cavity transmittance at a single frequency for multiple Lorentzian oscillators.

# Arguments
- `ν`: Single frequency value (cm⁻¹) or frequency array
- `ν0s`: Vector of oscillator center frequencies (cm⁻¹)
- `Γs`: Vector of oscillator linewidths (cm⁻¹)
- `As`: Vector of oscillator amplitudes/strengths (cm⁻²)
- `R`: Mirror reflectivity
- `L`: Cavity length (cm)
- `n_bg`: Background refractive index
- `ϕ`: Phase shift

# Returns
- Transmittance T(ν) as a scalar (if ν is a Number) or vector (if ν is an Array)

# Example
```julia
# Define oscillators
ν0s = [1983.0, 1968.0, 1953.0]  # Center frequencies
Γs = [8.0, 11.0, 14.0]          # Linewidths
As = [2000.0, 300.0, 50.0]      # Amplitudes

# Define cavity
R, L, n_bg, ϕ = 0.92, 12.0e-4, 1.3, 2.56

# Compute at single frequency
T = compute_cavity_transmittance(1950.0, ν0s, Γs, As, R, L, n_bg, ϕ)

# Compute over frequency range
νs = range(1930, 2020, length=500)
T_spectrum = compute_cavity_transmittance(νs, ν0s, Γs, As, R, L, n_bg, ϕ)
```

# Note
This function is compatible with ForwardDiff for automatic differentiation.
All parameters can be ForwardDiff.Dual numbers.
"""
function compute_cavity_transmittance(ν::Number, ν0s, Γs, As, R, L, n_bg, ϕ)
    # Calculate complex dielectric function from all oscillators
    ε₁ = n_bg^2
    ε₂ = 0.0

    for i in eachindex(ν0s, Γs, As)
        ε₁ += dielectric_real(ν, As[i], ν0s[i], Γs[i])
        ε₂ += dielectric_imag(ν, As[i], ν0s[i], Γs[i])
    end

    # Calculate complex refractive index
    n = sqrt((sqrt(ε₁^2 + ε₂^2) + ε₁) / 2)
    k = sqrt((sqrt(ε₁^2 + ε₂^2) - ε₁) / 2)

    # Absorption coefficient
    α = 4π * k * ν

    # Cavity transmittance (from src/functions.jl)
    return cavity_transmittance(ν, n, α, L, R, ϕ)
end

# Multiple dispatch: handle frequency arrays
function compute_cavity_transmittance(νs::AbstractArray, ν0s, Γs, As, R, L, n_bg, ϕ)
    return [compute_cavity_transmittance(ν, ν0s, Γs, As, R, L, n_bg, ϕ) for ν in νs]
end
