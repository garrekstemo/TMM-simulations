function dielectric_real(ν, A, ν_0, Γ)
    A * (ν_0^2 - ν^2) / ((ν^2 - ν_0^2)^2 + Γ^2 * ν^2)
end

function dielectric_imag(ν, A, ν_0, Γ)
    A * Γ * ν / ((ν^2 - ν_0^2)^2 + Γ^2 * ν^2)
end

function refractive_index(ε1, ε2)
    sqrt(0.5 * (ε1 + sqrt(ε1^2 + ε2^2)))
end

function extinction_coeff(ε1, ε2)
    sqrt(0.5 * (-ε1 + sqrt(ε1^2 + ε2^2)))
end

function squared_errors(p, f::Function, X, Y)
    error = 0.0
    for i in eachindex(X)
        Y_predict = f(X[i], p)
        error += (Y[i] - Y_predict)^2
    end
    return error
end

function cavity_mode_energy(θs, E0, n_eff)
    E0 / sqrt(1 - (sin(θs) / n_eff)^2)
end

function polariton_branches(θs, E_0, E_v, n_eff, Ω, sign=1)
    E = zeros(length(θs))
    E_c = cavity_mode_energy.(θs, E_0, n_eff)

    for i in eachindex(θs)
        E_i = 0.5 * (E_v + E_c[i] + sign * sqrt(Ω^2 + (E_c[i] - E_v)^2)) 
        E[i] = E_i
    end
    return E
end

"""
    cavity_transmittance(ν, p)

Cavity transmittance as a function of frequency.

n: refractive index
α: absorption coefficient
L: cavity length
R: reflectivity
ϕ: phase shift
"""
function cavity_transmittance(ν, n, α, L, R, ϕ)
    T = 1 - R
    T^2 * exp(-α * L) / (1 + R^2 * exp(-2 * α * L) - 2 * R * exp(-α * L) * cos(4π * n * L * ν + 2 * ϕ))
end

"""
    gaussian(x, p)

Gaussian function with parameters p = [amplitude, center, width].

# Arguments
- `x`: Independent variable
- `p`: Parameters [A, μ, σ] where
  - A: Amplitude
  - μ: Center position
  - σ: Standard deviation (width)
"""
function gaussian(x, p)
    A, μ, σ = p
    A * exp(-(x - μ)^2 / (2 * σ^2))
end

"""
    gaussian_second_derivative(x, p)

Second derivative of a Gaussian function with parameters p = [amplitude, center, width].

The second derivative of a Gaussian is:
d²/dx²[A·exp(-(x-μ)²/(2σ²))] = A·exp(-(x-μ)²/(2σ²))·[(x-μ)²/σ⁴ - 1/σ²]

# Arguments
- `x`: Independent variable
- `p`: Parameters [A, μ, σ] where
  - A: Amplitude scaling factor
  - μ: Center position
  - σ: Standard deviation (width)
"""
function gaussian_second_derivative(x, p)
    A, μ, σ = p
    z = (x - μ) / σ
    A * exp(-z^2 / 2) * (z^2 - 1) / σ^2
end

"""
    fit_gaussian_region(x_data, y_data, center, window; initial_guess=nothing)

Fit a Gaussian function to data within a specified window around a center point.

# Arguments
- `x_data`: X-axis data (e.g., frequency in cm⁻¹)
- `y_data`: Y-axis data to fit
- `center`: Center point of the region to fit
- `window`: Width of the window around center (±window)
- `initial_guess`: Optional initial parameter guess [A, μ, σ]

# Returns
- `p_opt`: Optimized parameters [A, μ, σ]
- `x_fit`: X data used in the fit
- `y_fit`: Y data used in the fit
"""
function fit_gaussian_region(x_data, y_data, center, window; initial_guess=nothing)
    # Extract data in the fitting window
    mask = abs.(x_data .- center) .<= window
    x_fit = x_data[mask]
    y_fit = y_data[mask]

    # Generate initial guess if not provided
    if isnothing(initial_guess)
        y_max = maximum(y_fit)
        A_guess = y_max
        μ_guess = center
        σ_guess = window / 3  # Rough estimate
        initial_guess = [A_guess, μ_guess, σ_guess]
    end

    # Define objective function for optimization
    objective(p) = squared_errors(p, gaussian, x_fit, y_fit)

    return initial_guess, x_fit, y_fit, objective
end

"""
    fit_gaussian_second_derivative_region(x_data, y_data, center, window; initial_guess=nothing)

Fit a Gaussian second derivative function to data within a specified window around a center point.

# Arguments
- `x_data`: X-axis data (e.g., frequency in cm⁻¹)
- `y_data`: Y-axis data to fit
- `center`: Center point of the region to fit
- `window`: Width of the window around center (±window)
- `initial_guess`: Optional initial parameter guess [A, μ, σ]

# Returns
- `p_opt`: Optimized parameters [A, μ, σ]
- `x_fit`: X data used in the fit
- `y_fit`: Y data used in the fit
"""
function fit_gaussian_second_derivative_region(x_data, y_data, center, window; initial_guess=nothing)
    # Extract data in the fitting window
    mask = abs.(x_data .- center) .<= window
    x_fit = x_data[mask]
    y_fit = y_data[mask]

    # Generate initial guess if not provided
    if isnothing(initial_guess)
        y_min = minimum(y_fit)
        y_max = maximum(y_fit)
        # For second derivative, amplitude relates to the peak-to-peak variation
        A_guess = -max(abs(y_max), abs(y_min)) * 100  # Scale factor for second derivative
        μ_guess = center
        σ_guess = window / 4  # Rough estimate
        initial_guess = [A_guess, μ_guess, σ_guess]
    end

    # Define objective function for optimization
    objective(p) = squared_errors(p, gaussian_second_derivative, x_fit, y_fit)

    return initial_guess, x_fit, y_fit, objective
end