function dielectric_real(ν, p)
    A, ν_0, Γ = p
    return @. A * (ν_0^2 - ν^2) / ((ν^2 - ν_0^2)^2 + Γ^2 * ν^2)
end

function dielectric_imag(ν, p)
    A, ν_0, Γ = p
    return @. A * Γ * ν / ((ν^2 - ν_0^2)^2 + Γ^2 * ν^2)
end

function refractive_index(ε1, ε2)
    return @. sqrt(0.5 * (ε1 + sqrt(ε1^2 + ε2^2)))
end

function extinction_coeff(ε1, ε2)
    return @. sqrt(0.5 * (-ε1 + sqrt(ε1^2 + ε2^2)))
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
    return @. E0 / sqrt(1 - (sin(θs) / n_eff)^2)
end

function polariton_branches(θs, E_0, E_v, n_eff, Ω, sign=1)
    E = zeros(length(θs))
    E_c = cavity_mode_energy(θs, E_0, n_eff)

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
function cavity_transmittance(ν, p)
    n, α, L, R, ϕ = p
    T = 1 - R
    @. T^2 * exp(-α * L) / (1 + R^2 * exp(-2 * α * L) - 2 * R * exp(-α * L) * cos(4π * n * L * ν + 2 * ϕ))
end