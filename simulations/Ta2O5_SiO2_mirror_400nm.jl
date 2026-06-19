using RefractiveIndex
using TransferMatrix
using CairoMakie
using GLMakie
GLMakie.activate!()


function dielectric_real(ν, p)
    A, ν₀, Γ = p
    return @. A * (ν₀^2 - ν^2) / ((ν^2 - ν₀^2)^2 + Γ^2 * ν^2)
end
function dielectric_imag(ν, p)
    A, ν₀, Γ = p
    return @. A * Γ * ν / ((ν^2 - ν₀^2)^2 + Γ^2 * ν^2)
end


n_glass = RefractiveMaterial("glass", "soda-lime", "Rubin-clear")[1]
n_sio2 = RefractiveMaterial("main", "SiO2", "Rodriguez-de_Marcos")
n_ta2o5 = RefractiveMaterial("main", "Ta2O5", "Rodriguez-de_Marcos")
n_air = RefractiveMaterial("other", "air", "Ciddor")
n_si = RefractiveMaterial("main", "Si", "Schinke")

λ_0 = 0.529
λs = range(0.45, 0.6, length = 500)
νs = 10^4 ./ λs
t_ta2o5 = λ_0 / (4 * n_ta2o5(λ_0))
t_sio2 = λ_0 / (4 * n_sio2(λ_0))
# t_ta2o5 = 0.073
# t_sio2 = 0.05
t_middle = 4 * λ_0 / 2 - 0.05


p0 = [1e5, 10^4 / λ_0, 0.02]
n_bg = 1.3

ε1 = dielectric_real(νs, p0) .+ n_bg^2
ε2 = dielectric_imag(νs, p0)

n_medium = @. sqrt((sqrt(abs2(ε1) + abs2(ε2)) + ε1) / 2)
k_medium = @. sqrt((sqrt(abs2(ε1) + abs2(ε2)) - ε1) / 2)

glass = Layer(n_glass, 1100)
quartz = Layer(n_sio2, 1000)
silicon = Layer(n_si, 1000)
sio2 = Layer(n_sio2, t_sio2)
ta2o5 = Layer(n_ta2o5, t_ta2o5)
air = Layer(n_air, 1.0)
abs = Layer(λs, n_medium, k_medium, t_middle)
period = 5
unit = [sio2, ta2o5]

# layers = [quartz, repeat(unit, period)..., air]
layers = [air, repeat(unit, period)..., abs, reverse(repeat(unit, period))..., air]
Tpp = []
Rpp = []
for λ in λs
    tr_layers = transfer(λ, layers)
    Tpp_, Tss_, Rpp_, Rss_ = tr_layers.Tpp, tr_layers.Tss, tr_layers.Rpp, tr_layers.Rss
    push!(Rpp, Rpp_)
    push!(Tpp, Tpp_)
end


fig = Figure()
DataInspector()
ax = Axis(fig[1, 1], 
    title = "SiO₂/Ta₂O₅ Quarter Wave Mirror λ₀=$(λ_0 * 1e3) nm",
    ylabel = "Reflectance",
    xlabel = "Wavelength (nm)",
    xticks = LinearTicks(7),
    yticks = LinearTicks(7),
)

lines!(λs .* 1e3, Tpp)

fig

##
# save("figures/Ta2O5_SiO2_glass_mirror_air_500nm.pdf", fig, backend=CairoMakie)