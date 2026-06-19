using RefractiveIndex
using TransferMatrix
using CairoMakie
using GLMakie
GLMakie.activate!()

n_glass = RefractiveMaterial("glass", "soda-lime", "Rubin-clear")[1]
n_sio2 = RefractiveMaterial("main", "SiO2", "Rodriguez-de_Marcos")
n_ta2o5 = RefractiveMaterial("main", "Ta2O5", "Bright-amorphous")
n_air = RefractiveMaterial("other", "air", "Ciddor")

λ_0 = 0.8
λs = range(0.5, 1.5, length = 200)
νs = 10^4 ./ λs
t_ta2o5 = λ_0 / (4 * n_ta2o5(λ_0))
t_sio2 = λ_0 / (4 * n_sio2(λ_0))
t_middle = λ_0 / 2

glass = Layer(n_glass, 1100)
quartz = Layer(n_sio2, 0.02)
sio2 = Layer(n_sio2, t_sio2)
ta2o5 = Layer(n_ta2o5, t_ta2o5)
air = Layer(n_air, 1.0)
# air = Layer(λs, fill(1.0, length(λs)), zeros(length(λs)), t_middle)
nperiods = [1, 3, 6]
unit = [sio2, ta2o5]

Tpps = []
Rpps = []
for period in nperiods
    layers = [glass, quartz, repeat(unit, period)..., air]
    Tpp = []
    Rpp = []
    for λ in λs
        tr_layers = transfer(λ, layers)
        Tpp_, Tss_, Rpp_, Rss_ = tr_layers.Tpp, tr_layers.Tss, tr_layers.Rpp, tr_layers.Rss
        push!(Tpp, Tpp_)
        push!(Rpp, Rpp_)
    end
    push!(Tpps, Tpp)
    push!(Rpps, Rpp)
end


fig = Figure()
DataInspector()
ax = Axis(fig[1, 1], 
    title = "SiO₂/Ta₂O₅ Quarter Wave Mirror λ₀=800 nm\n(20nm SiO₂ on glass substrate, air superstrate)",
    ylabel = "Reflectance",
    xlabel = "Wavelength (nm)",
    xticks = LinearTicks(7),
    yticks = LinearTicks(7),
    )

for (i, Rpp) in enumerate(Rpps)
    max_index = argmax(Rpp)
    R_max = round(Rpp[max_index], digits=2)
    λ_max = λs[max_index]
    lines!(λs .* 1e3, Rpp, label = "N= $(nperiods[i])")
    text!(530, 0.3 + (i-1)*0.3, text = "R = $(R_max)")
    # scatter!(λ_max * 1e3, R_max, color = :red)
end

text!(0.7, 0.6, text="n (SiO₂) = $(round(n_sio2(λ_0), digits=3))", space = :relative)
text!(0.7, 0.55, text="n (Ta₂O₅) = $(round(n_ta2o5(λ_0), digits=3))", space = :relative)
text!(0.7, 0.45, text="t (SiO₂) = $(round(t_sio2 * 1e3, digits = 1)) nm", space = :relative)
text!(0.7, 0.4, text="t (Ta₂O₅) = $(round(t_ta2o5 * 1e3, digits = 1)) nm", space = :relative)

axislegend(ax)

fig

##
save("figures/Ta2O5_SiO2_glass_mirror_air_800nm.pdf", fig, backend=CairoMakie)