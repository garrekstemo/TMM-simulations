using RefractiveIndex
using TransferMatrix
using GLMakie

include("../src/functions.jl")

function transmission(λs, layers)
    Tpp = zeros(length(λs))
    for (i, λ) in enumerate(λs)
        Tpp_, Tss_, Rpp_, Rss_ = calculate_tr(λ, layers)
        Tpp[i] = Tpp_
    end
    return Tpp
end

λs = range(4.5, 6.0, length = 500)
νs = 10^4 ./ λs
t_middle = Observable(5.0)
t_au = Observable(0.01)

n_air = RefractiveMaterial("https://refractiveindex.info/?shelf=other&book=air&page=Ciddor")
n_au = RefractiveMaterial("main", "Au", "Rakic-LD")
n_caf2 = RefractiveMaterial("main", "CaF2", "Malitson")

au = @lift(Layer(n_au, $(t_au)))
caf2 = Layer(n_caf2, 0.5)
air = @lift(Layer(n_air, $(t_middle)))
layers = @lift([caf2, $(au), $(air), $(au), caf2])

Tpp = @lift(transmission(λs, $(layers)))

##

fig = Figure(size = (600, 600))
DataInspector()

ax = Axis(fig[1, 1], 
    xlabel = "Frequency (cm⁻¹)",
    ylabel = "Transmittance",
    xticks = LinearTicks(7),
    yticks = LinearTicks(7),
    )
lines!(νs, Tpp)

tb1 = Textbox(fig, 
    placeholder = "Cavity length (μm)", 
    validator = Float64,
    tellwidth = false
    )
tb2 = Textbox(fig, 
    placeholder = "Gold mirror thickness (nm)", 
    validator = Float64,
    tellwidth = false
    )

fig[2, 1][1, 1] = vgrid!(
    Label(fig, "Cavity length (μm)"),
    Label(fig, "Gold mirror thickness (nm)"),
)
fig[2, 1][1, 2] = vgrid!(
    tb1,
    tb2,
)

on(tb1.stored_string) do s
    t_middle[] = parse(Float64, s)
    autolimits!(ax)
end
on(tb2.stored_string) do s
    t_au[] = parse(Float64, s) / 1e3
    autolimits!(ax)
end

fig