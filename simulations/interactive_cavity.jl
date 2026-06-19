using RefractiveIndex
using TransferMatrix
using GLMakie

# Idealized Fabry-Perot: air | Au mirror | air gap | Au mirror | air
# Three preset cavity lengths show modes shifting and crowding in.
# Mode condition (normal incidence, air gap):  m * lambda = 2 * L
# Free spectral range:  FSR(cm-1) = 10^4 / (2 * L_um)

n_au  = RefractiveMaterial("main", "Au", "Rakic-LD")
n_air = RefractiveMaterial("other", "air", "Ciddor")

t_au = 0.01                                 # Au mirror thickness, um (10 nm)
νs = range(10^4 / 6.0, 10^4 / 2.0, length = 2000)   # wavenumber, cm-1 (uniform spacing)
λs = 10^4 ./ νs                                      # wavelength, um (Au Rakic-LD covers 0.25-6.2 um)

function fp_transmittance(L)
    air_out = Layer(n_air, 0.5)
    au      = Layer(n_au, t_au)
    gap     = Layer(n_air, L)
    layers  = [air_out, au, gap, au, air_out]
    T = similar(λs)
    for (i, λ) in enumerate(λs)
        T[i] = transfer(λ, layers).Tpp
    end
    return T
end

L_presets = [2.0, 8.0, 20.0]
T_presets = [fp_transmittance(L) for L in L_presets]

fig = Figure(size = (900, 550))
DataInspector()

ax = Axis(fig[1, 1],
    xlabel = "Wavenumber (cm⁻¹)",
    ylabel = "Transmittance",
    limits = (extrema(νs)..., 0.0, 0.5),
    xticks = LinearTicks(9),
    yticks = LinearTicks(6),
)

idx = Observable(2)
T    = lift(i -> T_presets[i], idx)
L    = lift(i -> L_presets[i], idx)
info = lift(L) do val
    fsr = 10^4 / (2 * val)
    "L = $(round(val; digits = 2)) μm     FSR = $(round(fsr; digits = 1)) cm⁻¹"
end

lines!(ax, νs, T, color = :steelblue, linewidth = 1.5)
text!(ax, 0.98, 0.95,
    text = info,
    space = :relative,
    align = (:right, :top),
    fontsize = 14,
)

fig[2, 1] = button_grid = GridLayout(tellheight = true)
for (i, L_val) in enumerate(L_presets)
    btn = Button(button_grid[1, i], label = "L = $(L_val) μm", tellwidth = false)
    on(btn.clicks) do _
        idx[] = i
    end
end

screen = display(fig)
isinteractive() || wait(screen)
fig
