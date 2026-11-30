# Shared computation for the paper figure set, with a file cache.
#
# Heavy pieces (thickness-broadened spectral time series, the broadband ideal
# spectrum) are computed once and serialized into paper/cache/*.jls; the
# fig*.jl scripts deserialize them. Delete paper/cache/ to force recomputation.
# Anything that recomputes broadened spectra must run threaded:
#
#   julia --project=/Users/garrek/Developer/TMM-simulations -t 8 --gcthreads=1 <script>
#
# (Julia 1.12 parallel-GC segfault under the allocation-heavy threaded sweep
# otherwise; see scripts/model.jl and REPORT.md Section 11.)
#
# Pipelines are copied verbatim from scripts/bystander_sigma.jl (estimated
# band set) and scripts/bystander_measured.jl (measured band set): window
# 4000-5100 cm-1 at 0.25 cm-1, sigma_L = 120 nm, 61-point thickness
# quadrature, scenario S1, probe designated as the ideal-cavity peak nearest
# 4600 cm-1 at t = 0. Running this file directly prints the recomputed
# kappa_app/kappa values next to the reference values from data/*.csv.

include(joinpath(@__DIR__, "..", "scripts", "model.jl"))

using Serialization

const PAPER_CACHE = joinpath(@__DIR__, "cache")
const DATADIR = joinpath(@__DIR__, "..", "data")

function cached(f, name)
    mkpath(PAPER_CACHE)
    p = joinpath(PAPER_CACHE, name * ".jls")
    isfile(p) && return deserialize(p)
    v = f()
    serialize(p, v)
    v
end

const SETUP = read_setup(joinpath(DATADIR, "cavity_setup.csv"))
const L_ON = SETUP["L_on_um"]
const L_OFF = SETUP["L_off_um"]
const A0_P = SETUP["A0"]
const FSR_ON = SETUP["FSR_on_cm1"]
const FSR_OFF = SETUP["FSR_off_cm1"]

const SIGMA_PAPER = 0.120
const NUS_W = collect(4000.0:0.25:5100.0)

# Band sets. "estimated" is the model.jl default (BANDS_DECAYING/BANDS_CONSTANT);
# "measured" is the literature-measured revision from scripts/bystander_measured.jl.
const DEC_MEAS = [
    (nu = 3390.0, gam = 40.0, amp = 290.0),
    (nu = 4400.0, gam = 30.0, amp = 36.0),
    (nu = 4500.0, gam = 30.0, amp = 36.0),
    (nu = 4485.0, gam = 30.0, amp = 60.0),
    (nu = 4715.0, gam = 35.0, amp = 70.0),
    (nu = 3340.0, gam = 250.0, amp = 24000.0),
    (nu = 4800.0, gam = 200.0, amp = 630.0),
]
const CON_MEAS = [
    (nu = 4413.0, gam = 40.0, amp = 380.0),
    (nu = 4441.0, gam = 40.0, amp = 420.0),
    (nu = 4221.0, gam = 45.0, amp = 280.0),
    (nu = 4065.0, gam = 30.0, amp = 215.0),
    (nu = 4590.0, gam = 25.0, amp = 25.0),
    (nu = 4650.0, gam = 25.0, amp = 25.0),
    (nu = 4680.0, gam = 25.0, amp = 25.0),
    (nu = 4335.0, gam = 40.0, amp = 290.0),
    (nu = 4260.0, gam = 40.0, amp = 290.0),
]
const DEC_EST = BANDS_DECAYING
const CON_EST = BANDS_CONSTANT

band_lists(setname) = setname == "measured" ? (DEC_MEAS, CON_MEAS) :
                      setname == "estimated" ? (DEC_EST, CON_EST) :
                      error("unknown band set $(setname)")

function osc_from_bands(x, A0v, dec, con)
    osc = [(nu = NU0C, gam = GAMMA, amp = A0v * (1 - x))]
    for b in dec
        push!(osc, (nu = b.nu, gam = b.gam, amp = b.amp * (1 - x)))
    end
    for b in con
        push!(osc, (nu = b.nu, gam = b.gam, amp = b.amp))
    end
    osc
end

# One cavity x band-set spectral time series: 31 run spectra (t = 0..30 min)
# plus the x = 1 calibration spectrum last, thickness-broadened, S1.
function band_series(setname, cavity)
    dec, con = band_lists(setname)
    L = cavity == "onres" ? L_ON : L_OFF
    fsr = cavity == "onres" ? FSR_ON : FSR_OFF
    au_w = material_nk(AU, NUS_W)
    zn_w = material_nk(ZNSE, NUS_W)
    xs_all = vcat([x_true(t) for t in TS], 1.0)
    osc(x) = osc_from_bands(x, A0_P, dec, con)
    ideal0 = transmittance_osc(NUS_W, osc(0.0), NBG0, L; au_nk = au_w, zn_nk = zn_w)
    nu_des = nearest_peak(find_refined(NUS_W, ideal0; min_prom = MIN_PROM), 4600.0).nu
    spectra = [broadened_transmittance_osc(NUS_W, osc(x), NBG0 + DNBG * x, L;
                                           sigma = SIGMA_PAPER, npts = 61,
                                           au_nk = au_w, zn_nk = zn_w)
               for x in xs_all]
    (nus = NUS_W, spectra = spectra, nu_des = nu_des, fsr = fsr, L = L)
end

series(setname, cavity) = cached(() -> band_series(setname, cavity),
                                 "series_$(setname)_$(cavity)")

# Raw-maximum (argmax) probe readout of a cached series; the readout that
# emulates the published "wavenumber maximum of the kth cavity mode" tracking.
argmax_readout(s) = argmax_probe(TS, s.nus, s.spectra, s.nu_des, s.fsr; dsub = 1.0)

# Per-step tracked positions implied by an argmax readout.
tracked_positions(rc) = rc.nu0 .- rc.x_app .* (rc.nu0 - rc.nu_inf)

# Figure 1 broadband data: ideal (unbroadened) on-resonance transmittance at
# t = 0 over 1200-5200 cm-1 with the full estimated-band medium, plus the
# mirror-free 10.6 um film absorbance of the same medium (molecular_spectra.jl
# convention: A10 = 4 pi nu k L / ln 10).
function fig1_data()
    cached("fig1_broadband") do
        nus = NUGRID
        oscs = oscillator_set(0.0, A0_P)
        T = transmittance_osc(nus, oscs, NBG0, L_ON)
        nk = medium_nk(nus, oscs, NBG0)
        A = 4pi .* nus .* nk.k .* 10.6e-4 ./ log(10)
        (nus = nus, T = T, A = A)
    end
end

# Film absorbance of one band group alone (for the Figure 3a band strip).
function group_absorbance(nus, bands)
    nk = medium_nk(nus, bands, NBG0)
    4pi .* nus .* nk.k .* 10.6e-4 ./ log(10)
end

# ---------------------------------------------------------------------------
# Run directly: populate every cache entry and verify the recomputed argmax
# readouts against the reference values in data/bystander_sigma.csv (estimated
# set) and data/bystander_measured.csv (measured set).
if abspath(PROGRAM_FILE) == @__FILE__
    t0 = time()
    refs = Dict{Tuple{String, String}, Float64}()
    for line in eachline(joinpath(DATADIR, "bystander_sigma.csv"))
        s = split(line, ',')
        length(s) == 9 && s[1] == "120.0" && s[5] == "c" && s[4] in ("onres", "offres") &&
            (refs[("estimated", String(s[4]))] = parse(Float64, s[9]))
    end
    for line in eachline(joinpath(DATADIR, "bystander_measured.csv"))
        s = split(line, ',')
        length(s) == 11 && s[1] == "measured" && s[3] == "c" && s[2] in ("onres", "offres") &&
            (refs[("measured", String(s[2]))] = parse(Float64, s[7]))
    end
    println("kappa_app/kappa, argmax readout, sigma_L = 120 nm, S1:")
    println(rpad("set", 12) * rpad("cavity", 9) * rpad("probe nu0", 11) *
            rpad("recomputed", 12) * "reference (CSV)")
    for setname in ("estimated", "measured"), cavity in ("onres", "offres")
        s = series(setname, cavity)
        rc = argmax_readout(s)
        ratio = rc.kappa_app / KAPPA_TRUE
        println(rpad(setname, 12) * rpad(cavity, 9) * rpad(round(rc.nu0, digits = 1), 11) *
                rpad(round(ratio, sigdigits = 5), 12) *
                string(get(refs, (setname, cavity), NaN)))
    end
    fig1_data()
    println("fig1 broadband cached; total $(round(time() - t0, digits = 1)) s")
end
