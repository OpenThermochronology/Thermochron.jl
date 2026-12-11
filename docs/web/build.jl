# The calculation of the example web pages: 
# a time-temperature inversion of thermochronometric data with Thermochron.jl, compiled to WebAssembly. 
# A page calls a function through its worker and draws what it is sent: 
#   `invert_varkinetics` (`varkinetics.html`, `build/thermochron-varkinetics.worker.mjs`), which also inverts for the diffusion and annealing kinetics (`MCMC_varkinetics`), and 
#   `invert` (`constkinetics.html`, `build/thermochron.worker.mjs`), which keeps them constant (`MCMC`). See README.md.
using StaticRuntime: StaticRuntime, @jsimport, compile_shlib
using Thermochron, Random, Statistics

## --- What the page is given (in ordinary Julia these print a summary)

@jsimport function progress(stage::Int, n::Int, nsteps::Int, ll::Float64)::Nothing
    println(stage == 1 ? "burn-in " : "collection ", n, "/", nsteps, ", log likelihood ", ll)
end
# `image` is the number of t-T paths through each point: 200 temperatures (from `Tmin` to `Tmax`) by 300 ages (from 0 to `tmax`)
@jsimport function frame(stage::Int, n::Int, nsteps::Int, image::Vector{Float64}, ll::Vector{Float64}, tmax::Float64, Tmin::Float64, Tmax::Float64)::Nothing
    println("image of ", sum(image), " counts")
end
# the figure of the paths of the whole collection, at the resolution of that of `examples/tTinversion.jl` (`nT` temperatures by `nt` ages, as `image` above): the page draws it when an inversion is done
@jsimport function figure(image::Vector{Float64}, nT::Int, nt::Int)::Nothing
    println("figure of ", nT, " x ", nt)
end
# what was measured and what the model gives for each datum, in the order that they were given: ages [Ma], or track
# lengths [um] (of c-axis projected lengths for tracks with an angle)
@jsimport function modelvalues(observed::Vector{Float64}, mean::Vector{Float64}, sigma::Vector{Float64})::Nothing
    println("model values ", mean)
end

# the posterior of one kinetic parameter of a kinetic model that the inversion varied: the number of the model, the kind of it, the first of the data that it is for and how many there are,
# the name of the parameter, and samples of it (at most a thousand of the steps)
@jsimport function kinetic(model::Int, kind::String, first::Int, count::Int, name::String, samples::Vector{Float64})::Nothing
    println(kind, ", ", name, ": ", count, " data, ", length(samples), " samples")
end

## --- Following the inversion

# at most this many of the log likelihoods are sent to be plotted
thin(ll) = ll[1:max(1, length(ll) ÷ 1000):end]

# draws the frames of a `LivePlot` on the page
struct PageFrame
    tmax::Float64
    Tmin::Float64
    Tmax::Float64
end
function (page::PageFrame)((; stage, n, nsteps, image, ll))
    frame(stage === :burnin ? 1 : 2, n, nsteps, vec(copy(image)), thin(ll), page.tmax, page.Tmin, page.Tmax)
    return nothing
end

const PROGRESS_EVERY = 250 # steps between the updates of the progress meter, or a tenth of a shorter run (each is a message of four numbers to the page, which is cheap next to a step)

struct PageCallback{L}
    live::L
end
function (c::PageCallback)(state)
    (; stage, n, nsteps, ll) = state
    n % min(PROGRESS_EVERY, max(1, nsteps ÷ 10)) == 0 && progress(stage === :burnin ? 1 : 2, n, nsteps, ll)
    c.live(state)
    return nothing
end

## --- The data

# the kinds of data, and the numbers that each datum is given by: its kind, crystallization age [Ma], halfwidth [um],
# value (He or fission track age [Ma], or track length [um]), the sigma of an age or the angle of a track [degrees],
# U238, Th232 and Sm147 [ppm], those of the matrix, and, of apatite fission tracks, dpar [um], F, Cl and OH [apfu] and
# rmr0 (`NaN` where not measured). Of the track lengths of zircons and monazites the numbers that follow the matrix are the length that the tracks
# start with [um] and its sigma (`NaN` for the ones that Thermochron has for the mineral). Of the He of another mineral they are D0 [cm^2/s] and Ea [kJ/mol], the log sigmas
# of each (`NaN`: Thermochron's) and the stopping power of the mineral for alpha particles (`NaN`: the average of the minerals that Thermochron has). Of the Ar of another mineral they are the same, but the K40 [ppm] and that of the matrix are where the U238 and its matrix are, and there is no stopping power
const ZIRCON_HE, APATITE_HE, APATITE_FT, TRACK_LENGTH, ORIENTED_TRACK_LENGTH = 0, 1, 2, 3, 4
const ZIRCON_FT, ZIRCON_TRACK_LENGTH, MONAZITE_FT, MONAZITE_TRACK_LENGTH = 5, 6, 7, 8
const SPHERICAL_HE, PLANAR_HE = 9, 10 # He of another mineral, in a sphere or a slab: its diffusion kinetics are given
const SPHERICAL_AR, PLANAR_AR = 11, 12 # Ar of any mineral, in a sphere or a slab: its diffusion kinetics are given, and the K40 [ppm] and that of the matrix are where the U238 and its matrix are
const NUMBERS = 16

# (concrete types, with the type of the arrays that they hold, so that compiled code knows what a chronometer can be)
const V = Vector{Float64}
const Chron = Union{ZirconHe{Float64,V}, ApatiteHe{Float64,V}, ApatiteFT{Float64,V}, ApatiteTrackLength{Float64,V}, ApatiteTrackLengthOriented{Float64,V},
    ZirconFT{Float64,V}, ZirconTrackLength{Float64,V}, MonaziteFT{Float64,V}, MonaziteTrackLength{Float64,V}, SphericalHe{Float64,V},
    PlanarHe{Float64,V}, SphericalAr{Float64,V}, PlanarAr{Float64,V}}
const DamageModel = Union{ZRDAAM{Float64}, RDAAM{Float64}, Ketcham1999FC{Float64}, Yamada2007PC{Float64}, Jones2021FA{Float64}, Diffusivity{Float64}}

# The He and Ar of a mineral that Thermochron does not have, in a sphere or a slab (`C`), and its diffusion kinetics. The log sigmas and the stopping power, where they were not given (`NaN`): what Thermochron has
# by default, and the mean of the stopping powers of its minerals, as `alphastoppingpower` has for a mineral that it does not know.
orelse(x, default) = isnan(x) ? default : x
function generic_he(::Type{C}, data::Ptr{Float64}, i::Int, steps::Vector{Float64}) where {C}
    value(j) = unsafe_load(data, NUMBERS * (i - 1) + j)
    return C(; r=value(3), dr=1.0, age=value(4), age_sigma=value(5), stoppingpower=orelse(value(16), 1.189),
        U238=value(6), Th232=value(7), Sm147=value(8), U238_matrix=value(9), Th232_matrix=value(10), Sm147_matrix=value(11), agesteps=steps)
end
function generic_ar(::Type{C}, data::Ptr{Float64}, i::Int, steps::Vector{Float64}) where {C}
    value(j) = unsafe_load(data, NUMBERS * (i - 1) + j)
    return C(; r=value(3), dr=1.0, age=value(4), age_sigma=value(5), K40=value(6), K40_matrix=value(9), agesteps=steps)
end
function generic_diffusivity(data::Ptr{Float64}, i::Int)
    value(j) = unsafe_load(data, NUMBERS * (i - 1) + j)
    return Diffusivity(; D0=value(12), D0_logsigma=orelse(value(14), log(2) / 2), Ea=value(13), Ea_logsigma=orelse(value(15), log(2) / 4))
end

# The chronometers of the data, and their damage-annealing models
function chronometers_of(data::Ptr{Float64}, ndata::Int, agesteps::Vector{Float64})
    value(i, j) = unsafe_load(data, NUMBERS * (i - 1) + j)
    chrons = Chron[]
    damodels = DamageModel[]
    # (tracks of the same kinetics and age share their work arrays, so that their annealing is calculated once)
    shared = Dict{UInt64, NTuple{3, Vector{Float64}}}()
    for i in 1:ndata
        kind = Int(value(i, 1))
        steps = agesteps[argmin(abs.(agesteps .- value(i, 2))):end]
        dpar, F, Cl, OH, rmr0 = value(i, 12), value(i, 13), value(i, 14), value(i, 15), value(i, 16)
        if kind == ZIRCON_HE || kind == APATITE_HE
            kwargs = (; r=value(i, 3), dr=1.0, age=value(i, 4), age_sigma=value(i, 5), U238=value(i, 6), Th232=value(i, 7),
                Sm147=value(i, 8), U238_matrix=value(i, 9), Th232_matrix=value(i, 10), Sm147_matrix=value(i, 11), agesteps=steps)
            if kind == ZIRCON_HE
                push!(chrons, ZirconHe(; kwargs...))
                push!(damodels, ZRDAAM())
            else
                push!(chrons, ApatiteHe(; kwargs...))
                push!(damodels, RDAAM())
            end
        elseif kind == APATITE_FT
            push!(chrons, ApatiteFT(; age=value(i, 4), age_sigma=value(i, 5), dpar, F, Cl, OH, rmr0, agesteps=steps))
            push!(damodels, Ketcham1999FC())
        elseif kind == SPHERICAL_HE
            push!(chrons, generic_he(SphericalHe, data, i, steps))
            push!(damodels, generic_diffusivity(data, i))
        elseif kind == PLANAR_HE
            push!(chrons, generic_he(PlanarHe, data, i, steps))
            push!(damodels, generic_diffusivity(data, i))
        elseif kind == SPHERICAL_AR
            push!(chrons, generic_ar(SphericalAr, data, i, steps))
            push!(damodels, generic_diffusivity(data, i))
        elseif kind == PLANAR_AR
            push!(chrons, generic_ar(PlanarAr, data, i, steps))
            push!(damodels, generic_diffusivity(data, i))
        elseif kind == ZIRCON_FT
            push!(chrons, ZirconFT(; age=value(i, 4), age_sigma=value(i, 5), agesteps=steps))
            push!(damodels, Yamada2007PC())
        elseif kind == MONAZITE_FT
            push!(chrons, MonaziteFT(; age=value(i, 4), age_sigma=value(i, 5), agesteps=steps))
            push!(damodels, Jones2021FA())
        elseif kind == ZIRCON_TRACK_LENGTH || kind == MONAZITE_TRACK_LENGTH
            l0, l0_sigma = value(i, 12), value(i, 13)
            r, pr, calc = get!(() -> (zeros(length(steps)), zeros(length(steps)), zeros(2)), shared, hash((kind, l0, l0_sigma, length(steps))))
            if kind == ZIRCON_TRACK_LENGTH
                push!(chrons, ZirconTrackLength(; length=value(i, 4), l0, l0_sigma, agesteps=steps, r, pr, calc))
                push!(damodels, Yamada2007PC())
            else
                push!(chrons, MonaziteTrackLength(; length=value(i, 4), l0, l0_sigma, agesteps=steps, r, pr, calc))
                push!(damodels, Jones2021FA())
            end
        else
            oriented = kind == ORIENTED_TRACK_LENGTH
            l0, l0_sigma, rmr = Thermochron.parseaftparams(; l0=NaN, l0_sigma=NaN, dpar, F, Cl, OH, rmr0, oriented)
            r, pr, calc = get!(() -> (zeros(length(steps)), zeros(length(steps)), zeros(2)), shared,
                hash((oriented, l0, l0_sigma, rmr, length(steps))))
            if oriented
                push!(chrons, ApatiteTrackLengthOriented(; length=value(i, 4), angle=value(i, 5), l0, l0_sigma, rmr0=rmr, agesteps=steps, r, pr, calc))
                push!(damodels, Ketcham1999FC())
            else
                push!(chrons, ApatiteTrackLength(; length=value(i, 4), l0, l0_sigma, rmr0=rmr, agesteps=steps, r, pr, calc))
                push!(damodels, Ketcham1999FC(:unoriented))
            end
        end
    end
    return chrons, damodels
end

## --- The inversion

# What the inversions have in common: the chronometers and the kinetic models that they have (a model for each of them: the ones that are equal are one, to an inversion of the kinetics), the parameters, the boundary conditions and the constraints.
# `data` has the numbers above for each of `ndata` measurements.
# `boxes` has four numbers for each of `nboxes` constraints that every t-T path has to pass through: the youngest and
# oldest age [Ma] and the lowest and highest temperature [C]. The temperature of the present is between `now_lo` and
# `now_hi`, and that of the start (the oldest crystallization age) between `start_lo` and `start_hi`.
function setup(data::Ptr{Float64}, ndata::Int, boxes::Ptr{Float64}, nboxes::Int,
        now_lo::Float64, now_hi::Float64, start_lo::Float64, start_hi::Float64,
        burnin::Int, nsteps::Int, resolution::Int)
    value(i, j) = unsafe_load(data, NUMBERS * (i - 1) + j)
    box(i, j) = unsafe_load(boxes, 4 * (i - 1) + j)

    # Time discretization, up to the oldest crystallization age
    oldest = maximum([value(i, 2) for i in 1:ndata])
    dt = round(oldest / resolution, sigdigits=2)
    tinit = ceil(oldest / dt) * dt
    agesteps = collect(tinit-dt/2:-dt:0)

    chrons, damodels = chronometers_of(data, ndata, agesteps)

    # Model uncertainty: 2.5% of the age, increased by the dispersion of the He ages of each mineral with eU (that of a
    # track length is calculated by the model)
    σcalc = [0.025 * value(i, 4) for i in 1:ndata]
    count(c -> c isa ZirconHe, chrons) > 1 && empiricaluncertainty!(σcalc, chrons, ZirconHe, sigma_eU=100, sigma_offset=10)
    count(c -> c isa ApatiteHe, chrons) > 1 && empiricaluncertainty!(σcalc, chrons, ApatiteHe, sigma_eU=10, sigma_offset=10)

    params = (; burnin, nsteps, dr=1.0, dTmax=25.0, agesteps, minpoints=15, maxpoints=50, dynamicjumping=true,
        T0annealing=5, σcalc)
    boundary = Boundary(agepoints=[0.0, tinit], T₀=[now_lo, start_hi], ΔT=[now_hi - now_lo, start_lo - start_hi],
        tboundary=:reflecting, Tboundary=:reflecting)
    constraint = Constraint(
        agedist=[Uniform(box(i, 1), box(i, 2)) for i in 1:nboxes],
        Tdist=[Uniform(box(i, 3), box(i, 4)) for i in 1:nboxes],
    )
    live = LivePlot(PageFrame(tinit, now_lo, start_hi); maxplots=256)
    return (; chrons, damodels, params, boundary, constraint, callback=PageCallback(live), tinit, now_lo, start_hi, nsteps)
end

const FIGURE_T, FIGURE_t = 1200, 1800 # the size of the image of the figure, as that of `examples/tTinversion.jl`

# What the page is given when an inversion is done: the paths of the whole collection, and the model values. The mean of the log likelihoods is the result
function finish(s, tT)
    image, _, _ = image_from_paths!(zeros(200, 300), tT.tpointdist, tT.Tpointdist; xrange=s.boundary.agepoints, yrange=s.boundary.T₀)
    frame(3, s.nsteps, s.nsteps, vec(image), thin(tT.lldist), s.tinit, s.now_lo, s.start_hi)
    large, _, _ = image_from_paths!(zeros(FIGURE_T, FIGURE_t), tT.tpointdist, tT.Tpointdist; xrange=s.boundary.agepoints, yrange=s.boundary.T₀)
    figure(vec(large), FIGURE_T, FIGURE_t)
    n = length(s.chrons)
    modelvalues([Float64(Thermochron.value(c)) for c in s.chrons], [mean(view(tT.resultdist, i, :)) for i in 1:n], [std(view(tT.resultdist, i, :)) for i in 1:n])
    return mean(tT.lldist)
end

# The inversion with the kinetics constant
function invert(data::Ptr{Float64}, ndata::Int, boxes::Ptr{Float64}, nboxes::Int,
        now_lo::Float64, now_hi::Float64, start_lo::Float64, start_hi::Float64,
        burnin::Int, nsteps::Int, resolution::Int, seed::Int)
    s = setup(data, ndata, boxes, nboxes, now_lo, now_hi, start_lo, start_hi, burnin, nsteps, resolution)
    Random.seed!(seed)
    tT = MCMC(s.chrons, s.damodels, s.params, s.boundary, s.constraint, DetailInterval(); callback=s.callback)
    return finish(s, tT)
end

# the first of the data that a kinetic model is for, and how many they are (a loop: `count(==(dm), ...)` has the type of the model, which is one of a few, in the type of its function)
function first_and_count(dm, damodels)
    first_datum, n = 0, 0
    for i in eachindex(damodels)
        if damodels[i] == dm
            first_datum == 0 && (first_datum = i)
            n += 1
        end
    end
    return first_datum, n
end

# The posteriors of the parameters of the kinetic models that were varied, as the page is given them: for each model (those that are equal were one) of the kinds that have parameters
# that the inversion moves. The first of the data that a model is for, and how many data it is for, say which they are
# (the models that are equal are one, whatever the geometry of the data that they are for: the label has the kind of data)
kinetic_label(::Union{SphericalHe, PlanarHe}) = "other He"
kinetic_label(::Union{SphericalAr, PlanarAr}) = "Ar"
kinetic_label(::Any) = "other"
function report_kinetics(kinetics, chrons, damodels)
    dmdist = kinetics.dmdist
    models = unique(damodels)
    steps = 1:max(1, size(dmdist, 2) ÷ 1000):size(dmdist, 2)
    for u in axes(dmdist, 1)
        dm = models[u]
        first_datum, n = first_and_count(dm, damodels)
        if dm isa ZRDAAM
            kinetic(u, "zircon, ZRDAAM", first_datum, n, "Ea_z [kJ/mol]", [(dmdist[u, j]::ZRDAAM).Ea_z for j in steps])
            kinetic(u, "zircon, ZRDAAM", first_datum, n, "log10 D0_z [cm²/s]", [log10((dmdist[u, j]::ZRDAAM).D0_z) for j in steps])
            kinetic(u, "zircon, ZRDAAM", first_datum, n, "Ea_N17 [kJ/mol]", [(dmdist[u, j]::ZRDAAM).Ea_N17 for j in steps])
            kinetic(u, "zircon, ZRDAAM", first_datum, n, "log10 D0_N17 [cm²/s]", [log10((dmdist[u, j]::ZRDAAM).D0_N17) for j in steps])
            kinetic(u, "zircon, ZRDAAM", first_datum, n, "rmin", [(dmdist[u, j]::ZRDAAM).rmin for j in steps])
        elseif dm isa RDAAM
            kinetic(u, "apatite, RDAAM", first_datum, n, "Ea_L [kJ/mol]", [(dmdist[u, j]::RDAAM).Ea_L for j in steps])
            kinetic(u, "apatite, RDAAM", first_datum, n, "log10 D0_L [cm²/s]", [log10((dmdist[u, j]::RDAAM).D0_L) for j in steps])
            kinetic(u, "apatite, RDAAM", first_datum, n, "Ea_trap [kJ/mol]", [(dmdist[u, j]::RDAAM).Ea_trap for j in steps])
            kinetic(u, "apatite, RDAAM", first_datum, n, "rmr0", [(dmdist[u, j]::RDAAM).rmr0 for j in steps])
        elseif dm isa Diffusivity
            label = string(kinetic_label(chrons[first_datum]), ", one domain")
            kinetic(u, label, first_datum, n, "Ea [kJ/mol]", [(dmdist[u, j]::Diffusivity).Ea for j in steps])
            kinetic(u, label, first_datum, n, "log10 D0 [cm²/s]", [log10((dmdist[u, j]::Diffusivity).D0) for j in steps])
        end
    end
    return nothing
end

# The inversion with the kinetics varied: the diffusion kinetics of the He ages (and the damage that they depend on) are inverted for too, with the uncertainties that their models have
function invert_varkinetics(data::Ptr{Float64}, ndata::Int, boxes::Ptr{Float64}, nboxes::Int,
        now_lo::Float64, now_hi::Float64, start_lo::Float64, start_hi::Float64,
        burnin::Int, nsteps::Int, resolution::Int, seed::Int)
    s = setup(data, ndata, boxes, nboxes, now_lo, now_hi, start_lo, start_hi, burnin, nsteps, resolution)
    Random.seed!(seed)
    result = MCMC_varkinetics(s.chrons, s.damodels, s.params, s.boundary, s.constraint, DetailInterval(); callback=s.callback)
    tT, kinetics = result
    ll = finish(s, tT)
    report_kinetics(kinetics, s.chrons, s.damodels)
    return ll
end

## --- Compile

const EXAMPLES = ("minnesota.csv", "manitoba.csv")

# Writes the WebAssembly to `build/` in this folder, or, given a folder, the whole pages to that one. One library for each page (each has only the code that it uses)
if abspath(PROGRAM_FILE) == @__FILE__
    site = isempty(ARGS) ? (@__DIR__) : mkpath(abspath(only(ARGS)))
    if site != @__DIR__
        for file in ("constkinetics.html", "varkinetics.html", "page.js")
            cp(joinpath(@__DIR__, file), joinpath(site, file); force=true)
        end
    end
    # the example data are those of Thermochron's own examples, which the pages fetch from the folder that they are in (not kept in two places)
    for file in EXAMPLES
        cp(joinpath(@__DIR__, "..", "..", "examples", "exampledata", file), joinpath(site, file); force=true)
    end
    build = joinpath(site, "build")
    types = (Ptr{Float64}, Int, Ptr{Float64}, Int, Float64, Float64, Float64, Float64, Int, Int, Int, Int)
    for (f, name) in ((invert, "thermochron"), (invert_varkinetics, "thermochron-varkinetics"))
        wasm = compile_shlib([(f, types)], build, name; target="wasm64-unknown-unknown")
        rm(joinpath(build, name * ".o"); force=true)   # (not part of the page)
        println(wasm, ": ", filesize(wasm), " bytes")
    end
end
