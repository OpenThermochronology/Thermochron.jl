## --- Concrete types for fission track annealing models

"""
```julia
Yamada2007PC(
    c0p = -63.37     # Yamada et al. 2007 zircon
    c1p = 0.212      # Yamada et al. 2007 zircon
    bp = 43.00       # Yamada et al. 2007 zircon
)
```
Parallel Curvilinear zircon annealing model of Yamada, 2007 
(doi: 10.1016/j.chemgeo.2006.09.002)
"""
Base.@kwdef struct Yamada2007PC{T<:AbstractFloat} <: ZirconAnnealingModel{T} 
    c0p::T = -63.37 - 0.212log(3600) # Yamada et al. 2007 zircon, converted from log(h) to log(s)
    c1p::T = 0.212      # Yamada et al. 2007 zircon
    bp::T = 43.00       # Yamada et al. 2007 zircon
end

"""
```julia
Guenthner2013FC(
    C0 = 6.24534         # Guenthner et al. 2013 re-fit of Yamada et al. 2007 zircon
    C1 = -0.11977        # Guenthner et al. 2013 re-fit of Yamada et al. 2007 zircon
    C2 = -314.93688      # Guenthner et al. 2013 re-fit of Yamada et al. 2007 zircon
    C3 = -14.2868        # Guenthner et al. 2013 re-fit of Yamada et al. 2007 zircon
    alpha = -0.057206897 # Guenthner et al. 2013 re-fit of Yamada et al. 2007 zircon
)
```
Fanning Curvilinear zircon annealing model with simplified Box-Cox transform 
from Guenthner et al. 2013 (doi: 10.2475/03.2013.01)
"""
Base.@kwdef struct Guenthner2013FC{T<:AbstractFloat} <: FanningCurvilinearZircon{T} 
    C0::T = 6.24534         # Guenthner et al. 2013 re-fit of Yamada et al. 2007 zircon
    C1::T = -0.11977        # Guenthner et al. 2013 re-fit of Yamada et al. 2007 zircon
    C2::T = -314.93688      # Guenthner et al. 2013 re-fit of Yamada et al. 2007 zircon
    C3::T = -14.2868        # Guenthner et al. 2013 re-fit of Yamada et al. 2007 zircon
    alpha::T = -0.057206897 # Guenthner et al. 2013 re-fit of Yamada et al. 2007 zircon
end

"""
```julia
Ketcham1999FC(
    C0::T = -19.844     # "Simultaneous fit" from Ketcham et al. 1999 apatite
    C1::T = 0.38951     # "Simultaneous fit" from Ketcham et al. 1999 apatite
    C2::T = -51.253     # "Simultaneous fit" from Ketcham et al. 1999 apatite
    C3::T = -7.6423     # "Simultaneous fit" from Ketcham et al. 1999 apatite
    alpha::T = -0.12327 # Box-Cox transform parameter
    beta::T = -11.988   # Box-Cox transform parameter
)
```
C-axis projected Fanning Curvilinear apatite annealing model from Ketcham, 1999 (doi: 10.2138/am-1999-0903)
"""
Base.@kwdef struct Ketcham1999FC{T<:AbstractFloat} <: FanningCurvilinearApatite{T} 
    C0::T = -19.844     # "Simultaneous fit" from Ketcham et al. 1999 apatite, c-axis projected model
    C1::T = 0.38951     # "Simultaneous fit" from Ketcham et al. 1999 apatite, c-axis projected model
    C2::T = -51.253     # "Simultaneous fit" from Ketcham et al. 1999 apatite, c-axis projected model
    C3::T = -7.6423     # "Simultaneous fit" from Ketcham et al. 1999 apatite, c-axis projected model
    alpha::T = -0.12327 # Box-Cox transform parameter, c-axis projected model
    beta::T = -11.988   # Box-Cox transform parameter, c-axis projected model
end
function Ketcham1999FC(s::Symbol)
    if s === :oriented || s === :c_axis_projected
        Ketcham1999FC()
    elseif s === :unoriented || s === :unprojected
        Ketcham1999FC(
            C0 = -26.039,     # "Simultaneous fit" from Ketcham et al. 1999 apatite
            C1 = 0.53168,     # "Simultaneous fit" from Ketcham et al. 1999 apatite
            C2 = -62.319,     # "Simultaneous fit" from Ketcham et al. 1999 apatite
            C3 = -7.8935,     # "Simultaneous fit" from Ketcham et al. 1999 apatite
            alpha = -0.20196, # Box-Cox transform parameter
            beta = -7.4224,   # Box-Cox transform parameter
        )
    else
        error("unsupported option :$s, use :c_axis_projected or :unprojected (alternatively :oriented or :unoriented)")
    end
end

"""
```julia
Ketcham2007FC(
    C0 = 0.39528     # "Simultaneous fit" from Ketcham et al. 2007 apatite
    C1 = 0.01073     # "Simultaneous fit" from Ketcham et al. 2007 apatite
    C2 = -65.12969   # "Simultaneous fit" from Ketcham et al. 2007 apatite
    C3 = -7.91715    # "Simultaneous fit" from Ketcham et al. 2007 apatite
    alpha = 0.04672  # "Simultaneous fit" from Ketcham et al. 2007 apatite
)
```
Fanning Curvilinear apatite annealing model with simplified Box-Cox transform 
from Ketcham, 2007 (doi: 10.2138/am.2007.2281)
"""
Base.@kwdef struct Ketcham2007FC{T<:AbstractFloat} <: FanningCurvilinearApatite{T} 
    C0::T = 0.39528     # "Simultaneous fit" from Ketcham et al. 2007 apatite
    C1::T = 0.01073     # "Simultaneous fit" from Ketcham et al. 2007 apatite
    C2::T = -65.12969   # "Simultaneous fit" from Ketcham et al. 2007 apatite
    C3::T = -7.91715    # "Simultaneous fit" from Ketcham et al. 2007 apatite
    alpha::T = 0.04672  # "Simultaneous fit" from Ketcham et al. 2007 apatite
end

"""
```julia
Jones2021FA(
    C0 = 1.374           # Annealing parameter
    C1 = -4.192812e-5    # Annealing parameter
    C2 = -22.70885029    # Annealing parameter
    C3 = 0.0             # Annealing parameter
)
```
Parallel Arrhenius monazite annealing model modified from
Jones et al., 2021 (doi: 10.5194/gchron-3-89-2021)
"""
Base.@kwdef struct Jones2021FA{T<:AbstractFloat} <: MonaziteAnnealingModel{T} 
    C0::T = 1.374           # Annealing parameter
    C1::T = -4.192812e-5    # Annealing parameter
    C2::T = -22.70885029    # Annealing parameter
    C3::T = 0.0             # Annealing parameter
end

## --- Fission track functions

# Fanning Curvilinear
function equivalenttime(t::Number, TK::Number, Teq::Number, am::FanningCurvilinear)
    exp(am.C2 + (log(t*SEC_MYR)-am.C2)*(log(1/Teq)-am.C3)/(log(1/TK)-am.C3))/SEC_MYR
end
# Fanning Linear (Fanning Arrhenius)
function equivalenttime(t::Number, TK::Number, Teq::Number, am::Jones2021FA)
    exp(am.C2 + (log(t*SEC_MYR)-am.C2)*((1/Teq)-am.C3)/((1/TK)-am.C3))/SEC_MYR
end
# Parallel Curvilinear
function equivalenttime(t::Number, TK::Number, Teq::Number, am::Yamada2007PC)
    exp(am.bp*log(1/Teq) + (log(t*SEC_MYR) - am.bp*log(1/TK)))/SEC_MYR
end

"""
```julia
reltracklength(t, TK, am::AnnealingModel) 
```
Calculate the relative track length `r` (equal to `l/l₀`) expected after 
isothermal heating at `T` C for `t` Myr and annealing parameters `am`. 
    
Possible annealing model types and the references for t he equations 
which they respetively implement include 
  `Ketcham1999FC`       Fanning Curvilinear apatite model of Ketcham et al. 1999 (doi: 10.2138/am-1999-0903)
  `Ketcham2007FC`       Fanning Curvilinear apatite model of Ketcham et al. 2007 (doi: 10.2138/am.2007.2281)
  `Yamada2007PC`        Parallel Curvilinear zircon model of Yamada et al. 2007 (doi: 10.1016/j.chemgeo.2006.09.002)

See also: `reltrackdensity`.
"""
# Fanning Curvilinear, Box-Cox
function reltracklength(t::Number, TK::Number, am::Ketcham1999FC{F}) where {F<:AbstractFloat}
    g = am.C0 + am.C1*(log(t*SEC_MYR)-am.C2)/(log(1/TK)-am.C3)
    (1-am.beta * max(g*am.alpha+1, zero(F))^(1/am.alpha))^(1/am.beta)
end
# Fanning Curvilinear, simplified Box-Cox
function reltracklength(t::Number, TK::Number, am::Union{Ketcham2007FC, Guenthner2013FC})
    g = am.C0 + am.C1*(log(t*SEC_MYR)-am.C2)/(log(1/TK)-am.C3)
    1/(g^(1/am.alpha) + 1)
end
# Fanning Linear (Fanning Arrhenius), no Box-Cox
function reltracklength(t::Number, TK::Number, am::Jones2021FA{F}) where {F<:AbstractFloat}
    g = am.C0 + am.C1*(log(t*SEC_MYR)-am.C2)/((1/TK)-am.C3)
    max(min(g, one(F)), zero(F))
end
# Parallel Curvilinear, no Box-Cox
function reltracklength(t::Number, TK::Number, am::Yamada2007PC)
    exp(-exp(am.c0p + am.c1p*(log(t*SEC_MYR) - am.bp*log(1/TK))))
end


"""
```julia
reltrackdensity(t, TK, am::AnnealingModel)
```
Calculate the relative track density `ρ` corresponding to a given 
relative track length `r` 

Follows the relations of Ketcham et al. (2000), equations 7a and 7b 
for apatite and Tagami et al. (1999) for zircon

See also: `reltracklength`.
"""
reltrackdensity(t::Number, TK::Number, am::ZirconAnnealingModel) = reltrackdensityzrn(reltracklength(t, TK, am))
reltrackdensity(t::Number, TK::Number, am::MonaziteAnnealingModel) = reltrackdensitymnz(reltracklength(t, TK, am))
reltrackdensity(t::Number, TK::Number, am::ApatiteAnnealingModel) = reltrackdensityap(reltracklength(t, TK, am))
function reltrackdensityzrn(r::T) where {T<:Number}
    Tf = float(T)
    if r < 0.2
        zero(Tf)
    elseif r < 1
        Tf(1.25)*(r-Tf(0.2))
    else
        one(Tf)
    end
end
function reltrackdensitymnz(r::T) where {T<:Number}
    Tf = float(T)
    if r < 0.5
        zero(Tf)
    elseif r < 1
        Tf(2)*(r-Tf(0.5))
    else
        one(Tf)
    end
end
function reltrackdensityap(r::T) where {T<:Number}
    Tf = float(T)
    if r < 0.5274435106696789
        zero(Tf)
    elseif r < 0.765
        Tf(9.205)*r^2 - Tf(9.157)*r + Tf(2.269)
    elseif r < 1
        Tf(1.6)*r-Tf(0.6)
    else
        one(Tf)
    end
end

ellipse(x, lc) = @. sqrt(abs((1 - x^2/lc^2)*( 1.632*lc - 10.879)^2))
alrline(x, θalr) = @. (0.1035*θalr - 2.250) + x * tan(deg2rad(θalr))

# The value of `p`, from a first guess, at which `residual(p)` is zero (or else is smallest in size), by Levenberg-Marquardt
# iteration with one parameter. (Written here, rather than with `LsqFit`, so that it can be statically compiled)
function fit_parameter(residual::F, p::Float64) where {F}
    λ = 10.0
    r = residual(p)
    for _ in 1:200
        h = 6.0e-6 * max(abs(p), 1.0)
        J = (residual(p + h) - residual(p - h)) / 2h
        δ = -J * r / (J^2 * (1 + λ))
        isfinite(δ) || break
        rnew = residual(p + δ)
        if abs(rnew) < abs(r)
            p, r, λ = p + δ, rnew, λ / 10
        else
            λ *= 10
        end
        (abs(δ) <= 1e-12 * abs(p) || λ > 1e16) && break
    end
    return p
end

"""
```julia
lcmod(l, θ)
```
Calculate the model c-axis equivalent length ("lc,mod") given a measured
"confined" fission track length `l` [microns] and angle from the c-axis 
`θ` [degrees] following the approach of Donelick et al. 1999 
(doi: 10.2138/am-1999-0902) 
"""
lcmod(x::ApatiteTrackLengthOriented) = x.lcmod
function lcmod(l, θ)
    θrad = deg2rad(θ)
    x = l*cos(θrad)
    y = l*sin(θrad)
    
    lcm = fit_parameter(lc -> ellipse(x, lc) - y, Float64(l))
    # Return if we're above the minimum length for ALR
    lcm > 12.96 && return lcm

    # Return if we're below the minimum angle for ALR
    θalr = 0.304 * exp(0.439*lcm)
    θ < θalr && return lcm
 
    # Otherwise, fit to a linear segment for ALR
    θfit = fit_parameter(θ -> alrline(x, θ) - y, θalr)

    lcm = log(θfit/0.304)/0.439
    return lcm
end
export lcmod

"""
```julia
apatite_rmr0model(F, Cl, OH, Mn=0, Fe=0, others=0)
```
Calculate rmr₀ as a function of composition (specified in terms of
atoms per fomula unit, or APFU) for "multikinetic" apatite fission 
track thermochronology.

Implements equation 11 from Ketcham et al. 2007 
(doi: 10.2138/am.2007.2281)
```
rmr₀ = (-0.0495 -0.0348F +0.3528|Cl - 1| +0.0701|OH - 1| 
        -0.8592Mn -1.2252Fe -0.1721Others)^0.1433
```
"""
function apatite_rmr0model(F, Cl, OH, Mn=0, Fe=0, others=0)
    @assert F+Cl+OH ≈ 2 "F, Cl, and OH should sum to 2"
    h = (- 0.0348F + 0.3528abs(Cl - 1) + 0.0701abs(OH - 1) +
         - 0.8592Mn - 1.2252Fe - 0.1721others -0.0495      )
    return clamp(h, 0, 1)^0.1433
end
export apatite_rmr0model

"""
```julia
apatite_rmr0fromcl(Cl)
```
Calculate `rmr₀` as a function of chlorine content `Cl` [APFU] for 
"multikinetic" apatite fission track following the relation (Fig. 7a) 
of Ketcham et al. 1999 (doi: 10.2138/am-1999-0903)
```
rmr₀ = 1 - exp(2.107(1 - abs(Cl - 1)) - 1.834)
```
"""
apatite_rmr0fromcl(Cl) = clamp(1 - exp(2.107*(1 - abs(Cl - 1)) - 1.834), 0, 1)
export apatite_rmr0fromcl

"""
```julia
apatite_rmr0fromdpar(dpar)
```
Calculate `rmr₀` as a function of `dpar` for "multikinetic" apatite 
fission track following the relation (Fig. 7b) of Ketcham et al. 1999
(doi: 10.2138/am-1999-0903)
```
rmr₀ = 1 - exp(0.647(dpar-1.75) - 1.834)
```
"""
apatite_rmr0fromdpar(dpar) = clamp(1 - exp(0.647(dpar-1.75) - 1.834), 0, 1)
export apatite_rmr0fromdpar

"""
```julia
apatite_dparfromrmr0(rmr₀)
```
Calculate `dpar` as a function of `rmr₀` for "multikinetic" apatite 
fission track following the relation (Fig. 7b) of Ketcham et al. 1999
(doi: 10.2138/am-1999-0903)
```
dpar = (log(1 - rmr₀) + 1.834)/0.647 + 1.75
```
"""
apatite_dparfromrmr0(rmr₀) = clamp((log(1 - rmr₀) + 1.834)/0.647 + 1.75, 0, 5)
export apatite_dparfromrmr0


"""
```julia
l0 = apatite_l0fromdpar(dpar)
```
Calculate `l0` as a function of `dpar` for "multikinetic" apatite 
fission track following the relation (equation 1) of Carlson et al. 1999
(doi: 10.2138/am-1999-0901), that is

``l_{0,m} = 15.63 + 0.283*D_{par}``

The results may be used along with a constant uncertainty of 0.1367 based on the scatter around the 
appropriate line in Figure 1 of Carlson et al. 1999.
"""
apatite_l0fromdpar(dpar) = 15.63 + 0.283*dpar
export apatite_l0fromdpar

"""
```julia
l0 = apatite_l0modfromdpar(dpar)
```
Calculate c-axis-projected `l0` as a function of `dpar` for "multikinetic" apatite 
fission track following the relation (equation 2) of Carlson et al. 1999
(doi: 10.2138/am-1999-0901), that is

``l_{0,c,mod} = 16.10 + 0.205*D_{par}``

The results may be used along with a constant uncertainty of 0.1311 based on the scatter around the 
appropriate line in Figure 1 of Carlson et al. 1999.
"""
apatite_l0modfromdpar(dpar) = 16.10 + 0.205*dpar
export apatite_l0modfromdpar

## --- Track length conversion for "multikinetic" fission track

function rlr(rmr::T, rmr₀::T, kappa=1.04-rmr₀) where {T<:AbstractFloat}
    if rmr < rmr₀
        zero(T)
    elseif rmr₀ == 0
        rmr
    else
        ((rmr-rmr₀)/(1-rmr₀))^min(kappa, one(T))
    end
end

## --- Calculate fission track ages (accounting for decay) from normalized counts (i.e. counts/(counts-per-Ma at t0))

calc_ft(t) = (exp(λ238U*t)-1)/λ238U
calc_dftdt(t) = exp(λ238U*t)
function newton_ft_age(ftobs::T; iterations::Int=16) where {T<:Number}
    Tf = float(T)
    ftage = one(Tf)
    for _ in 1:iterations
        ∂ft∂t = calc_dftdt(ftage) # Calculate derivative
        ftage += (ftobs - calc_ft(ftage))/∂ft∂t # Move towards zero
    end
    return max(ftage, zero(Tf))
end

"""
```julia
modelage(mineral::ZirconFT, Tsteps, am::ZirconAnnealingModel)
modelage(mineral::MonaziteFT, Tsteps, am::MonaziteAnnealingModel)
modelage(mineral::ApatiteFT, Tsteps, am::ApatiteAnnealingModel)
```
Calculate the precdicted fission track age of an apatite that has experienced a given 
t-T path (specified by `mineral.tsteps` for time and `Tsteps` for temperature), at a
time resolution determined by `mineral.tsteps` given annealing model parameters `am`.

Possible annealing model types and the references for the equations 
which they respetively implement include 
  `Ketcham1999FC`       Fanning Curvilinear apatite model of Ketcham et al. 1999 (doi: 10.2138/am-1999-0903)
  `Ketcham2007FC`       Fanning Curvilinear apatite model of Ketcham et al. 2007 (doi: 10.2138/am.2007.2281)
  `Yamada2007PC`        Parallel Curvilinear zircon model of Yamada et al. 2007 (doi: 10.1016/j.chemgeo.2006.09.002)
  `Guenthner2013FC`     Fanning Curvilinear zircon model of Guenthner et al. 2013 (doi: 10.2475/03.2013.01)
  `Jones2021FA`         Fanning Arrhenius (Fanning Linear) model adapted from Jones et al. 2021 (doi: 10.5194/gchron-3-89-2021)

"""
function modelage(zircon::ZirconFT{T}, Tsteps::AbstractVector, am::ZirconAnnealingModel{T}, rp::RegionalParameters{T}=RegionalParameters{T}()) where {T <: AbstractFloat}
    agesteps = agesteps_geol(zircon)
    tsteps = tsteps_geol(zircon)
    ΔT = T(273.15) + temperatureoffset(zircon, rp)
    @assert issorted(tsteps)
    @assert eachindex(agesteps) == eachindex(tsteps) == eachindex(Tsteps)
    teq = dt = step_at(tsteps, lastindex(tsteps))
    r = reltracklength(teq, Tsteps[end]+ΔT, am)
    ftobs = dt * reltrackdensityzrn(r) * exp(λ238U * agesteps[end])
    @inbounds for i in Iterators.drop(reverse(eachindex(Tsteps)),1)
        dt = step_at(tsteps, i)
        teq = equivalenttime(teq, Tsteps[i+1]+ΔT, Tsteps[i]+ΔT, am) + dt
        r = reltracklength(teq, Tsteps[i]+ΔT, am)
        ftobs += dt * reltrackdensityzrn(r) * exp(λ238U * agesteps[i])
    end
    return newton_ft_age(ftobs)
end
function modelage(monazite::MonaziteFT{T}, Tsteps::AbstractVector, am::MonaziteAnnealingModel{T}, rp::RegionalParameters{T}=RegionalParameters{T}()) where {T <: AbstractFloat}
    agesteps = agesteps_geol(monazite)
    tsteps = tsteps_geol(monazite)
    ΔT = T(273.15) + temperatureoffset(monazite, rp)
    @assert issorted(tsteps)
    @assert eachindex(agesteps) == eachindex(tsteps) == eachindex(Tsteps)
    teq = dt = step_at(tsteps, lastindex(tsteps))
    r = reltracklength(teq, Tsteps[end]+ΔT, am)
    ftobs = dt * reltrackdensitymnz(r) * exp(λ238U * agesteps[end])
    @inbounds for i in Iterators.drop(reverse(eachindex(Tsteps)),1)
        dt = step_at(tsteps, i)
        teq = equivalenttime(teq, Tsteps[i+1]+ΔT, Tsteps[i]+ΔT, am) + dt
        r = reltracklength(teq, Tsteps[i]+ΔT, am)
        ftobs += dt * reltrackdensitymnz(r) * exp(λ238U * agesteps[i])
    end
    return newton_ft_age(ftobs)
end
function modelage(apatite::ApatiteFT{T}, Tsteps::AbstractVector, am::ApatiteAnnealingModel{T}, rp::RegionalParameters{T}=RegionalParameters{T}()) where {T <: AbstractFloat}
    agesteps = agesteps_geol(apatite)
    tsteps = tsteps_geol(apatite)
    ΔT = T(273.15) + temperatureoffset(apatite, rp)
    @assert issorted(tsteps)
    @assert eachindex(agesteps) == eachindex(tsteps) == eachindex(Tsteps)
    rmr₀ = apatite.rmr0::T
    teq = dt = step_at(tsteps, lastindex(tsteps))
    r = rlr(reltracklength(teq, Tsteps[end]+ΔT, am), rmr₀)
    ftobs = dt * reltrackdensityap(r) * exp(λ238U * agesteps[end]) 
    @inbounds for i in Iterators.drop(reverse(eachindex(Tsteps)),1)
        dt = step_at(tsteps, i)
        teq = equivalenttime(teq, Tsteps[i+1]+ΔT, Tsteps[i]+ΔT, am) + dt
        r = rlr(reltracklength(teq, Tsteps[i]+ΔT, am), rmr₀)
        ftobs += dt * reltrackdensityap(r) * exp(λ238U * agesteps[i])
    end
    return newton_ft_age(ftobs)
end

function model_ll(mineral::FissionTrackSample, Tsteps::AbstractVector, am::AnnealingModel, rp::RegionalParameters=RegionalParameters())
    age = modelage(mineral, Tsteps, am, rp)
    δ = age - mineral.age
    σ² = mineral.age_sigma^2
    return -0.5*(log(2*pi*σ²) + δ^2/σ²)
end


"""
```julia
modellength(track::ApatiteTrackLengthOriented, Tsteps, am::ApatiteAnnealingModel)
```
Calculate the predicted mean and standard deviation of the distribution of fission  
track lengths of an apatite that has experienced a given t-T path (specified by 
`track.tsteps` for time and `Tsteps` for temperature), at a time resolution determined 
by `mineral.tsteps` given annealing model parameters `am`.

Possible annealing model types and the references for the equations 
which they respetively implement include 
  `Ketcham1999FC`       Fanning Curvilinear apatite model of Ketcham et al. 1999 (doi: 10.2138/am-1999-0903)
  `Ketcham2007FC`       Fanning Curvilinear apatite model of Ketcham et al. 2007 (doi: 10.2138/am.2007.2281)
"""
function modellength(track::Union{ApatiteTrackLength{T}, ApatiteTrackLengthOriented{T}}, Tsteps::AbstractVector, am::ApatiteAnnealingModel{T}, rp::RegionalParameters{T}=RegionalParameters{T}()) where {T <: AbstractFloat}
    agesteps = agesteps_geol(track)
    tsteps = tsteps_geol(track)
    ΔT = T(273.15) + temperatureoffset(track, rp)
    rmr₀ = track.rmr0::T
    r = track.r::Vector{T}
    pr = track.pr::Vector{T}
    @assert issorted(tsteps)
    @assert eachindex(agesteps) == eachindex(tsteps) == eachindex(Tsteps) == eachindex(pr) == eachindex(r)
    teq = dt = step_at(tsteps, lastindex(tsteps))
    r[end] = rlr(reltracklength(teq, Tsteps[end]+ΔT, am), rmr₀)
    pr[end] = reltrackdensityap(r[end]) * exp(λ238U * agesteps[end]) * dt # * dt to account for variable timestep duration when averaging
    @inbounds for i in Iterators.drop(reverse(eachindex(Tsteps)),1)
        dt = step_at(tsteps, i)
        teq = equivalenttime(teq, Tsteps[i+1]+ΔT, Tsteps[i]+ΔT, am) + dt
        r[i] = rlr(reltracklength(teq, Tsteps[i]+ΔT, am), rmr₀)
        pr[i] = reltrackdensityap(r[i]) * exp(λ238U * agesteps[i]) * dt # * dt to account for variable timestep duration when averaging
    end
    r .*= track.l0 # Convert from reduced length to length
    μ, σ = nanmean(r, pr), nanstd(r, pr)
    σ = sqrt(σ^2 + track.l0_sigma^2)
    track.calc .= μ, σ
    return μ, σ
end
function modellength(track::MonaziteTrackLength{T}, Tsteps::AbstractVector, am::MonaziteAnnealingModel{T}, rp::RegionalParameters{T}=RegionalParameters{T}()) where {T <: AbstractFloat}
    agesteps = agesteps_geol(track)
    tsteps = tsteps_geol(track)
    ΔT = T(273.15) + temperatureoffset(track, rp)
    r = track.r::Vector{T}
    pr = track.pr::Vector{T}
    @assert issorted(tsteps)
    @assert eachindex(agesteps) == eachindex(tsteps) == eachindex(Tsteps) == eachindex(pr) == eachindex(r)
    teq = dt = step_at(tsteps, lastindex(tsteps))
    r[end] = reltracklength(teq, Tsteps[end]+ΔT, am)
    pr[end] = reltrackdensitymnz(r[end]) * exp(λ238U * agesteps[end]) * dt # * dt to account for variable timestep duration when averaging
    @inbounds for i in Iterators.drop(reverse(eachindex(Tsteps)),1)
        dt = step_at(tsteps, i)
        teq = equivalenttime(teq, Tsteps[i+1]+ΔT, Tsteps[i]+ΔT, am) + dt
        r[i] = reltracklength(teq, Tsteps[i]+ΔT, am)
        pr[i] = reltrackdensitymnz(r[i]) * exp(λ238U * agesteps[i]) * dt # * dt to account for variable timestep duration when averaging
    end
    r .*= track.l0 # Convert from reduced length to length
    μ, σ = nanmean(r, pr), nanstd(r, pr)
    σ = sqrt(σ^2 + track.l0_sigma^2)
    track.calc .= μ, σ
    return μ, σ
end
function modellength(track::ZirconTrackLength{T}, Tsteps::AbstractVector, am::ZirconAnnealingModel{T}, rp::RegionalParameters{T}=RegionalParameters{T}()) where {T <: AbstractFloat}
    agesteps = agesteps_geol(track)
    tsteps = tsteps_geol(track)
    ΔT = T(273.15) + temperatureoffset(track, rp)
    r = track.r::Vector{T}
    pr = track.pr::Vector{T}
    @assert issorted(tsteps)
    @assert eachindex(agesteps) == eachindex(tsteps) == eachindex(Tsteps) == eachindex(pr) == eachindex(r)
    teq = dt = step_at(tsteps, lastindex(tsteps))
    r[end] = reltracklength(teq, Tsteps[end]+ΔT, am)
    pr[end] = reltrackdensityzrn(r[end]) * exp(λ238U * agesteps[end]) * dt # * dt to account for variable timestep duration when averaging
    @inbounds for i in Iterators.drop(reverse(eachindex(Tsteps)),1)
        dt = step_at(tsteps, i)
        teq = equivalenttime(teq, Tsteps[i+1]+ΔT, Tsteps[i]+ΔT, am) + dt
        r[i] = reltracklength(teq, Tsteps[i]+ΔT, am)
        pr[i] = reltrackdensityzrn(r[i]) * exp(λ238U * agesteps[i]) * dt # * dt to account for variable timestep duration when averaging
    end
    r .*= track.l0 # Convert from reduced length to length
    μ, σ = nanmean(r, pr), nanstd(r, pr)
    σ = sqrt(σ^2 + track.l0_sigma^2)
    track.calc .= μ, σ
    return μ, σ
end


function model_ll(track::FissionTrackLength, Tsteps::AbstractVector, am::AnnealingModel, rp::RegionalParameters=RegionalParameters())
    l,σ = modellength(track, Tsteps, am, rp)
    return model_ll(track, σ)
end
function model_ll(track::FissionTrackLength{T}, σ::T) where {T<:AbstractFloat}
    ll = typemin(T)
    Σpr = nansum(track.pr)
    if σ > 0 && Σpr > 0
        kernel = Normal{T}(value(track), σ)
        @inbounds for i in eachindex(track.pr)
            if (track.pr[i] > 0) && (track.r[i] > 0)
                lpr = log(track.pr[i])
                ll = logaddexp(ll, logpdf(kernel, track.r[i])+lpr)
            end
        end
        ll -= log(Σpr)
    end
    return ll
end

## --- End of File