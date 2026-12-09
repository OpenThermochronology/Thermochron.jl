## ---  Various useful internal utility functions

    # As Base.diff(x), but returning a vector dx the same length as x
    # assuming the an implicit initial value before first(x) is zero.
    function diffwithinitial(x::AbstractArray{T}, initial=zero(T)) where {T}
        dx = similar(x)
        xᵢ₋₁ = initial
        @inbounds for i in eachindex(x, dx)
            xᵢ = x[i]
            dx[i] = xᵢ - xᵢ₋₁
            xᵢ₋₁ = xᵢ
        end
        return dx
    end

    # This is not public API and so may be liable to change in future Julia versions
    # but can seemingly mean a factor of two in performance over using `step` function 
    # according to benchmarks based on use of `step_at` in this package
    @inline step_fast(x::StepRangeLen{Float64, Base.TwicePrecision{Float64}, Base.TwicePrecision{Float64}, Int64}) = x.step.hi + x.step.lo 
    @inline step_fast(x::StepRangeLen) = step(x) # All other StepRangeLen
    @inline step_fast(x::OrdinalRange) = step(x)

    # Get local step size for an AbstractVector at a given index
    function step_at(x::AbstractVector{T}, i::Integer) where {T<:Number}
        length(x) > 1 || return zero(T)
        f,l = firstindex(x), lastindex(x)
        if f < i < l
            # Assume boundaries are halfway between nodes, implying a step width 
            # of (x[i+1]-x[i])/2 + (x[i]-x[i-1])/2, or simplified
            (x[i+1] - x[i-1])/2
        elseif i <= f
            # Assume first step is symmetric
            (x[f+1] - x[f])
        else
            # Assume last step is symmetric
            (x[l] - x[l-1])
        end
    end
    @inline step_at(x::Union{OrdinalRange, StepRangeLen}, ::Integer) = step_fast(x)

    # Bounding nodes at a given index
    function bounds_at(x::AbstractVector{T}, i::Integer) where {T<:Real}
        length(x) > 1 || return typemin(T), typemax(T)
        imin,imax = firstindex(x), lastindex(x)
        if imin < i <= imax
            l, r = x[i-1], x[i]
        elseif i <= imin
            l, r, = 2x[imin]-x[imin+1], x[imin]
        else
            l, r = x[imax], 2x[imax]-x[imax-1]
        end
        return (l < r) ? (l, r) : (r, l)
    end

    # Check if point k is distinct from other points in a list (within ± δ, or between one pair of nodes)
    function isdistinct(points::AbstractArray, k::Int, δ::Number, npoints::Int=length(points))
        @assert k ∈ eachindex(points)
        notused = max(length(points)-npoints, 0)
        @inbounds for i in Iterators.drop(reverse(eachindex(points)), notused)
            if i!=k && abs(points[i] - points[k]) <= δ
                return false
            end
        end
        return true
    end
    function isdistinct(points::AbstractArray, k::Int, nodes::AbstractVector, npoints::Int=length(points))
        @assert k ∈ eachindex(points)
        length(points) > 1 || return false
        i = searchsortedfirst(nodes, points[k], rev=(last(nodes)<first(nodes)))::Integer
        l, u = bounds_at(nodes, i)
        notused = max(length(points)-npoints, 0)
        @inbounds for i in Iterators.drop(reverse(eachindex(points)), notused)
            if (i != k) && (l < points[i] <= u)
                return false
            end
        end
        return true
    end

    # Calculate the number of distinct points in a list (i.e., separated by at least one node)
    function pointsininterval(points::AbstractArray, npoints::Int, lower::Number, upper::Number, nodes::AbstractVector)
        @assert firstindex(points) == 1
        @assert npoints <= lastindex(points)
        n = 0
        @inbounds for j in eachindex(nodes)
            if lower < nodes[j] <= upper
                l, u = bounds_at(nodes, j)
                for k in 1:npoints
                    if max(lower,l) < points[k] <= min(upper, u)
                        # Only one point per interval can count towards total
                        n += 1
                        break
                    end
                end
            end
        end
        return n
    end

    # Normal log likelihood
    @inline function norm_ll(mu::Number, sigma::Number, x::Number)
        δ = x - mu
        σ² = sigma^2
        -0.5*(log(2*pi*σ²) + δ^2/σ²)
    end
    @inline function norm_ll(mu::Number, sigma::Number, x::Number, x_sigma::Number)
        δ = x - mu
        σ² = sigma^2 + x_sigma^2
        -0.5*(log(2*pi*σ²) + δ^2/σ²)
    end

    # Copy only unique points from `source` to `dest`
    @generated function copyunique!(dest, source::AbstractArray{T}) where {T}
        if T isa Union
            # Split the union with if-elseif.. block
            ifblock = Expr(:block)
            current = ifblock
            for Tᵢ in Base.uniontypes(T)
                contents = quote
                    sᵢ::$Tᵢ
                    add = true
                    for j in firstindex(dest):id
                        if dest[j] == sᵢ
                            add = false
                            break
                        end
                    end
                    if add
                        id += 1
                        dest[id] = sᵢ
                    end
                end
                next_branch = Expr(:if, :(sᵢ isa $Tᵢ), contents)
                push!(current.args, next_branch)
                current = next_branch
            end
            return quote 
                isempty(source) && return dest
                id = firstindex(dest) - 1
                for i in eachindex(source)
                    sᵢ = source[i]
                    $ifblock
                end
                return dest
            end
        else
            # Fall back to generic approach
            return quote
                isempty(source) && return dest
                id = firstindex(dest) - 1
                for i in eachindex(source)
                    sᵢ = source[i]
                    add = true
                    for j in firstindex(dest):id
                        if dest[j] == sᵢ
                            add = false
                            break
                        end
                    end
                    if add
                        id += 1
                        dest[id] = sᵢ
                    end
                end
                return dest
            end
        end
    end

    # Relative volume fractions for different potential mineral shapes
    function volumefraction(shape::Symbol, redges::AbstractArray, r::Number=last(redges))
        if shape === :spherical
            return (redges[2:end].^3 .- redges[1:end-1].^3)./r^3
        elseif shape === :cylindrical
            return (redges[2:end].^2 .- redges[1:end-1].^2)./r^2
        elseif shape === :planar
            return (redges[2:end] .- redges[1:end-1])./r
        else
            error("Shape $shape not recognized; options are `:spherical`, `:cylindrical`, or `:planar`")
        end
    end

    """
    ```julia
    sphereintersectionfraction(r₁, r₂, d)
    ```
    Calculate the fraction of the surface area of a sphere s₂ with radius `r₂`
    that intersects the interior of a sphere s₁ of radius `r₁` if the two are
    separated by distance `d`.
    """
    function sphereintersectionfraction(r₁::T, r₂::T, d::T) where {T<:AbstractFloat}
        # Let r₁ and r₂ be the radii of two spheres s₁ and s₂, separated by distance d
        @assert (r₁ >= 0) &&  (r₂ >= 0)
        d = abs(d)
        if d > r₁+r₂ ## If separated by more than dmax, there is no intersection
            omega = zero(T)
        elseif d > abs(r₁-r₂)
            # X is the radial distance between the center of s2 and the interseciton plane
            # See e.g., http://mathworld.wolfram.com/Sphere-SphereIntersection.html
            # x = (d^2 - r₁^2 + r₂^2) / (2 * d)

            # Let omega be the solid angle of intersection normalized by 4pi,
            # where the solid angle of a cone is 2pi*(1-cos(theta)) and cos(theta)
            # is adjacent/hypotenuse = x/r₂.
            # omega = (1 - x/r₂)/2

            # Rearranged for optimization:
            omega = one(T)/2 - (d^2 - r₁^2 + r₂^2) / (4 * d * r₂)

        elseif r₁<r₂ # If r₁ is entirely within r₂
            omega = zero(T)
        else
            omega = one(T) # If r₂ is entirely within r₁
        end
        return omega
    end

    """
    ```julia
    slabsphereintersectionfraction(rₚ, rₛ, d)
    ```
    Calculate the fraction of the surface area of a sphere s with radius `rₛ`
    that intersects the interior of a planar slab p of halfwidth `rₚ` if the two are
    separated by distance `d`.
    """
    function slabsphereintersectionfraction(rₚ::T, rₛ::T, d::T) where {T<:AbstractFloat}
        # Let rₚ be the halfwidth of a planar slab and rₛ the radius of a sphere
        # separated by distance d
        @assert (rₚ >= 0) && (rₛ >= 0)
        d = abs(d)
        if d > (rₚ+rₛ) ## If separated by more than dmax, there is no intersection
            omega = zero(T)
        elseif d > abs(rₚ-rₛ)
            # X is the radial distance between the center of the sphere s and the interseciton plane
            x = d - rₚ

            # Let omega be the solid angle of intersection normalized by 4pi,
            # where the solid angle of a cone is 2pi*(1-cos(theta)) and cos(theta)
            # is adjacent/hypotenuse = x/rₛ.
            omega = (one(T) - x/rₛ)/2  # zero when x = rₛ, one when x = -rₛ

        elseif rₚ < rₛ 
            # If halfwidth of the planar slab is less than radius of the sphere
            # then both sides of the slab are intersecting the sphere 
            
            # # Larger solid angle of intersection
            # x₊ = d - rₚ
            # omega₊ = (one(T) - x₊/rₛ)/2 
            # # Smaller solid angle of intersection 
            # x₋ = d + rₚ
            # omega₋ = (one(T) - x₋/rₛ)/2  
            # # Difference = intersection within slab
            # omega = omega₊ - omega₋

            # Rearranged and terms cancelled
            omega = rₚ/rₛ
        else
            # If sphere is entirely within planar slab
            omega = one(T) 
        end
        return omega
    end


    """
    ```julia
    sphereintersectiondensity(redges::Vector, rvolumes::Vector, ralpha, d)
    ```
    Calculate the volume-nomalized fractional intersection density of an alpha
    stopping sphere of radius `ralpha` with each concentric shell (with shell edges
    `redges` and relative volumes `rvolumes`) of a spherical crystal where the
    two are separated by distance `d`
    """
    function sphereintersectiondensity(redges::AbstractVector{T}, rvolumes::AbstractVector{T}, ralpha::T, d::T) where T <: AbstractFloat
        sphereintersectiondensity!(zeros(T, length(redges)-1), redges, rvolumes, ralpha, d)
    end
    function sphereintersectiondensity!(dint::DenseVector{T}, redges::AbstractVector{T}, rvolumes::AbstractVector{T}, ralpha::T, d::T) where T <: AbstractFloat
        @assert eachindex(dint) == eachindex(rvolumes) == firstindex(redges):lastindex(redges)-1
        fintlast = sphereintersectionfraction(first(redges), ralpha, d)
        @inbounds for i ∈ eachindex(dint,rvolumes)
            # Integrated intersection fraction for each concentric sphere (redges) of crystal
            fint = sphereintersectionfraction(redges[i+1], ralpha, d)

            # Intersection fraction for each spherical shell of the crystal (subtracting
            # one concentric sphere from the next) normalized by shell volume
            dint[i] = (fint-fintlast) / rvolumes[i]
            fintlast = fint
        end
        return dint
    end

    """
    ```julia
    slabsphereintersectiondensity(redges::Vector, ralpha, d)
    ```
    Calculate the fractional intersection density of an alpha
    stopping sphere of radius `ralpha` with each concentric slab-shell (with edges
    `redges` and relative volumes `rvolumes`) of a planar slab crystal where the
    two are separated by distance `d`
    """
    function slabsphereintersectiondensity(redges::AbstractVector{T}, ralpha::T, d::T) where T <: AbstractFloat
        slabsphereintersectiondensity!(zeros(T, length(redges)-1), redges, ralpha, d)
    end
    function slabsphereintersectiondensity!(dint::DenseVector{T}, redges::AbstractVector{T}, ralpha::T, d::T) where T <: AbstractFloat
        @assert eachindex(dint) == firstindex(redges):lastindex(redges)-1
        fintlast = slabsphereintersectionfraction(first(redges), ralpha, d)
        @inbounds for i ∈ eachindex(dint)
            # Integrated intersection fraction for each concentric sphere (redges) of crystal
            fint = slabsphereintersectionfraction(redges[i+1], ralpha, d)

            # Intersection fraction for each slab-shell of the crystal (subtracting
            # one concentric slab from the next)
            dint[i] = fint-fintlast
            fintlast = fint
        end
        return dint
    end

    """
    ```julia
    alphastoppingpower(mineral)
    ```
    Alpha particle stopping power relative to that of apatite,
    as calculated from the mean alpha stopping distances of  
    Ketcham et al. 2011 (doi: 10.1016/j.gca.2011.10.011)
    """
    alphastoppingpower(mineral::String) = alphastoppingpower(Symbol(lowercase(mineral)))
    function alphastoppingpower(mineral::Symbol)
        if mineral===:apatite
            1.0
        elseif mineral===:zircon
            1.2082235609872582
        elseif mineral===:titanite || mineral===:sphene
            1.076593548244311
        elseif mineral===:monazite   
            1.1633813225022829
        elseif mineral===:xenotime   
            1.2369421530297124
        elseif mineral===:rutile     
            1.227818975881152
        elseif mineral===:magnetite  
            1.3482551879811657
        elseif mineral===:hematite   
            1.3860091775480607
        elseif mineral===:goethite   
            1.2106968510177099
        elseif mineral===:barite     
            1.0358153480322465
        else
            @warn "Mineral $mineral not recognized.
            Alpha stopping power unknown; using average."
            1.189 # Average of all the above
        end
    end
    export alphastoppingpower


    """
    ```julia
    alphacorrectionspherical(alpharadii, rparent, redges, relvolumes, parentₒ, redgesₒ, relvolumesₒ)
    ```
    Effective parent concentrations accounting for alphas per decay at secular
    equilibrium as well as alpha ejection (given internal radial `rparent` 
    concentration vector and spatial discretization `redges`, `relvolumes`) and
    injection (given uniform external `parentₒ` concentration and spatial 
    discretization `redgesₒ`, `relvolumesₒ`) for a spherical mineral grain.
    """
    function alphacorrectionspherical(alpharadii, rparent::AbstractVector{T}, redges, relvolumes, parentₒ::T, redgesₒ, relvolumesₒ) where {T}
        # Prepare
        rsteps = cntr(redges)
        rstepsₒ = cntr(redgesₒ)
        dint = zeros(T, length(rsteps))
        parentHe = zeros(T, length(rparent))
        @assert eachindex(rparent) == eachindex(rsteps) == eachindex(relvolumes) 
        @assert eachindex(rparent) == eachindex(dint) == eachindex(parentHe)
        @assert eachindex(rstepsₒ) == eachindex(relvolumesₒ)

        # Correct for alpha ejection
        @inbounds for i in eachindex(rsteps, relvolumes, rparent)
            for rₐ in alpharadii
                sphereintersectiondensity!(dint,redges,relvolumes,rₐ,rsteps[i])
                @. parentHe += relvolumes[i] * dint * rparent[i]
            end
        end
        # Correct for alpha injection
        if parentₒ > 0
            @inbounds for i in eachindex(rstepsₒ, relvolumesₒ)
                for rₐ in alpharadii
                    (rstepsₒ[i] - first(rstepsₒ)) > rₐ && continue
                    sphereintersectiondensity!(dint, redges, relvolumes, rₐ, rstepsₒ[i])
                    @. parentHe += relvolumesₒ[i] * dint * parentₒ
                end
            end
        end
        return parentHe
    end

    """
    ```julia
    alphacorrectionslab(alpharadii, rparent, redges, parentₒ, redgesₒ)
    ```
    Effective parent concentrations accounting for alphas per decay at secular
    equilibrium as well as alpha ejection (given internal radial `rparent` 
    concentration vector and spatial discretization `redges`) and injection
    (given uniform external `parentₒ` concentration and spatial discretization
    `redgesₒ`) for an infinite slab mineral grain.
    """
    function alphacorrectionslab(alpharadii, rparent::AbstractVector{T}, redges, parentₒ::T, redgesₒ) where {T}
        # Prepare
        rsteps = cntr(redges)
        rstepsₒ = cntr(redgesₒ)
        dint = zeros(T, length(rsteps))
        parentHe = zeros(T, length(rparent))
        @assert eachindex(rparent) == eachindex(rsteps)
        @assert eachindex(rparent) == eachindex(dint) == eachindex(parentHe)

        # Correct for alpha ejection
        @inbounds for i in eachindex(rsteps, rparent)
            for alpharadius in alpharadii
                slabsphereintersectiondensity!(dint, redges,alpharadius, rsteps[i])
                @. parentHe += dint * rparent[i]
            end
        end
        # Correct for alpha injection
        if parentₒ > 0
            @inbounds for i in eachindex(rstepsₒ)
                for alpharadius in alpharadii
                    (rstepsₒ[i] - first(rstepsₒ)) > alpharadius && continue
                    slabsphereintersectiondensity!(dint, redges, alpharadius, rstepsₒ[i])
                    @. parentHe += dint * parentₒ
                end
            end
        end
        return parentHe
    end

    # Utilities for checking the number of distinct t-T nodes in a given time interval
    proposeddetail(path::TTPath, npointsₚ::Int, detail::DetailInterval) = pointsininterval(path.agepointsₚ, npointsₚ, detail.agemin, detail.agemax, path.agesteps)
    accepteddetail(path::TTPath, npoints::Int, detail::DetailInterval) = pointsininterval(path.agepoints, npoints, detail.agemin, detail.agemax, path.agesteps)
    mindetail(path::TTPath, npoints::Int, detail::DetailInterval) = min(accepteddetail(path, npoints, detail), detail.minpoints)

    # Smallest allowable log likelihood (to avoid getting stuck at -Inf)
    minll(::Type{Float64}) = -1.3407807929942596e154
    minll(::Type{T}) where {T<:AbstractFloat} =  -sqrt(floatmax(T))

    # Log likelihood function for maximum reheating rate
    function diff_ll(x::AbstractArray{T}, μ::Number, σ::Number; maxsigma::Number=6) where {T<:Number}
        i₀ = firstindex(x)
        d = Normal(μ, σ)
        ll = zero(float(T))
        if length(x) > 1
            last = x[i₀]
            @inbounds for i ∈ (i₀+1):lastindex(x)
                δᵢ = x[i] - last
                if δᵢ > 0
                    ll += logccdf(d, δᵢ)
                    if δᵢ > (μ + maxsigma*σ)
                        # Firm cap at some number standard deviations above the mean
                        ll -= maxintfloat(float(T))
                    end
                end
                last = x[i]
            end
        end
        return ll
    end

    # Log likelihood functions for kinetic uncertainties
    function kinetic_ll(rpₚ::RegionalParameters, rp::RegionalParameters)
        norm_ll(log(rp.geotherm), rp.geotherm_logsigma, log(rpₚ.geotherm)) + 
        norm_ll(log(rp.K0_itm), rp.K0_itm_logsigma, log(rpₚ.K0_itm)) + 
        norm_ll(log(rp.Ea_itm), rp.Ea_itm_logsigma, log(rpₚ.Ea_itm)) + 
        norm_ll(log(rp.Ea_lambda), rp.Ea_lambda_logsigma, log(rpₚ.Ea_lambda))
    end
    function kinetic_ll(dmₚ::ZRDAAM, dm::ZRDAAM)
        norm_ll(log(dm.D0_z), dm.D0_z_logsigma, log(dmₚ.D0_z)) + 
        norm_ll(dm.Ea_z, dm.Ea_z_sigma, dmₚ.Ea_z) + 
        norm_ll(log(dm.D0_N17), dm.D0_N17_logsigma, log(dmₚ.D0_N17)) + 
        norm_ll(dm.Ea_N17, dm.Ea_N17_sigma, dmₚ.Ea_N17) +
        norm_ll(dm.rmin, dm.rmin_sigma, dmₚ.rmin)
    end
    function kinetic_ll(dmₚ::RDAAM, dm::RDAAM)
        norm_ll(log(dm.D0_L), dm.D0_L_logsigma, log(dmₚ.D0_L)) + 
        norm_ll(dm.Ea_L, dm.Ea_L_sigma, dmₚ.Ea_L) + 
        norm_ll(dm.Ea_trap, dm.Ea_trap_sigma, dmₚ.Ea_trap)+
        norm_ll(dm.rmr0, dm.rmr0_sigma, dmₚ.rmr0)
    end
    function kinetic_ll(dmₚ::Diffusivity, dm::Diffusivity)
        norm_ll(log(dm.D0), dm.D0_logsigma, log(dmₚ.D0)) + 
        norm_ll(log(dm.Ea), dm.Ea_logsigma, log(dmₚ.Ea))
    end
    function kinetic_ll(dmₚ::MDiffusivity{T}, dm::MDiffusivity{T}) where {T<:AbstractFloat}
        ll = zero(T)
        for i in eachindex(dm.Ea, dm.Ea_logsigma, dmₚ.Ea, dm.D0, dm.D0_logsigma, dmₚ.D0)
            ll += norm_ll(log(dm.Ea[i]), dm.Ea_logsigma[i], log(dmₚ.Ea[i]))
            ll += norm_ll(log(dm.D0[i]), dm.D0_logsigma[i], log(dmₚ.D0[i]))
        end
        return ll
    end
    function kinetic_ll(dmₚ::SDiffusivity, dm::SDiffusivity)
        kinetic_ll(unwrap(dmₚ), unwrap(dm)) + 
        norm_ll(log(dm.scale), dm.scale_logsigma, log(dmₚ.scale))
    end
    function kinetic_ll(dmₚ::MSDiffusivity, dm::MSDiffusivity)
        ll = kinetic_ll(unwrap(dmₚ), unwrap(dm))
        for i in eachindex(dm.scale, dm.scale_logsigma, dmₚ.scale)
            ll += norm_ll(log(dm.scale[i]), dm.scale_logsigma[i], log(dmₚ.scale[i]))
        end
        return ll
    end
    function kinetic_ll(dmₚ::AnnealingModel{T}, dm::AnnealingModel{T}) where {T<:AbstractFloat}
        @assert dmₚ == dm
        return zero(T)
    end
    @generated function kinetic_ll!(update::BitVector, damodelsₚ::AbstractVector{M}, damodels::AbstractVector{M})  where {T,M<:Model{T}}
        if M isa Union
            # Split the union with if-elseif.. block
            ifblock = Expr(:block)
            current = ifblock
            for Mᵢ in Base.uniontypes(M)
                contents = quote
                    dm::$Mᵢ
                    dmₚ = damodelsₚ[i]::$Mᵢ
                    ll += kinetic_ll(dmₚ, dm)
                    for j in eachindex(damodels)
                        if update[j] && (damodels[j] == dm) && (damodelsₚ[j] == dmₚ)
                            update[j] = false
                        end
                    end
                end
                next_branch = Expr(:if, :(dm isa $Mᵢ), contents)
                push!(current.args, next_branch)
                current = next_branch
            end
            return quote
                @assert eachindex(update) == eachindex(damodelsₚ) == eachindex(damodels)
                fill!(update, true)
                ll = zero(T)
                # Count each unique kinetic model exactly once towards the kinetic log likelihood
                for i in eachindex(damodelsₚ, damodels)
                    if update[i]
                        dm = damodels[i]
                        $ifblock
                    end
                end
                return ll
            end
        else
            # Fall back to generic approach
            return quote
                @assert eachindex(update) == eachindex(damodelsₚ) == eachindex(damodels)
                fill!(update, true)
                ll = zero(T)
                # Count each unique kinetic model exactly once towards the kinetic log likelihood
                for i in eachindex(damodelsₚ, damodels)
                    if update[i]
                        dm = damodels[i]
                        dmₚ = damodelsₚ[i]
                        ll += kinetic_ll(dmₚ, dm)
                        for j in eachindex(damodels)
                            if update[j] && (damodels[j] == dm) && (damodelsₚ[j] == dmₚ)
                                update[j] = false
                            end
                        end
                    end
                end
                return ll
            end
        end
    end

    # Draw a random length from a fission track sample
    function draw_from_population(rng::AbstractRNG, track::FissionTrackLength{T}, bandwidth::T) where {T<:AbstractFloat}
        pr = track.pr::Vector{T}
        rΣ = sum(pr)*rand(rng)
        rΣ > 0 || return T(NaN)
        Σ = zero(T)
        i = firstindex(pr)
        while i < lastindex(pr)
            Σ += pr[i]
            if Σ < rΣ
                i += 1
            else
                break
            end
        end
        return rand(rng, Normal{T}(track.r[i], bandwidth))
    end
    function draw_from_population(rng::AbstractRNG, x::AbstractVector, cumulative_fraction::AbstractVector)
        @assert eachindex(x) == eachindex(cumulative_fraction)
        i = 0
        r = last(cumulative_fraction) * rand(rng)
        for f in cumulative_fraction
            i += 1
            f > r && break
        end
        return x[i]
    end
    
    """
    ```julia
    simannealT(n::Integer, Tₐ::Number, λₐ::Number)
    ```
    To avoid getting stuck in local optima, increase the probability 
    of accepting new proposals at higher annealing "temperature"

    """
    function simannealT(n::Integer, Tₐ::Number, λₐ::Number)
        @assert λₐ >= 0
        @assert Tₐ >= 0
        return Tₐ * exp(-λₐ*n) + 1
    end


    # Utitlity functions for dealing with boundary conditions
    function reflecting(x, xmin, xmax)
        @assert xmin < xmax
        Δx = xmax-xmin
        d,r = divrem(x-xmin, Δx)
        if isodd(d)
            xmax - abs(r)
        else
            xmin + abs(r)
        end
    end
    function periodic(x, xmin, xmax)
        @assert xmin < xmax
        Δx = xmax-xmin
        xmin + mod(x-xmin, Δx)
    end
    function hard(x, xmin, xmax)
        @assert xmin < xmax
        min(max(x, xmin), xmax)
    end

    textrema(path::TTPath) = textrema(path.boundary)
    function textrema(boundary::Boundary)
        a, b = first(boundary.agepoints), last(boundary.agepoints)
        a < b ? (a, b) : (b, a)
    end
    Textrema(path::TTPath) = Textrema(path.boundary)
    function Textrema(boundary::Boundary)
        a, b = first(boundary.T₀), last(boundary.T₀)
        a < b ? (a, b) : (b, a)
    end

    function boundtime(t::Number, boundary::Boundary)
        tmin, tmax = textrema(boundary)
        if boundary.tboundary === :reflecting
            reflecting(t, tmin, tmax)
        elseif boundary.tboundary === :hard
            hard(t, tmin, tmax)
        elseif boundary.tboundary === :periodic
            periodic(t, tmin, tmax)
        else
            @warn "`tboundary` $(boundary.tboundary) not recognized; choose `:reflecting`, `:hard`, or `:periodic`.\nDefaulting to `:reflecting`."
            reflecting(t, tmin, tmax)
        end
    end
    function boundtemp(T::Number, boundary::Boundary)
        Tmin, Tmax = Textrema(boundary)
        if boundary.Tboundary === :reflecting
            reflecting(T, Tmin, Tmax)
        elseif boundary.Tboundary === :hard
            hard(T, Tmin, Tmax)
        elseif boundary.Tboundary === :periodic
            periodic(T, Tmin, Tmax)
        else
            @warn "`Tboundary` $(boundary.Tboundary) not recognized; choose `:reflecting`, `:hard`, or `:periodic`.\nDefaulting to `:reflecting`."
            reflecting(T, Tmin, Tmax)
        end
    end

    # Move a t-T point and apply boundary conditions
    function movepoint!(rng::AbstractRNG, path::TTPath{T}, k::Int, npoints::Int) where {T}
        # Move the age of one model point
        path.agepointsₚ[k] += rand(rng, Normal{T}(zero(T), path.σⱼtₚ[k]))

        # Move the Temperature of one model point
        path.Tpointsₚ[k] += rand(rng, Normal{T}(zero(T), path.σⱼTₚ[k]))

        # Apply time boundary conditions
        path.agepointsₚ[k] = boundtime(path.agepointsₚ[k], path.boundary)

        # Apply Temperature boundary conditions
        path.Tpointsₚ[k] = boundtemp(path.Tpointsₚ[k], path.boundary)

        # Ensure uniqueness
        while !isdistinct(path.agepointsₚ, k, path.agesteps, npoints)
            path.agepointsₚ[k] += rand(rng, Normal{T}(zero(T), path.σⱼtₚ[k]))
            path.agepointsₚ[k] = boundtime(path.agepointsₚ[k], path.boundary)
        end

        return path
    end

    # Add a t-T point
    function addpoint!(rng, path::TTPath{T}, k::Int, npoints::Int) where {T}
        @assert eachindex(path.agepointsₚ) == eachindex(path.Tpointsₚ) == eachindex(path.σⱼtₚ) == eachindex(path.σⱼTₚ)

        tmin, tmax = textrema(path.boundary)
        Tmin, Tmax = Textrema(path.boundary)

        # Pick an age uniformly from the model age domain
        path.agepointsₚ[k] = rand(rng, path.agesteps)

        # Find the closest existing points (if any)
        ages = view(path.agepointsₚ, Base.OneTo(k-1))
        i₋ = findclosestbelow(path.agepointsₚ[k], ages)
        i₊ = findclosestabove(path.agepointsₚ[k], ages)

        # Find values for the closest younger point
        inbounds₋ = firstindex(ages) <= i₋ <= lastindex(ages)
        t₋ = inbounds₋ ? path.agepointsₚ[i₋] : tmin
        T₋ = inbounds₋ ? path.Tpointsₚ[i₋] : Tmin
        σⱼt₋ = inbounds₋ ? path.σⱼtₚ[i₋] : (tmax-tmin)/60
        σⱼT₋ = inbounds₋ ? path.σⱼTₚ[i₋] : (Tmax-Tmin)/60

        # Find values for the closest older point
        inbounds₊ = firstindex(ages) <= i₊ <= lastindex(ages)
        t₊ = inbounds₊ ? path.agepointsₚ[i₊] : tmax
        T₊ = inbounds₊ ? path.Tpointsₚ[i₊] : Tmax
        σⱼt₊ = inbounds₊ ? path.σⱼtₚ[i₊] : (tmax-tmin)/60
        σⱼT₊ = inbounds₊ ? path.σⱼTₚ[i₊] : (Tmax-Tmin)/60

        # Interpolate
        f = (path.agepointsₚ[k] - t₋) / (t₊ - t₋)
        f *= !isnan(f)
        path.Tpointsₚ[k] = f*T₊ + (1-f)*T₋
        path.σⱼtₚ[k] = f*σⱼt₊ + (1-f)*σⱼt₋
        path.σⱼTₚ[k] = f*σⱼT₊ + (1-f)*σⱼT₋

        # Move the point from the interpolated value
        return movepoint!(rng, path, k, npoints)
    end

    # Remove a t-T point
    function replacepoint!(path::TTPath{T}, k::Int, n::Int) where {T}
        path.agepointsₚ[k] = path.agepointsₚ[n]
        path.Tpointsₚ[k] = path.Tpointsₚ[n]
        path.σⱼtₚ[k] = path.σⱼtₚ[n]
        path.σⱼTₚ[k] = path.σⱼTₚ[n]
        return path
    end

    # Adjust initial and final t-T boundaries
    function movebounds!(rng::AbstractRNG, boundary::Boundary)
        @inbounds for i in eachindex(boundary.Tpointsₚ)
            boundary.Tpointsₚ[i] = boundary.T₀[i] + rand(rng)*boundary.ΔT[i]
        end
        return boundary
    end
    function movebounds!(rng::AbstractRNG, constraint::Constraint, boundary::Boundary)
        @inbounds for i in eachindex(constraint.agepointsₚ, constraint.Tpointsₚ)
            constraint.agepointsₚ[i] = boundtime(rand(rng, constraint.agedist[i]), boundary)
            constraint.Tpointsₚ[i] = boundtemp(rand(rng, constraint.Tdist[i]), boundary)
        end
        return constraint
    end
    function movebounds!(rng::AbstractRNG, path::TTPath)
        movebounds!(rng, path.constraint, path.boundary)
        movebounds!(rng, path.boundary)
        return path
    end
    
    # Generate an initial proposal, respecting any boundary conditions and constraint boxes
    function randomize!(rng::AbstractRNG, boundary::Boundary)
        @inbounds for i in eachindex(boundary.Tpoints)
            boundary.Tpoints[i] = boundary.T₀[i] + rand(rng)*boundary.ΔT[i]
        end
        return boundary
    end
    function randomize!(rng::AbstractRNG, constraint::Constraint, boundary::Boundary)
        @inbounds for i in eachindex(constraint.agepoints, constraint.Tpoints)
            constraint.agepoints[i] = boundtime(rand(rng, constraint.agedist[i]), boundary)
            constraint.Tpoints[i] = boundtemp(rand(rng, constraint.Tdist[i]), boundary)
        end
        return constraint
    end
    function initialproposal!(rng::AbstractRNG, path::TTPath, npoints::Int)
        randomize!(rng, path.boundary)
        randomize!(rng, path.constraint, path.boundary)
        collectaccepted!(path, 0)
        tsteps = ((first(path.agesteps) - step_at(path.agesteps,1)/2) .- path.agesteps)
        for i in eachindex(path.agepoints, path.Tpoints)
            if (i-firstindex(path.agepoints)) < path.detail.minpoints
                path.agepoints[i] = rand(rng, Uniform(path.detail.agemin, path.detail.agemax)) # Uniformly from the detail interval
            else
                path.agepoints[i] = rand(rng, path.agesteps) # Uniformly from the model age domain
            end
            path.Tpoints[i] = linterp1(tsteps, path.Tsteps, first(path.agesteps)-path.agepoints[i])
        end
        collectaccepted!(path, npoints)
        return path
    end

    """
    ```julia
    LivePlot(render; maxplots=512, maxplotsburnin=maxplots÷2, maxplotscollection=maxplots÷2)
    ```
    A `callback` for `MCMC` and `MCMC_varkinetics` that follows the inversion: it counts the t-T paths in an image, and
    calls `render(frame)` to draw it, at most `maxplotsburnin` times during the burn-in and `maxplotscollection` times
    during the collection. `frame` is a named tuple of the `stage` (`:burnin` or `:collection`), the step `n` of
    `nsteps`, the `image` of the number of paths through each point (of the stage so far), the `ages` and
    `temperatures` of its columns and rows, the log likelihoods `ll` of the steps of the stage so far, and the current
    `path`. The image and `ll` are used again for the next frame.

    See `liveplot` for the one that draws with Plots.
    """
    mutable struct LivePlot{F}
        const render::F
        const maxplotsburnin::Int
        const maxplotscollection::Int
        const imgcounts::Matrix{Float64}
        interval::Int
        tpoints::Matrix{Float64}
        Tpoints::Matrix{Float64}
        ll::Vector{Float64}
    end
    function LivePlot(render::F; maxplots::Int=512, maxplotsburnin::Int=maxplots÷2, maxplotscollection::Int=maxplots÷2) where {F}
        LivePlot{F}(render, maxplotsburnin, maxplotscollection, zeros(200, 300), 1, zeros(0,0), zeros(0,0), Float64[])
    end

    function (p::LivePlot)(state)
        (; stage, n, nsteps, ll, npoints, path) = state
        boundary, constraint = path.boundary, path.constraint

        if n == 1 # Start of the burn-in or of the collection
            maxplots = stage === :burnin ? p.maxplotsburnin : p.maxplotscollection
            p.interval = max(ceil(Int, sqrt(nsteps)), ceil(Int, nsteps/maxplots))
            totalpoints = length(path.agepoints) + boundary.npoints + constraint.npoints
            p.tpoints = fill(NaN, totalpoints, p.interval)
            p.Tpoints = fill(NaN, totalpoints, p.interval)
            p.ll = fill(NaN, nsteps)
            fill!(p.imgcounts, 0)
        end

        column = mod1(n, p.interval)
        collectto!(fill!(view(p.tpoints, :, column), NaN), view(path.agepoints, Base.OneTo(npoints)), boundary.agepoints, constraint.agepoints)
        collectto!(fill!(view(p.Tpoints, :, column), NaN), view(path.Tpoints, Base.OneTo(npoints)), boundary.Tpoints, constraint.Tpoints)
        p.ll[n] = ll
        mod(n, p.interval) == 0 || return nothing

        image, ages, temperatures = image_from_paths!(p.imgcounts, p.tpoints, p.Tpoints; xrange=boundary.agepoints, yrange=boundary.T₀)
        p.render((; stage, n, nsteps, image, ages, temperatures, ll=view(p.ll, 1:n), path))
        return nothing
    end

    # Collect t-T node proposals
    function collectto!(buffer, a, b, c)
        i₀ = firstindex(buffer)
        copyto!(buffer, i₀, a, 1, length(a))
        i₀ += length(a)
        copyto!(buffer, i₀, b, 1, length(b))
        i₀ += length(b)
        copyto!(buffer, i₀, c, 1, length(c))
        i₀ += length(c)
        return view(buffer, firstindex(buffer):i₀-1)
    end
    function collectaccepted!(path::TTPath{T}, npoints::Int) where {T<:AbstractFloat}
        agepoints = view(path.agepoints, Base.OneTo(npoints))
        ages = collectto!(path.agepointbuffer, agepoints, path.boundary.agepoints, path.constraint.agepoints)
        Tpoints = view(path.Tpoints, Base.OneTo(npoints))
        temperatures = collectto!(path.Tpointbuffer, Tpoints, path.boundary.Tpoints, path.constraint.Tpoints)
        linterp1s!(path.Tsteps, path.knot_index, ages, temperatures, path.agesteps)
        return path
    end
    function collectproposal!(path::TTPath{T}, npointsₚ::Int) where {T<:AbstractFloat}
        agepointsₚ = view(path.agepointsₚ, Base.OneTo(npointsₚ))
        ages = collectto!(path.agepointbuffer, agepointsₚ, path.boundary.agepoints, path.constraint.agepointsₚ)
        Tpointsₚ = view(path.Tpointsₚ, Base.OneTo(npointsₚ))
        temperatures = collectto!(path.Tpointbuffer, Tpointsₚ, path.boundary.Tpointsₚ, path.constraint.Tpointsₚ)
        linterp1s!(path.Tsteps, path.knot_index, ages, temperatures, path.agesteps)
        return path
    end

    # Accept and reject proposals
    function resetproposal!(path::TTPath)
        copyto!(path.agepointsₚ, path.agepoints)
        copyto!(path.Tpointsₚ, path.Tpoints)
        copyto!(path.σⱼtₚ, path.σⱼt)
        copyto!(path.σⱼTₚ, path.σⱼT)
        copyto!(path.constraint.agepointsₚ, path.constraint.agepoints)
        copyto!(path.constraint.Tpointsₚ, path.constraint.Tpoints)
        copyto!(path.boundary.Tpointsₚ, path.boundary.Tpoints)
    end
    function acceptproposal!(path::TTPath)
        copyto!(path.agepoints, path.agepointsₚ)
        copyto!(path.Tpoints, path.Tpointsₚ)
        copyto!(path.σⱼt, path.σⱼtₚ)
        copyto!(path.σⱼT, path.σⱼTₚ)
        copyto!(path.constraint.agepoints, path.constraint.agepointsₚ)
        copyto!(path.constraint.Tpoints, path.constraint.Tpointsₚ)
        copyto!(path.boundary.Tpoints, path.boundary.Tpointsₚ)
    end

    # Update jumping distribution
    function updatejumping!(path::TTPath, k::Int)
        if path.agepointsₚ[k] != path.agepoints[k]
            path.σⱼtₚ[k] = ℯ * abs(path.agepointsₚ[k] - path.agepoints[k])
        end
        if path.Tpointsₚ[k] != path.Tpoints[k]
            path.σⱼTₚ[k] = ℯ * abs(path.Tpointsₚ[k] - path.Tpoints[k])
        end
        return path
    end

    # Utilities for dealing with kinetic models that wrap other kinetic models
    unwrap(x::Model) = x
    unwrap(x::Union{SDiffusivity,MSDiffusivity}) = x.model
    wrap(x::Model, ::Model) = x
    wrap(x::DiffusivityModel, y::SDiffusivity) = SDiffusivity(x, y.scale, y.scale_logsigma)
    wrap(x::DiffusivityModel, y::MSDiffusivity) = MSDiffusivity(x, y.scale, y.scale_logsigma, y.volume_fraction)

    # Adjust kinetic models
    movekinetics(rng::AbstractRNG, dm::Model, p=0.5) = dm
    function movekinetics(rng::AbstractRNG, rp::RegionalParameters{T}, p=0.5) where {T<:AbstractFloat}
        RegionalParameters(;
            geotherm = (rand(rng)<p) ? exp(log(rp.geotherm)+randn(rng, T)*rp.geotherm_logsigma/4) : rp.geotherm,
            geotherm_logsigma = rp.geotherm_logsigma,
            K0_itm = (rand(rng)<p) ? exp(log(rp.K0_itm)+randn(rng, T)*rp.K0_itm_logsigma/4) : rp.K0_itm,
            K0_itm_logsigma = rp.K0_itm_logsigma,
            Ea_itm = (rand(rng)<p) ? exp(log(rp.Ea_itm)+randn(rng, T)*rp.Ea_itm_logsigma/4) : rp.Ea_itm,
            Ea_itm_logsigma = rp.Ea_itm_logsigma,
            Ea_lambda = (rand(rng)<p) ? exp(log(rp.Ea_lambda)+randn(rng, T)*rp.Ea_lambda_logsigma/4) : rp.Ea_lambda,
            Ea_lambda_logsigma = rp.Ea_lambda_logsigma,
        )
    end
    function movekinetics(rng::AbstractRNG, zdm::ZRDAAM{T}, p=0.5) where {T<:AbstractFloat}
        ZRDAAM(;
            Ea_z = (rand(rng)<p) ? zdm.Ea_z+randn(rng, T)*zdm.Ea_z_sigma/2 : zdm.Ea_z,
            Ea_z_sigma = zdm.Ea_z_sigma,
            D0_z = (rand(rng)<p) ? exp(log(zdm.D0_z)+randn(rng, T)*zdm.D0_z_logsigma/2) : zdm.D0_z,
            D0_z_logsigma = zdm.D0_z_logsigma,
            Ea_N17 = (rand(rng)<p) ? zdm.Ea_N17+randn(rng, T)*zdm.Ea_N17_sigma/2 : zdm.Ea_N17,
            Ea_N17_sigma = zdm.Ea_N17_sigma,
            D0_N17 = (rand(rng)<p) ? exp(log(zdm.D0_N17)+randn(rng, T)*zdm.D0_N17_logsigma/2) : zdm.D0_N17,
            D0_N17_logsigma = zdm.D0_N17_logsigma,
            rmin = (rand(rng)<p) ? reflecting(zdm.rmin + randn(rng, T)*zdm.rmin_sigma/2, 0, 1) : zdm.rmin,
            rmin_sigma = zdm.rmin_sigma,
            # Other parameters that are unchanged:
            lint0 = zdm.lint0,
            SV = zdm.SV,
            Ba = zdm.Ba,
            phi = zdm.phi,
            beta = zdm.beta,
            C0 = zdm.C0,
            C1 = zdm.C1,
            C2 = zdm.C2,
            C3 = zdm.C3,
        )
    end
    function movekinetics(rng::AbstractRNG, adm::RDAAM{T}, p=0.5) where {T<:AbstractFloat}
        rmr0 = (rand(rng)<p) ? reflecting(adm.rmr0 + randn(rng, T)*adm.rmr0_sigma/2, 0, 1) : adm.rmr0
        RDAAM(;
            D0_L = (rand(rng)<p) ? exp(log(adm.D0_L)+randn(rng, T)*adm.D0_L_logsigma/2) : adm.D0_L,
            D0_L_logsigma = adm.D0_L_logsigma,
            Ea_L = (rand(rng)<p) ? adm.Ea_L+randn(rng, T)*adm.Ea_L_sigma/2 : adm.Ea_L,
            Ea_L_sigma = adm.Ea_L_sigma,
            Ea_trap = (rand(rng)<p) ? adm.Ea_trap+randn(rng, T)*adm.Ea_trap_sigma/2 : adm.Ea_trap,
            Ea_trap_sigma = adm.Ea_trap_sigma,
            rmr0 = rmr0,
            rmr0_sigma = adm.rmr0_sigma,
            kappa = adm.kappa_rmr0 - rmr0,
            kappa_rmr0 = adm.kappa_rmr0,
            # Other parameters that are unchanged:
            psi = adm.psi,
            omega = adm.omega,
            etaq = adm.etaq,
            rhoap = adm.rhoap,
            L = adm.L,
            lambdaf = adm.lambdaf,
            lambdaD = adm.lambdaD,
            beta = adm.beta,
            C0 = adm.C0,
            C1 = adm.C1,
            C2 = adm.C2,
            C3 = adm.C3,
        )
    end
    function movekinetics(rng::AbstractRNG, dm::Diffusivity{T}, p=0.5) where {T<:AbstractFloat}
        Diffusivity(;
            D0 = (rand(rng)<p) ? exp(log(dm.D0)+randn(rng, T)*dm.D0_logsigma/2) : dm.D0,
            D0_logsigma = dm.D0_logsigma,
            Ea = (rand(rng)<p) ? exp(log(dm.Ea)+randn(rng, T)*dm.Ea_logsigma/2) : dm.Ea,
            Ea_logsigma = dm.Ea_logsigma,
        )
    end
    function movekinetics(rng::AbstractRNG, dm::MDiffusivity{T,N}, p=0.5) where {T<:AbstractFloat,N}
        MDiffusivity(;
            D0 = ((rand(rng)<p) ? @.(exp(log(dm.D0)+(rand(rng)<2/N)*randn(rng, T)*dm.D0_logsigma/4)) : dm.D0),
            D0_logsigma = dm.D0_logsigma,
            Ea = ((rand(rng)<p) ? @.(exp(log(dm.Ea)+(rand(rng)<2/N)*randn(rng, T)*dm.Ea_logsigma/10)) : dm.Ea),
            Ea_logsigma = dm.Ea_logsigma,
            volume_fraction = dm.volume_fraction,
        )
    end
    movekinetics(rng::AbstractRNG, dm::Union{SDiffusivity,MSDiffusivity}, p=0.05) = wrap(movekinetics(rng, unwrap(dm),p), movewrapperkinetics(rng, dm, p))
    movewrapperkinetics(rng::AbstractRNG, dm::Model, p=0.5) = dm
    function movewrapperkinetics(rng::AbstractRNG, dm::SDiffusivity{T}, p=0.5) where {T}
        SDiffusivity(;
            model = dm.model,
            scale = (rand(rng)<p) ? exp(log(dm.scale)+randn(rng, T)*dm.scale_logsigma/2) : dm.scale,
            scale_logsigma = dm.scale_logsigma,
        )
    end
    function movewrapperkinetics(rng::AbstractRNG, dm::MSDiffusivity{T,N}, p=0.5) where {T,N}
        volume_fraction = if rand(rng)<p
            vf = @. abs(dm.volume_fraction + (rand(rng)<2/N)*randn(rng, T)/N)
            vf ./ sum(vf)
        else
            dm.volume_fraction
        end
        MSDiffusivity(;
            model = dm.model,
            scale = ((rand(rng)<p) ? @.(exp(log(dm.scale)+(rand(rng)<2/N)*randn(rng, T)*dm.scale_logsigma/4)) : dm.scale),
            scale_logsigma = dm.scale_logsigma,
            volume_fraction,
        )
    end
    @generated function movekinetics!(rng::AbstractRNG, damodels::AbstractVector{M}, update::BitVector, p=0.5) where {M<:Model}
        if M isa Union
            # Split the union with if-elseif.. block
            ifblock = Expr(:block)
            current = ifblock
            for Mᵢ in Base.uniontypes(M)
                contents = quote
                    dm::$Mᵢ
                    dmₚ = movekinetics(rng, dm, p)::$Mᵢ
                    # Keep diffusivity models which start identical, identical
                    for j in eachindex(damodels)
                        if update[j]
                            if damodels[j] == dm
                                # Identical models
                                damodels[j] = dmₚ
                                update[j] = false
                            elseif damodels[j] == unwrap(dm)
                                # Model that we wrap
                                damodels[j] = unwrap(dmₚ)
                                update[j] = false 
                            elseif unwrap(damodels[j]) == unwrap(dm)
                                # Model that wraps us (or that wraps same thing as us)
                                damodels[j] = wrap(unwrap(dmₚ), movewrapperkinetics(rng, damodels[j], p))
                                update[j] = false 
                            end
                        end
                    end
                end
                next_branch = Expr(:if, :(dm isa $Mᵢ), contents)
                push!(current.args, next_branch)
                current = next_branch
            end
            return quote
                @assert eachindex(update) == eachindex(damodels)
                fill!(update, true)
                for i in eachindex(damodels)
                    if update[i]
                        dm = damodels[i]
                        $ifblock
                    end
                end
                return damodels
            end
        else
            # Fall back to generic approach
            return quote
                @assert eachindex(update) == eachindex(damodels)
                fill!(update, true)
                for i in eachindex(damodels)
                    if update[i]
                        dm = damodels[i]
                        dmₚ = movekinetics(rng, dm, p)
                        # Keep diffusivity models which start identical, identical
                        for j in eachindex(damodels)
                            if update[j]
                                if damodels[j] == dm
                                    # Identical models
                                    damodels[j] = dmₚ
                                    update[j] = false
                                elseif damodels[j] == unwrap(dm)
                                    # Model that we wrap
                                    damodels[j] = unwrap(dmₚ)
                                    update[j] = false 
                                elseif unwrap(damodels[j]) == unwrap(dm)
                                    # Model that wraps us (or that wraps same thing as us)
                                    damodels[j] = wrap(unwrap(dmₚ), movewrapperkinetics(rng, damodels[j], p))
                                    update[j] = false 
                                end
                            end
                        end
                    end
                end
                return damodels
            end
        end
    end

    # Utility functions to calculate model ages for all chronometers at once
    function model!(chrons::AbstractVector{<:Chronometer{T}}, damodels::AbstractVector{<:Model{T}}, Tsteps::AbstractVector{T}, rp::RegionalParameters{T}=RegionalParameters{T}(); kwargs...) where {T}
        μcalc = zeros(T, size(chrons))
        σcalc =  zeros(T, size(chrons))
        ll = model!(μcalc, σcalc, chrons, damodels, Tsteps, rp; kwargs...)
        return μcalc, σcalc, ll
    end
    model!(μcalc::AbstractVector{T}, σcalc::AbstractVector{T}, chrons::AbstractVector{<:Chronometer{T}}, damodels::AbstractVector{<:Model{T}}, Tsteps::AbstractVector{T}, rp::RegionalParameters{T}=RegionalParameters{T}(); kwargs...) where {T} = model!(Random.default_rng(), falses(size(μcalc)), μcalc, σcalc, chrons, damodels, Tsteps, rp; kwargs...)
    function model!(rng::AbstractRNG, update::BitVector, μcalc::AbstractVector{T}, σcalc::AbstractVector{T}, chrons::AbstractVector{<:Chronometer{T}}, damodels::AbstractVector{<:Model{T}}, Tsteps::AbstractVector{T}, rp::RegionalParameters{T}=RegionalParameters{T}(); 
            rescale::Bool=false,
            rescalesdd::Bool=false,
            rescalemdd::Bool=false,
            redegastracer::Bool=false, 
            stepwisetracerfraction::Bool=true,
            stepagebytime::Bool=true,
            partitiondaughter::Bool=false, 
        ) where {T<:AbstractFloat}
        @assert eachindex(chrons) == eachindex(μcalc) == eachindex(σcalc) == eachindex(damodels)
        # Ttime discretization
        imax = argmax(i->length(tsteps_geol(chrons[i])), eachindex(chrons))
        tsteps = tsteps_geol(chrons[imax])
        @assert issorted(tsteps)
        @static if DEBUG
            if eachindex(tsteps) != eachindex(Tsteps)
                # @info chrons[imax]
                @info tsteps
                @info Tsteps
            end
        end
        @assert eachindex(tsteps) == eachindex(Tsteps) "`tsteps` has indices $(eachindex(tsteps)) while `Tsteps` has indices $(eachindex(Tsteps))"

        # Pre-anneal ZRDAAM samples, if any
        if any(x->isa(unwrap(x),ZRDAAM), damodels)
            iz = findfirst(x->isa(unwrap(x),ZRDAAM), damodels)
            zdm = unwrap(damodels[iz])::ZRDAAM{T}
            anneal!(update, chrons, Union{ZirconHe,PlanarZirconHe}, tsteps, Tsteps, zdm, rp; maxoffset=2.5)
        end
        # Pre-anneal RDAAM samples, if any
        if any(x->isa(unwrap(x),RDAAM), damodels)
            ir = findfirst(x->isa(unwrap(x),RDAAM), damodels)
            adm = unwrap(damodels[ir])::RDAAM{T}
            anneal!(update, chrons, ApatiteHe, tsteps, Tsteps, adm, rp; maxoffset=2.5)
        end

        # Flag any fission track lengths for recalculation
        for i in eachindex(chrons)
            chrons[i] isa FissionTrackLength && (chrons[i].calc .= NaN)
        end

        # Optionally rescale log likelihoods to avoid one chronometer type from dominating the inversion
        scalegar = rescale ? sqrt(count(x->isa(x, Union{SphericalAr, PlanarAr}), chrons)) : one(T)
        scaleghe = rescale ? sqrt(count(x->isa(x, Union{SphericalHe, PlanarHe}), chrons)) : one(T)
        scalezhe = rescale ? sqrt(count(x->isa(x, Union{ZirconHe, PlanarZirconHe}), chrons)) : one(T)
        scaleahe = rescale ? sqrt(count(x->isa(x, ApatiteHe), chrons)) : one(T)
        scalezft = rescale ? sqrt(count(x->isa(x, ZirconFT), chrons)) : one(T)
        scalemft = rescale ? sqrt(count(x->isa(x, MonaziteFT), chrons)) : one(T)
        scaleaft = rescale ? sqrt(count(x->isa(x, ApatiteFT), chrons)) : one(T)
        scaleztl = rescale ? sqrt(count(x->isa(x, ZirconTrackLength), chrons)) : one(T)
        scalemtl = rescale ? sqrt(count(x->isa(x, MonaziteTrackLength), chrons)) : one(T)
        scaleatl = rescale ? sqrt(count(x->isa(x, ApatiteTrackLength), chrons)) : one(T)
        scaleato = rescale ? sqrt(count(x->isa(x, ApatiteTrackLengthOriented), chrons)) : one(T)
        scalevro = rescale ? sqrt(count(x->isa(x, VitriniteRo), chrons)) : one(T)
        
        # Rescale step heating chronometers if either rescale OR rescalesdd/rescalemdd is set
        nsdd = sum(x->(isa(x, SingleDomain) ? count(x.fit) : 0), chrons)
        scalesdd = (rescale | rescalesdd) ? sqrt(nsdd) : one(T)
        nmdd = sum(x->(isa(x, MultipleDomain) ? count(x.fit) : 0), chrons)
        scalemdd = (rescale | rescalemdd) ? sqrt(nmdd) : one(T)

        # Cycle through each Chronometer, model and calculate log likelihood
        ll = zero(T)
        for i in eachindex(chrons)
            c, dm = chrons[i], damodels[i]
            first_index = firstindex(Tsteps) + length(tsteps) - length(tsteps_geol(c))
            Tstepsᵢ = @views(Tsteps[first_index:end])
            if isa(c, SphericalAr) || isa(c, PlanarAr)
                c::Union{SphericalAr{T}, PlanarAr{T}}
                μcalc[i] = modelage(c, Tstepsᵢ, dm::Diffusivity{T}, rp; partitiondaughter)
                ll += nanmax(model_ll(c, σcalc[i])/scalegar, minll(T))
            elseif isa(c, SphericalHe) || isa(c, PlanarHe)
                c::Union{SphericalHe{T}, PlanarHe{T}}
                μcalc[i] = modelage(c, Tstepsᵢ, dm::Diffusivity{T}, rp; partitiondaughter)
                ll += nanmax(model_ll(c, σcalc[i])/scaleghe, minll(T))
            elseif isa(c, ZirconHe) || isa(c, PlanarZirconHe)
                c::Union{ZirconHe{T}, PlanarZirconHe{T}}
                μcalc[i] = modelage(c, Tstepsᵢ, dm::ZirconHeliumModel{T}, rp; partitiondaughter)
                ll += nanmax(model_ll(c, σcalc[i])/scalezhe, minll(T))
            elseif isa(c, ApatiteHe)
                c::ApatiteHe{T}
                μcalc[i] = modelage(c, Tstepsᵢ, dm::ApatiteHeliumModel{T}, rp; partitiondaughter)
                ll += nanmax(model_ll(c, σcalc[i])/scaleahe, minll(T))
            elseif isa(c, ZirconFT)
                c::ZirconFT{T}
                μcalc[i] = modelage(c, Tstepsᵢ, dm::ZirconAnnealingModel{T}, rp)
                ll += nanmax(norm_ll(μcalc[i], σcalc[i], value(c), stdev(c))/scalezft, minll(T))
            elseif isa(c, MonaziteFT)
                c::MonaziteFT{T}
                μcalc[i] = modelage(c, Tstepsᵢ, dm::MonaziteAnnealingModel{T}, rp)
                ll += nanmax(norm_ll(μcalc[i], σcalc[i], value(c), stdev(c))/scalemft, minll(T))
            elseif isa(c, ApatiteFT)
                c::ApatiteFT{T}
                μcalc[i] = modelage(c, Tstepsᵢ, dm::ApatiteAnnealingModel{T}, rp)
                ll += nanmax(norm_ll(μcalc[i], σcalc[i], value(c), stdev(c))/scaleaft, minll(T))
            elseif isa(c, VitriniteRo)
                c::VitriniteRo{T}
                μcalc[i] = modelreflectance(c, Tstepsᵢ, dm::VitriniteReflectanceModel{T}, rp)
                ll += nanmax(norm_ll(μcalc[i], σcalc[i], value(c), stdev(c))/scalevro, minll(T))
            elseif isa(c, ZirconTrackLength)
                c::ZirconTrackLength{T}
                if isnan(first(c.calc))
                    μ, σcalc[i] = modellength(c, Tstepsᵢ, dm::ZirconAnnealingModel{T}, rp)
                else
                    μ, σcalc[i] = c.calc
                end
                μcalc[i] = max(draw_from_population(rng, c, σcalc[i]), zero(T)) # Draw from dist, but cannot be negative
                ll += nanmax(model_ll(c, σcalc[i])/scaleztl, minll(T))
            elseif isa(c, MonaziteTrackLength)
                c::MonaziteTrackLength{T}
                if isnan(first(c.calc))
                    μ, σcalc[i] = modellength(c, Tstepsᵢ, dm::MonaziteAnnealingModel{T}, rp)
                else
                    μ, σcalc[i] = c.calc
                end
                μcalc[i] = max(draw_from_population(rng, c, σcalc[i]), zero(T)) # Draw from dist, but cannot be negative
                ll += nanmax(model_ll(c, σcalc[i])/scalemtl, minll(T))
            elseif isa(c, ApatiteTrackLength)
                c::ApatiteTrackLength{T}
                if isnan(first(c.calc))
                    μ, σcalc[i] = modellength(c, Tstepsᵢ, dm::ApatiteAnnealingModel{T}, rp)
                else
                    μ, σcalc[i] = c.calc
                end
                μcalc[i] = max(draw_from_population(rng, c, σcalc[i]), zero(T)) # Draw from dist, but cannot be negative
                ll += nanmax(model_ll(c, σcalc[i])/scaleatl, minll(T))
            elseif isa(c, ApatiteTrackLengthOriented)
                c::ApatiteTrackLengthOriented{T}
                if isnan(first(c.calc))
                    μ, σcalc[i] = modellength(c, Tstepsᵢ, dm::ApatiteAnnealingModel{T}, rp)
                else
                    μ, σcalc[i] = c.calc
                end
                μcalc[i] = max(draw_from_population(rng, c, σcalc[i]), zero(T)) # Draw from dist, but cannot be negative
                ll += nanmax(model_ll(c, σcalc[i])/scaleato, minll(T))
            elseif isa(c, SingleDomain)
                c::SingleDomain{T, <:Union{ArgonSample{T}, HeliumSample{T}}}
                age, stepage, fraction = modelage(c, Tstepsᵢ, dm::DiffusivityModel{T}, rp; redegastracer, partitiondaughter)
                @assert issorted(fraction) "Degassing fraction is not properly cumulative"
                if redegastracer
                    if stepwisetracerfraction
                        ll += nanmax(stepwise_degassing_ll(c)/scalesdd, minll(T))
                    else
                        ll += nanmax(cumulative_degassing_ll(c)/scalesdd, minll(T))
                    end
                end
                μcalc[i] = draw_from_population(rng, stepage, fraction)
                if stepagebytime
                    ll += nanmax(model_ll_bytime(c, σcalc[i])/scalesdd, minll(T))
                else
                    ll += nanmax(model_ll_byfraction(c, σcalc[i])/scalesdd, minll(T))
                end
            elseif isa(c, MultipleDomain)
                c::MultipleDomain{T, <:Union{ArgonSample{T}, HeliumSample{T}}}
                stepage, fraction = modelage(c, Tstepsᵢ, dm::MultipleDiffusivity{T}, rp; redegastracer, partitiondaughter)
                @assert issorted(fraction) "Degassing fraction is not properly cumulative"
                if redegastracer
                    if stepwisetracerfraction
                        ll += nanmax(stepwise_degassing_ll(c)/scalemdd, minll(T))
                    else
                        ll += nanmax(cumulative_degassing_ll(c)/scalemdd, minll(T))
                    end
                end
                μcalc[i] = draw_from_population(rng, stepage, fraction)
                if stepagebytime
                    ll += nanmax(model_ll_bytime(c, σcalc[i])/scalemdd, minll(T))
                else
                    ll += nanmax(model_ll_byfraction(c, σcalc[i])/scalemdd, minll(T))
                end
            else
                # NaN if not calculated
                μcalc[i] = σcalc[i] = T(NaN)
            end
        end
            
        return ll
    end

## --- Check validity and consistency of temporal discretization

    function checktimediscretization(::Type{T}, agesteps, tsteps=nothing) where {T<:AbstractFloat}
        isnothing(tsteps) && isnothing(agesteps) && error("At least one of `tsteps` or `agesteps` is required")
        isnothing(tsteps) && (tsteps = ((first(agesteps) - step_at(agesteps,1)/2) .- agesteps))
        isnothing(agesteps) && (agesteps = (last(tsteps) + step_at(tsteps, lastindex(tsteps))/2) .- tsteps)
        @assert issorted(tsteps, lt=<=) "`tsteps` must be in strictly increasing order"
        @assert first(tsteps) >= 0 "all `tsteps` must be positive"
        @assert issorted(agesteps, lt=<=, rev=true) "`agesteps` must be in strictly decreasing order"
        @assert last(agesteps) >= 0 "all `agesteps` must be positive"
        @assert eachindex(agesteps) == eachindex(tsteps) "`tsteps` and `agesteps` must have equivalent indices"
        @assert tsteps ≈ (first(agesteps) - step_at(agesteps,1)/2) .- agesteps "`tsteps` and `agesteps` must represent the same chronology"
        return applyeltype(T, agesteps), applyeltype(T, tsteps)
    end

    # Ensure a specific element type
    applyeltype(::Type{T}, x::AbstractArray{T}) where {T} = x
    applyeltype(::Type{T}, x::AbstractArray) where {T} = T.(x)
    applyeltype(::Type{T}, x::OrdinalRange) where {T} = range(T(first(x)), T(last(x)), length(x))

## --- Extracting things from KineticResults

    # Query Diffusivities and MDDiffusivities from a KineticResult
    function Diffusivity(kr::KineticResult)
        any(x->isa(x, Diffusivity), kr) || return nothing
        ia = findall(x->isa(x, Diffusivity), kr[:,1])
        return collect(kr[ia,:]')
    end
    function MDiffusivity(kr::KineticResult)
        any(x->isa(x, MDiffusivity), kr) || return nothing
        ia = findall(x->isa(x, MDiffusivity), kr[:,1])
        return collect(kr[ia,:]')
    end

## --- End of File
