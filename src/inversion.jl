    """
    ```julia
    MCMC(chrons::AbstractVector{<:Chronometer}, damodels::AbstractVector{<:Model}, params::NamedTuple, boundary::Boundary, [constraint::Constraint], [detail::DetailInterval]; 
        rp::RegionalParameters = RegionalParameters(),
        rng::AbstractRNG = Random.default_rng(),
        callback = Returns(nothing),
    )
    ```
    Markov chain Monte Carlo time-Temperature inversion of the thermochronometric chrons 
    specified as a vector `chrons` of `Chronometer` objects (`ZirconHe`, `ApatiteHe`, 
    `ApatiteFT`, etc.) and model parameters specified by the named tuple `params`.

    Returns a `TTResult` object containing posterior time-temperature paths,

    `callback` is called after each step, of the burn-in and of the collection, with a named tuple of the `stage`
    (`:burnin` or `:collection`), the step `n` of `nsteps`, the log likelihood `ll`, the number of model points `npoints`
    and the current t-T `path`, which it must not modify. To plot the t-T paths live, load Plots and give
    `callback = liveplot()`.

    See also `MCMC_varkinetics` for a variant with variable diffusion kinetics.

    ## Examples
    ```julia
    tT = MCMC(chrons::NamedTuple, params::NamedTuple, constraint::Constraint, boundary::Boundary, [detail::DetailInterval])
    ```
    """
    function MCMC(dataset::NamedTuple, params::NamedTuple, boundary::Boundary{T}, constraint::Constraint{T}=Constraint(T), detail::DetailInterval{T}=DetailInterval(T); kwargs...) where {T <: AbstractFloat}
        chrons, damodels = chronometers(T, dataset, params)
        MCMC(chrons, damodels, params, boundary, constraint, detail; kwargs...)
    end
    function MCMC(chrons::AbstractVector{<:Chronometer{T}}, damodels::AbstractVector{<:Model{T}}, params::NamedTuple, boundary::Boundary{T}, constraint::Constraint{T}=Constraint(T), detail::DetailInterval{T}=DetailInterval(T); 
            rp::RegionalParameters{T} = RegionalParameters{T}(),
            rng::AbstractRNG = Random.default_rng(),
            callback::F = Returns(nothing),
        ) where {T <: AbstractFloat, F}
        # Process inputs
        burnin = (haskey(params, :burnin) ? params.burnin : 5*10^5)::Int
        nsteps = (haskey(params, :nsteps) ? params.nsteps : 10^6)::Int
        minpoints = (haskey(params, :minpoints) ? params.minpoints : 1)::Int
        maxpoints = (haskey(params, :maxpoints) ? params.maxpoints : 50)::Int
        npoints = (haskey(params, :npoints) ? params.npoints : minpoints)::Int
        npoints = max(npoints, detail.minpoints+1)
        totalpoints = maxpoints + boundary.npoints + constraint.npoints::Int
        dynamicjumping = (haskey(params, :dynamicjumping) ? params.dynamicjumping : false)::Bool
        rescale = (haskey(params, :rescale) ? params.rescale : false)::Bool
        rescalesdd = (haskey(params, :rescalesdd) ? params.rescalesdd : false)::Bool
        rescalemdd = (haskey(params, :rescalemdd) ? params.rescalemdd : true)::Bool
        partitiondaughter = (haskey(params, :partitiondaughter) ? params.partitiondaughter : false)::Bool
        dTmax = T(haskey(params, :dTmax) ? params.dTmax : 10)::T
        dTmax_sigma = T(haskey(params, :dTmax_sigma) ? params.dTmax_sigma : dTmax/4)::T
        agesteps = applyeltype(T, params.agesteps)
        @assert issorted(agesteps, lt=<=, rev=true) "`agesteps` must be in strictly decreasing order"
        @assert last(agesteps) >= 0 "all `agesteps` must be positive"
        σmodel = T(haskey(params, :σmodel) ? params.σmodel : 1)::T
        σcalc = (haskey(params, :σcalc) ? params.σcalc : fill(σmodel, length(chrons)))::Vector{T}
        μcalc = zeros(T, length(chrons))::Vector{T}
        @assert eachindex(σcalc) == eachindex(μcalc) == eachindex(chrons)
        T0annealing = T(haskey(params, :T0annealing) ? params.T0annealing : 1)::T
        λannealing = T(haskey(params, :λannealing) ? params.λannealing : 7/burnin)::T
        redegastracer = false # Not required as diffusion parameters don't change

        log_chronometers(chrons)

        # Struct to hold t-T path proposals and related variables
        path = TTPath(agesteps, constraint, boundary, detail, maxpoints)
        update = falses(size(damodels))

        # Variables to hold proposals
        npointsₚ = npoints
        μcalcₚ = copy(μcalc)::Vector{T}
        σcalcₚ = copy(σcalc)::Vector{T}
        
        # Initial propopsal
        initialproposal!(rng, path, npoints) 

        # Log-likelihood for initial proposal
        ll = llₚ = model!(rng, update, μcalc, σcalc, chrons, damodels, path.Tsteps, rp; 
            rescale, rescalesdd, rescalemdd, redegastracer, partitiondaughter) + 
            diff_ll(path.Tsteps, dTmax, dTmax_sigma)

        # Proposal probabilities (must sum to 1)
        p_move = 0.64
        p_birth = 0.15 # Must equal p_death
        p_death = 0.15 # Must equal p_birth
        p_bounds = 0.06
        @assert p_move + p_birth + p_death + p_bounds ≈ 1
        @assert p_birth == p_death

        # Prepare and run burnin
        bprogress = Progress(burnin, desc="MCMC burn-in ($(burnin) steps)")
        progress_interval = ceil(Int,sqrt(burnin))
        for n = 1:burnin
            @label brestart

            # Copy proposal from last accepted solution
            resetproposal!(path)
            npointsₚ = npoints
            copyto!(σcalcₚ, σcalc)

            # Randomly choose an option and point (if applicable) to adjust
            r = rand(rng)
            k = rand(rng, Base.OneTo(npoints))

            # Adjust the proposal
            if r <= p_move
                # Move one t-T point
                movepoint!(rng, path, k, npointsₚ)

            elseif (r <= p_move+p_birth) && (npoints < maxpoints)
                # Birth: add a new model point
                k = npointsₚ = npoints + 1
                addpoint!(rng, path, k, npointsₚ)

            elseif (r <= p_move+p_birth+p_death) && (r > p_move+p_birth) && (npoints > max(minpoints, detail.minpoints))
                # Death: remove a model point
                replacepoint!(path, k, npointsₚ)
                npointsₚ -= 1

            elseif (r <= p_move+p_birth+p_death+p_bounds)
                # Move the temperatures of the starting and ending boundaries
                # If there's an imposed unconformity or other t-T constraint, adjust within bounds
                movebounds!(rng, path)

            end

            # Ensure we have enough points in the "detail" interval, if any
            if detail.minpoints > 0
                (proposeddetail(path, npointsₚ, detail) < mindetail(path, npoints, detail)) && @goto brestart
            end

            # Calculate interpolated proposed t-T path
            collectproposal!(path, npointsₚ)

            # Calculate model ages for each grain, log likelihood of proposal
            llₚ = model!(rng, update, μcalcₚ, σcalcₚ, chrons, damodels, path.Tsteps, rp; rescale, rescalesdd, rescalemdd, redegastracer, partitiondaughter)
            llₚ += diff_ll(path.Tsteps, dTmax, dTmax_sigma)

            # Accept or reject proposal based on likelihood
            if log(rand(rng)) < (llₚ - ll) / simannealT(n, T0annealing, λannealing)
                # Update the currently accepted proposal
                dynamicjumping && r < p_move && updatejumping!(path, k)
                acceptproposal!(path)
                ll = llₚ
                npoints = npointsₚ
                copyto!(μcalc, μcalcₚ)
                copyto!(σcalc, σcalcₚ)
            end

            # Update progress meter every `progress_interval` steps
            (mod(n, progress_interval) == 0) && update!(bprogress, n)

            # Optionally follow the inversion, e.g. to plot t-T paths live (see `liveplot`)
            callback((; stage=:burnin, n, nsteps=burnin, ll, npoints, path))
        end
        finish!(bprogress)

        # Distributions to populate
        tpointdist = fill(T(NaN), totalpoints, nsteps)
        Tpointdist = fill(T(NaN), totalpoints, nsteps)
        ndist = zeros(Int, nsteps)
        resultdist = fill(T(NaN), length(chrons), nsteps)
        σⱼtdist = zeros(T, nsteps)
        σⱼTdist = zeros(T, nsteps)
        lldist = zeros(T, nsteps)
        acceptancedist = falses(nsteps)

        # Prepare and run collection
        progress = Progress(nsteps, desc="MCMC collection ($(nsteps) steps):")
        progress_interval = ceil(Int,sqrt(nsteps))
        for n = 1:nsteps
            @label crestart

            # Copy proposal from last accepted solution
            resetproposal!(path)
            npointsₚ = npoints
            copyto!(σcalcₚ, σcalc)

            # Randomly choose an option and point (if applicable) to adjust
            r = rand(rng)
            k = rand(rng, Base.OneTo(npoints))

            # Adjust the proposal
            if r <= p_move
                # Move one t-T point
                movepoint!(rng, path, k, npointsₚ)

            elseif (r <= p_move+p_birth) && (npoints < maxpoints)
                # Birth: add a new model point
                k = npointsₚ = npoints + 1
                addpoint!(rng, path, k, npointsₚ)

            elseif (r <= p_move+p_birth+p_death) && (r > p_move+p_birth) && (npoints > max(minpoints, detail.minpoints))
                # Death: remove a model point
                replacepoint!(path, k, npointsₚ)
                npointsₚ -= 1

            elseif (r <= p_move+p_birth+p_death+p_bounds)
                # Move the temperatures of the starting and ending boundaries
                # If there's an imposed unconformity or other t-T constraint, adjust within bounds
                movebounds!(rng, path)

            end
            
            # Ensure we have enough points in the "detail" interval, if any
            if detail.minpoints > 0
                (proposeddetail(path, npointsₚ, detail) < mindetail(path, npoints, detail)) && @goto crestart
            end

            # Calculate interpolated proposed t-T path
            collectproposal!(path, npointsₚ)

            # Calculate model ages for each grain, log likelihood of proposal
            llₚ = model!(rng, update, μcalcₚ, σcalcₚ, chrons, damodels, path.Tsteps, rp; rescale, rescalesdd, rescalemdd, redegastracer, partitiondaughter)
            llₚ += diff_ll(path.Tsteps, dTmax, dTmax_sigma)

            # Accept or reject proposal based on likelihood
            if log(rand(rng)) < (llₚ - ll)
                # Update the currently accepted proposal
                dynamicjumping && r < p_move && updatejumping!(path, k)
                acceptproposal!(path)
                ll = llₚ
                npoints = npointsₚ                
                copyto!(μcalc, μcalcₚ)
                copyto!(σcalc, σcalcₚ)

                # Not critical to the function of the MCMC loop, but critical for recording stationary distribution!
                acceptancedist[n] = true
            end

            # Record results for analysis and troubleshooting
            lldist[n] = ll
            ndist[n] = npoints # distribution of # of points
            σⱼtdist[n] = path.σⱼt[k]
            σⱼTdist[n] = path.σⱼT[k]
            resultdist[:,n] .= μcalc # distribution of He ages

            # This is the actual output we want -- the distribution of t-T paths (t path is always identical)
            collectto!(view(tpointdist, :, n), view(path.agepoints, Base.OneTo(npoints)), path.boundary.agepoints, path.constraint.agepoints)
            collectto!(view(Tpointdist, :, n), view(path.Tpoints, Base.OneTo(npoints)), path.boundary.Tpoints, path.constraint.Tpoints)

            # Update progress meter every `progress_interval` steps
            (mod(n, progress_interval) == 0) && update!(progress, n)

            # Optionally follow the inversion, e.g. to plot t-T paths live (see `liveplot`)
            callback((; stage=:collection, n, nsteps, ll, npoints, path))
        end
        finish!(progress)

        ttresult = TTResult(
            agesteps,
            tpointdist, 
            Tpointdist, 
            ndist, 
            resultdist, 
            σⱼtdist, 
            σⱼTdist, 
            lldist, 
            acceptancedist,
        )
        return ttresult
    end


    """
    ```julia
    MCMC_varkinetics(chrons::AbstractVector{<:Chronometer}, damodels::AbstractVector{<:Model}, params::NamedTuple, boundary::Boundary, [constraint::Constraint], [detail::DetailInterval]; 
        rp::RegionalParameters = RegionalParameters(),
        rng::AbstractRNG = Random.default_rng(),
        callback = Returns(nothing),
    )
    ```
    Markov chain Monte Carlo time-Temperature inversion of the thermochronometric chrons 
    specified as a vector `chrons` of `Chronometer` objects (`ZirconHe`, `ApatiteHe`, 
    `ApatiteFT`, etc.) and model parameters specified by the named tuple `params`, 
    with variable diffusion kinetics.

    Returns a `TTResult` object containing posterior time-temperature paths,

    `callback` is called after each step, of the burn-in and of the collection, with a named tuple of the `stage`
    (`:burnin` or `:collection`), the step `n` of `nsteps`, the log likelihood `ll`, the number of model points `npoints`
    and the current t-T `path`, which it must not modify. To plot the t-T paths live, load Plots and give
    `callback = liveplot()`.
    and a `KineticResult` object containing the posterior kinetic parameters.

    See also `MCMC` for a variant with constant diffusion kinetics.

    ## Examples
    ```julia
    tT, kinetics = MCMC_varkinetics(chrons::NamedTuple, params::NamedTuple, constraint::Constraint, boundary::Boundary, [detail::DetailInterval])
    ```
    """
    function MCMC_varkinetics(dataset::NamedTuple, params::NamedTuple, boundary::Boundary{T}, constraint::Constraint{T}=Constraint(T), detail::DetailInterval{T}=DetailInterval(T); kwargs...) where {T <: AbstractFloat}
        chrons, damodels = chronometers(T, dataset, params)
        MCMC_varkinetics(chrons, damodels, params, boundary, constraint, detail; kwargs...)
    end
    function MCMC_varkinetics(chrons::AbstractVector{<:Chronometer{T}}, damodels::AbstractVector{<:Model{T}}, params::NamedTuple, boundary::Boundary{T}, constraint::Constraint{T}=Constraint(T), detail::DetailInterval{T}=DetailInterval(T); 
            rp::RegionalParameters{T} = RegionalParameters{T}(),
            rng::AbstractRNG = Random.default_rng(),
            callback::F = Returns(nothing),
        ) where {T <: AbstractFloat, F}
        # Process inputs
        burnin = (haskey(params, :burnin) ? params.burnin : 5*10^5)::Int
        nsteps = (haskey(params, :nsteps) ? params.nsteps : 10^6)::Int
        minpoints = (haskey(params, :minpoints) ? params.minpoints : 1)::Int
        maxpoints = (haskey(params, :maxpoints) ? params.maxpoints : 50)::Int
        npoints = (haskey(params, :npoints) ? params.npoints : minpoints)::Int
        npoints = max(npoints, detail.minpoints+1)
        totalpoints = maxpoints + boundary.npoints + constraint.npoints::Int
        dynamicjumping = (haskey(params, :dynamicjumping) ? params.dynamicjumping : false)::Bool
        rescale = (haskey(params, :rescale) ? params.rescale : false)::Bool
        rescalesdd = (haskey(params, :rescalesdd) ? params.rescalesdd : false)::Bool
        rescalemdd = (haskey(params, :rescalemdd) ? params.rescalemdd : true)::Bool
        stepwisetracerfraction = (haskey(params, :stepwisetracerfraction) ? params.stepwisetracerfraction : true)::Bool
        partitiondaughter = (haskey(params, :partitiondaughter) ? params.partitiondaughter : false)::Bool
        dTmax = T(haskey(params, :dTmax) ? params.dTmax : 10)::T
        dTmax_sigma = T(haskey(params, :dTmax_sigma) ? params.dTmax_sigma : dTmax/4)::T
        agesteps = applyeltype(T, params.agesteps)
        @assert issorted(agesteps, lt=<=, rev=true) "`agesteps` must be in strictly decreasing order"
        @assert last(agesteps) >= 0 "all `agesteps` must be positive"
        σmodel = T(haskey(params, :σmodel) ? params.σmodel : 1)::T
        σcalc = (haskey(params, :σcalc) ? params.σcalc : fill(σmodel, length(chrons)))::Vector{T}
        μcalc = zeros(T, length(chrons))::Vector{T}
        @assert eachindex(σcalc) == eachindex(μcalc) == eachindex(chrons)
        T0annealing = T(haskey(params, :T0annealing) ? params.T0annealing : 1)::T
        λannealing = T(haskey(params, :λannealing) ? params.λannealing : 7/burnin)::T
        redegastracer = true # Required when we are co-inverting for diffusion parameters in _varkinetics inversions

        log_chronometers(chrons)

        # Struct to hold t-T path proposals and related variables
        path = TTPath(agesteps, constraint, boundary, detail, maxpoints)
        update = falses(size(damodels))

        # Variables to hold proposals
        npointsₚ = npoints
        μcalcₚ = copy(μcalc)::Vector{T}
        σcalcₚ = copy(σcalc)::Vector{T}
        damodels₀ = damodels
        damodels = copy(damodels)
        damodelsₚ = copy(damodels)
        rpₚ = rp₀ = rp

        # Initial propopsal
        initialproposal!(rng, path, npoints)

        # Log-likelihood for initial proposal
        ll = llₚ = model!(rng, update, μcalc, σcalc, chrons, damodels, path.Tsteps, rp; 
            rescale, rescalesdd, rescalemdd, redegastracer, stepwisetracerfraction, partitiondaughter) + 
            diff_ll(path.Tsteps, dTmax, dTmax_sigma) + 
            kinetic_ll!(update, damodelsₚ, damodels₀) + kinetic_ll(rpₚ, rp₀)
        
        # Proposal probabilities (must sum to 1)
        p_move = 0.6
        p_birth = 0.14 # Must equal p_death
        p_death = 0.14 # Must equal p_birth
        p_bounds = 0.06
        p_kinetics = 0.06
        @assert p_move + p_birth + p_death + p_bounds + p_kinetics ≈ 1
        @assert p_birth == p_death

        # Prepare and run burnin
        bprogress = Progress(burnin, desc="MCMC burn-in ($(burnin) steps)")
        progress_interval = ceil(Int,sqrt(burnin))
        for n = 1:burnin
            @label brestart

            # Copy proposal from last accepted solution
            resetproposal!(path)
            npointsₚ = npoints
            copyto!(σcalcₚ, σcalc)
            copyto!(damodelsₚ, damodels)
            rpₚ = rp

            # Randomly choose an option and point (if applicable) to adjust
            r = rand(rng)
            k = rand(rng, Base.OneTo(npoints))

            # Adjust the proposal
            if r <= p_move
                # Move one t-T point
                movepoint!(rng, path, k, npointsₚ)

            elseif (r <= p_move+p_birth) && (npoints < maxpoints)
                # Birth: add a new model point
                k = npointsₚ = npoints + 1
                addpoint!(rng, path, k, npointsₚ)

            elseif (r <= p_move+p_birth+p_death) && (r > p_move+p_birth) && (npoints > max(minpoints, detail.minpoints))
                # Death: remove a model point
                replacepoint!(path, k, npointsₚ)
                npointsₚ -= 1

            elseif (r <= p_move+p_birth+p_death+p_bounds)
                # Move the temperatures of the starting and ending boundaries
                # If there's an imposed unconformity or other t-T constraint, adjust within bounds
                movebounds!(rng, path)

            elseif (r <= p_move+p_birth+p_death+p_bounds+p_kinetics)
                # Adjust kinetic parameters, one at a time
                movekinetics!(rng, damodelsₚ, update)
                rpₚ = movekinetics(rng, rpₚ)

            end

            # Recalculate interpolated proposed t-T path
            collectproposal!(path, npointsₚ)

            # Ensure we have enough points in the "detail" interval, if any
            if detail.minpoints > 0
                (proposeddetail(path, npointsₚ, detail) < mindetail(path, npoints, detail)) && @goto brestart
            end
               
            # Calculate model ages for each grain, log likelihood of proposal
            llₚ = model!(rng, update, μcalcₚ, σcalcₚ, chrons, damodelsₚ, path.Tsteps, rpₚ; rescale, rescalesdd, rescalemdd, redegastracer, stepwisetracerfraction, partitiondaughter)
            llₚ += diff_ll(path.Tsteps, dTmax, dTmax_sigma)
            llₚ += kinetic_ll!(update, damodelsₚ, damodels₀) + kinetic_ll(rpₚ, rp₀)

            # Accept or reject proposal based on likelihood
            if log(rand(rng)) < (llₚ - ll) / simannealT(n, T0annealing, λannealing) 
                # Update the currently accepted proposal
                dynamicjumping && r < p_move && updatejumping!(path, k)
                acceptproposal!(path)
                npoints = npointsₚ
                copyto!(μcalc, μcalcₚ)
                copyto!(σcalc, σcalcₚ)
                ll = llₚ

                # Kinetics
                copyto!(damodels, damodelsₚ)
                rp = rpₚ
            end

            # Update progress meter every `progress_interval` steps
            (mod(n, progress_interval) == 0) && update!(bprogress, n)

            # Optionally follow the inversion, e.g. to plot t-T paths live (see `liveplot`)
            callback((; stage=:burnin, n, nsteps=burnin, ll, npoints, path))
        end
        finish!(bprogress)

        # Distributions to populate
        tpointdist = fill(T(NaN), totalpoints, nsteps)
        Tpointdist = fill(T(NaN), totalpoints, nsteps)
        resultdist = fill(T(NaN), length(chrons), nsteps)
        ndist = zeros(Int, nsteps)
        σⱼtdist = zeros(T, nsteps)
        σⱼTdist = zeros(T, nsteps)
        lldist = zeros(T, nsteps)
        acceptancedist = falses(nsteps)
        dmdist = similar(damodels, length(unique(damodels)), nsteps)
        rpdist = fill(rp, nsteps)

        # Prepare and run collection
        progress = Progress(nsteps, desc="MCMC collection ($(nsteps) steps):")
        progress_interval = ceil(Int,sqrt(nsteps))
        for n = 1:nsteps
            @label crestart

            # Copy proposal from last accepted solution
            resetproposal!(path)
            npointsₚ = npoints
            copyto!(σcalcₚ, σcalc)
            copyto!(damodelsₚ, damodels)
            rpₚ = rp

            # Randomly choose an option and point (if applicable) to adjust
            r = rand(rng)
            k = rand(rng, Base.OneTo(npoints))

            # Adjust the proposal
            if r <= p_move
                # Move one t-T point
                movepoint!(rng, path, k, npointsₚ)

            elseif (r <= p_move+p_birth) && (npoints < maxpoints)
                # Birth: add a new model point
                k = npointsₚ = npoints + 1
                addpoint!(rng, path, k, npointsₚ)

            elseif (r <= p_move+p_birth+p_death) && (r > p_move+p_birth) && (npoints > max(minpoints, detail.minpoints))
                # Death: remove a model point
                replacepoint!(path, k, npointsₚ)
                npointsₚ -= 1

            elseif (r <= p_move+p_birth+p_death+p_bounds)
                # Move the temperatures of the starting and ending boundaries
                # If there's an imposed unconformity or other t-T constraint, adjust within bounds
                movebounds!(rng, path)

            elseif (r <= p_move+p_birth+p_death+p_bounds+p_kinetics)
                # Adjust kinetic parameters, one at a time
                movekinetics!(rng, damodelsₚ, update)
                rpₚ = movekinetics(rng, rpₚ)

            end

            # Recalculate interpolated proposed t-T path
            collectproposal!(path, npointsₚ)
            
            # Ensure we have enough points in the "detail" interval, if any
            if detail.minpoints > 0
                (proposeddetail(path, npointsₚ, detail) < mindetail(path, npoints, detail)) && @goto crestart
            end

            # Calculate model ages for each grain, log likelihood of proposal
            llₚ = model!(rng, update, μcalcₚ, σcalcₚ, chrons, damodelsₚ, path.Tsteps, rpₚ; rescale, rescalesdd, rescalemdd, redegastracer, stepwisetracerfraction, partitiondaughter)
            llₚ += diff_ll(path.Tsteps, dTmax, dTmax_sigma)
            llₚ += kinetic_ll!(update, damodelsₚ, damodels₀) + kinetic_ll(rpₚ, rp₀)

            # Accept or reject proposal based on likelihood
            if log(rand(rng)) < (llₚ - ll)
                # Update the currently accepted proposal
                dynamicjumping && r < p_move && updatejumping!(path, k)
                acceptproposal!(path)
                npoints = npointsₚ
                copyto!(μcalc, μcalcₚ)
                copyto!(σcalc, σcalcₚ)
                ll = llₚ

                # Not critical to the function of the MCMC loop, but critical for recording stationary distribution!
                acceptancedist[n] = true

                # Kinetics
                copyto!(damodels, damodelsₚ)
                rp = rpₚ
            end

            # Record results for analysis and troubleshooting
            lldist[n] = ll
            ndist[n] = npoints # distribution of # of points
            σⱼtdist[n] = path.σⱼt[k]
            σⱼTdist[n] = path.σⱼT[k]
            resultdist[:,n] .= μcalc # distribution of He ages
            copyunique!(@views(dmdist[:,n]), damodels)
            rpdist[n] = rp

            # This is the actual output we want -- the distribution of t-T paths (t path is always identical)
            collectto!(view(tpointdist, :, n), view(path.agepoints, Base.OneTo(npoints)), path.boundary.agepoints, path.constraint.agepoints)
            collectto!(view(Tpointdist, :, n), view(path.Tpoints, Base.OneTo(npoints)), path.boundary.Tpoints, path.constraint.Tpoints)

            # Update progress meter every `progress_interval` steps
            (mod(n, progress_interval) == 0) && update!(progress, n)

            # Optionally follow the inversion, e.g. to plot t-T paths live (see `liveplot`)
            callback((; stage=:collection, n, nsteps, ll, npoints, path))
        end
        finish!(progress)

        ttresult = TTResult(
            agesteps,
            tpointdist, 
            Tpointdist, 
            ndist, 
            resultdist, 
            σⱼtdist, 
            σⱼTdist, 
            lldist, 
            acceptancedist,
        )
        kineticresult = KineticResult(
            dmdist,
            rpdist,
        )
        return ttresult, kineticresult
    end


    """
    ```julia
    image_from_paths(tT::TTResult; 
        xresolution::Int=1800, 
        yresolution::Int=1200, 
        xrange = nanextrema(tT.tpointdist), 
        yrange = nanextrema(tT.Tpointdist), 
    )
    ```
    Produce a 2d image (histogram) of path densities given a `TTResult`
    
    ```julia
    julia> imgcounts, xq, yq = image_from_paths(tT; xrange=boundary.agepoints, yrange=boundary.T₀)
    ```
    """
    function image_from_paths(tT::TTResult;
            xresolution::Int = 1800, 
            yresolution::Int = 1200, 
            xrange = nanextrema(tT.tpointdist), 
            yrange = nanextrema(tT.Tpointdist), 
            kwargs...,
        )
        image_from_paths(tT.tpointdist, tT.Tpointdist; xresolution, yresolution, xrange, yrange, kwargs...)
    end
    function image_from_paths!(tT::TTResult;
            xresolution::Int = 1800, 
            yresolution::Int = 1200, 
            xrange = nanextrema(tT.tpointdist), 
            yrange = nanextrema(tT.Tpointdist), 
            kwargs...,
        )
        image_from_paths!(tT.tpointdist, tT.Tpointdist; xresolution, yresolution, xrange, yrange, kwargs...)
    end

    # The messages at the start of an inversion, on what the chronometers are. They are made small: the types of the elements of `chrons` can be many (a union of all the kinds that there are), and code that
    # asks about each of them for each message (`count(x->isa(x, T), chrons)` seventeen times, and an `@info` each) was larger than all the rest of `MCMC` together, which is more than a browser accepts as a
    # function when it is compiled to WebAssembly. So the chronometers are counted by one loop (each `isa` is a constant for the type of an element), and the messages are one `@info`, in a function that the others call
    @noinline report_chronometers(what, n, kind) = @info "Inverting for $what of $n $kind"
    @noinline function log_chronometers(chrons)
        n = zeros(Int, 17)
        for c in chrons
            n[1] += c isa Union{ZirconHe, PlanarZirconHe}
            n[2] += c isa ApatiteHe
            n[3] += c isa SphericalHe
            n[4] += c isa PlanarHe
            n[5] += c isa ZirconFT
            n[6] += c isa MonaziteFT
            n[7] += c isa ApatiteFT
            n[8] += c isa ApatiteTrackLengthOriented
            n[9] += c isa ApatiteTrackLength
            n[10] += c isa VitriniteRo
            n[11] += c isa ZirconTrackLength
            n[12] += c isa MonaziteTrackLength
            n[13] += c isa SphericalAr
            n[14] += c isa PlanarAr
            n[15] += c isa SingleDomain{<:AbstractFloat, <:HeliumSample}
            n[16] += c isa SingleDomain{<:AbstractFloat, <:ArgonSample}
            n[17] += c isa MultipleDomain
        end
        n[1] > 0 && report_chronometers("He ages", n[1], "zircons")
        n[2] > 0 && report_chronometers("He ages", n[2], "apatites")
        n[3] > 0 && report_chronometers("He ages", n[3], "generic spherical He chronometers")
        n[4] > 0 && report_chronometers("He ages", n[4], "generic planar slab He chronometers")
        n[5] > 0 && report_chronometers("fission track ages", n[5], "zircons")
        n[6] > 0 && report_chronometers("fission track ages", n[6], "monazites")
        n[7] > 0 && report_chronometers("fission track ages", n[7], "apatites")
        n[8] > 0 && report_chronometers("track lengths", n[8], "oriented apatite fission tracks")
        n[9] > 0 && report_chronometers("track lengths", n[9], "apatite fission tracks")
        n[10] > 0 && report_chronometers("vitrinite reflectance", n[10], "samples")
        n[11] > 0 && report_chronometers("track lengths", n[11], "zircon fission tracks")
        n[12] > 0 && report_chronometers("track lengths", n[12], "monazite fission tracks")
        n[13] > 0 && report_chronometers("Ar ages", n[13], "generic spherical Ar chronometers")
        n[14] > 0 && report_chronometers("Ar ages", n[14], "generic planar slab Ar chronometers")
        n[15] > 0 && report_chronometers("ages", n[15], "step heating He-4/He-3 chronometers")
        n[16] > 0 && report_chronometers("ages", n[16], "step heating Ar-40/Ar-39 chronometers")
        n[17] > 0 && report_chronometers("ages", n[17], "multiple domain diffusion chronometers")
        return nothing
    end