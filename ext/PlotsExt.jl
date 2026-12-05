module PlotsExt

    using Thermochron
    using Plots

    # Plot chronometers in general
    Plots.plot(y::Vector{<:Chronometer}, args...; framestyle=:box, kwargs...) = plot!(plot(), y, args...; framestyle, kwargs...)
    Plots.plot(x, y::Vector{<:Chronometer}, args...; framestyle=:box, kwargs...) = plot!(plot(), x, y, args...; framestyle, kwargs...)
    Plots.plot(x::Vector{<:Chronometer}, y::Vector{<:Chronometer}, args...; framestyle=:box, kwargs...) = plot!(plot(), x, y, args...; framestyle, kwargs...)
    for P in (Plots.Plot, Plots.Subplot)
        @eval Plots.plot!(hdl::($P), y::Vector{<:Chronometer}; framestyle=:box, kwargs...) = plot!(hdl, Thermochron.value.(y); yerror=2*Thermochron.stdev.(y), framestyle, kwargs...)
        @eval Plots.plot!(hdl::($P), x, y::Vector{<:Chronometer}; framestyle=:box, kwargs...) = plot!(hdl, x, Thermochron.value.(y); yerror=2*Thermochron.stdev.(y), framestyle, kwargs...)
        @eval Plots.plot!(hdl::($P), x::Vector{<:Chronometer}, y; framestyle=:box, kwargs...) = plot!(hdl, Thermochron.value.(x), y; xerror=2*Thermochron.stdev.(x), framestyle, kwargs...)
        @eval Plots.plot!(hdl::($P), x::Vector{<:Chronometer}, y::Vector{<:Chronometer}; framestyle=:box, kwargs...) = plot!(hdl, Thermochron.value.(x), Thermochron.value.(y); xerror=2*Thermochron.stdev.(x), yerror=2*Thermochron.stdev.(y), framestyle, kwargs...)
    end

    # Age-eU plots
    Thermochron.ageeuplot(x::Vector{<:Chronometer}, args...; framestyle=:box, xlabel="eU [ppm]", ylabel="Age [Ma]", kwargs...) = ageeuplot!(plot(), x, args...; framestyle, xlabel, ylabel, kwargs...)
    Thermochron.ageeuplot!(hdl::Plots.Plot, x::Vector{<:Chronometer}; seriestype=:scatter, mscolor=:auto, kwargs...) = plot!(hdl, Thermochron.eU.(x), Thermochron.value.(x); yerror=2*Thermochron.stdev.(x), seriestype, mscolor, kwargs...)
    Thermochron.ageeuplot!(hdl::Plots.Subplot, x::Vector{<:Chronometer}; seriestype=:scatter, mscolor=:auto, kwargs...) = plot!(hdl, Thermochron.eU.(x), Thermochron.value.(x); yerror=2*Thermochron.stdev.(x), seriestype, mscolor, kwargs...)

    # Age-size plots
    Thermochron.agesizeplot(x::Vector{<:Chronometer}, args...; framestyle=:box, xlabel="Radius [μm]", ylabel="Age [Ma]", kwargs...) = agesizeplot!(plot(), x, args...; framestyle, xlabel, ylabel, kwargs...)
    Thermochron.agesizeplot!(hdl::Plots.Plot, x::Vector{<:Chronometer}; seriestype=:scatter, mscolor=:auto, kwargs...) = plot!(hdl, Thermochron.radius.(x), Thermochron.value.(x); yerror=2*Thermochron.stdev.(x), seriestype, mscolor, kwargs...)
    Thermochron.agesizeplot!(hdl::Plots.Subplot, x::Vector{<:Chronometer}; seriestype=:scatter, mscolor=:auto, kwargs...) = plot!(hdl, Thermochron.radius.(x), Thermochron.value.(x); yerror=2*Thermochron.stdev.(x), seriestype, mscolor, kwargs...)

    # Error boxes for Ar-Ar age spectra
    Thermochron.errorbox(xc::AbstractVector, y::AbstractVector, t::BitVector=trues(length(y)); kwargs...) = errorbox!(plot(), xc, y, t; kwargs...)
    function Thermochron.errorbox!(hdl::Union{Plots.Plot, Plots.Subplot}, xc::AbstractVector, y::AbstractVector, t::BitVector=trues(length(y)); yerror::AbstractVector=zeros(size(x)), startvalue=0, framestyle=:box, label="", kwargs...)
        @assert eachindex(y) == eachindex(yerror) == eachindex(t)
        @assert (eachindex(xc) == eachindex(y)) || eachindex(xc)==firstindex(y):lastindex(y)+1
        length(xc) == length(y) && (xc = [startvalue; xc])
        xl, yl = zeros(5), zeros(5)
        labelled = false
        for i in eachindex(y)
            if t[i]
                xl .= (xc[i], xc[i], xc[i+1], xc[i+1], xc[i])
                yl .= (y[i]-yerror[i], y[i]+yerror[i], y[i]+yerror[i], y[i]-yerror[i], y[i]-yerror[i])
                s = Shape(xl, yl)
                plot!(hdl, s; framestyle, label=(labelled ? "" : label), kwargs...)
                labelled = true
            end
        end
        return hdl
    end
    Thermochron.errorbox(c::Union{SingleDomain,MultipleDomain}; kwargs...) = errorbox!(plot(), c; kwargs...)
    function Thermochron.errorbox!(hdl::Union{Plots.Plot, Plots.Subplot}, c::Union{SingleDomain,MultipleDomain}; fillalpha=0.5, excludedalpha=0.15, color=:black, kwargs...)
        errorbox!(hdl, c.fraction_experimental, c.step_age, c.fit;
            yerror = 2*c.step_age_sigma,
            label = "Data (2σ analytical)",
            color, 
            fillalpha,
            kwargs...
        )
        errorbox!(hdl, c.fraction_experimental, c.step_age;
            yerror = 2*c.step_age_sigma,
            label = "Data (excluded)",
            color,
            fillalpha = excludedalpha,
            kwargs...
        )
    end

    # Diffusivity and annealing models
    function Plots.plot(d::ZRDAAM, dms::Vector{<:Thermochron.Model}; framestyle=:box, layout=(2,1), size=(600,800), alpha=0.75, kwargs...) 
        hd = plot(; framestyle, xlabel="Log10(D₀ [cm^2/s])", ylabel="Probability Density", kwargs...)
        D0 = dms .|> x->log10(x.D0_z)
        histogram!(hd, D0; normalized=true, lw=0, color=lines[1], label="", bins=(minimum(D0)-0.1):0.1:(maximum(D0)+0.1), alpha, kwargs...)
        D0₀ = Normal(log10(d.D0_z), d.D0_z_logsigma/log(10))
        x = range(mean(D0₀)-3std(D0₀), mean(D0₀)+3std(D0₀), length=100)
        plot!(hd, x, pdf.(D0₀,x), color=lines[1], label="Crystalline zircon", kwargs...)
        D0 = dms .|> x->log10(x.D0_N17)
        histogram!(hd, D0; normalized=true, lw=0, color=lines[2], label="", bins=(minimum(D0)-0.1):0.1:(maximum(D0)+0.1), alpha, kwargs...)
        D0₀ = Normal(log10(d.D0_N17), d.D0_N17_logsigma/log(10))
        x = range(mean(D0₀)-3std(D0₀), mean(D0₀)+3std(D0₀), length=100)
        plot!(hd, x, pdf.(D0₀,x), color=lines[2], label="Amorphous zircon", kwargs...)

        he = plot(;framestyle, xlabel="Log10(Eₐ [kj/mol])", ylabel="Probability Density", kwargs...)
        Ea = dms .|> x->log10(x.Ea_z)
        histogram!(he, Ea; normalized=true, lw=0, color=lines[1], label="posterior", bins=(minimum(Ea)-0.01):0.01:(maximum(Ea)+0.01), alpha, kwargs...)
        Ea₀ = Normal(d.Ea_z, d.Ea_z_sigma)
        x = range(mean(Ea₀)-5std(Ea₀), mean(Ea₀)+5std(Ea₀), length=100)
        c = diff(x)./diff(log10.(x))
        plot!(he, log10.(cntr(x)), pdf.(Ea₀,cntr(x)).*c, color=lines[1], label="prior", kwargs...)
        Ea = dms .|> x->log10(x.Ea_N17)
        histogram!(he, Ea; normalized=true, lw=0, color=lines[2], label="", bins=(minimum(Ea)-0.01):0.01:(maximum(Ea)+0.01), alpha, kwargs...)
        Ea₀ = Normal(d.Ea_N17, d.Ea_N17_sigma)
        x = range(mean(Ea₀)-5std(Ea₀), mean(Ea₀)+5std(Ea₀), length=100)
        c = diff(x)./diff(log10.(x))
        plot!(he, log10.(cntr(x)), pdf.(Ea₀,cntr(x)).*c, color=lines[2], label="", kwargs...)

        return plot(hd, he; layout, size, kwargs...)
    end
    function Plots.plot(d::RDAAM, dms::Vector{<:Thermochron.Model}; framestyle=:box, layout=(2,1), size=(600,800), alpha=0.75, kwargs...) 
        hd = plot(; framestyle, xlabel="Log10(D₀ [cm^2/s])", ylabel="Probability Density", kwargs...)
        D0 = dms .|> x->log10(x.D0_L)
        histogram!(hd, D0; normalized=true, lw=0, color=lines[1], label="D0_L posterior", bins=(minimum(D0)-0.1):0.1:(maximum(D0)+0.1), alpha, kwargs...)
        D0₀ = Normal(log10(d.D0_L), d.D0_L_logsigma/log(10))
        x = range(mean(D0₀)-3std(D0₀), mean(D0₀)+3std(D0₀), length=100)
        plot!(hd, x, pdf.(D0₀,x), color=lines[1], label="D0_L prior", kwargs...)

        he = plot(;framestyle, xlabel="Log10(Eₐ [kj/mol])", ylabel="Probability Density", kwargs...)
        Ea = dms .|> x->log10(x.Ea_L)
        histogram!(he, Ea; normalized=true, lw=0, color=lines[1], label="Ea_L posterior", bins=(minimum(Ea)-0.02):0.02:(maximum(Ea)+0.02), alpha, kwargs...)
        Ea₀ = Normal(d.Ea_L, d.Ea_L_sigma)
        x = range(mean(Ea₀)-3std(Ea₀), mean(Ea₀)+3std(Ea₀), length=100)
        c = diff(x)./diff(log10.(x))
        plot!(he, log10.(cntr(x)), pdf.(Ea₀,cntr(x)).*c, color=lines[1], label="Ea_L prior", kwargs...)
        Ea = dms .|> x->log10(x.Ea_trap)
        histogram!(he, Ea; normalized=true, lw=0, color=lines[2], label="Ea_trap posterior", bins=(minimum(Ea)-0.02):0.02:(maximum(Ea)+0.02), alpha, kwargs...)
        Ea₀ = Normal(d.Ea_trap, d.Ea_trap_sigma)
        x = range(mean(Ea₀)-3std(Ea₀), mean(Ea₀)+3std(Ea₀), length=100)
        c = diff(x)./diff(log10.(x))
        plot!(he, log10.(cntr(x)), pdf.(Ea₀,cntr(x)).*c, color=lines[2], label="Ea_trap prior", kwargs...)
        return plot(hd, he; layout, size, kwargs...)
    end

    function Plots.plot(d::SDiffusivity, dms::Vector{<:Thermochron.Model}; framestyle=:box, title="", alpha=0.75, kwargs...) 
        hd = plot(; title, xlabel="Log10(scale [unitless])", ylabel="Probability Density", framestyle, kwargs...)
        a = dms .|> x->log10(x.scale)
        histogram!(hd, a; bins=(minimum(a)-0.05):0.1:(maximum(a)+0.1), normalized=true, 
            label="posterior", color=lines[1], lw=0, alpha, kwargs...
        )
        a₀ = Normal(log10(d.scale), d.scale_logsigma/log(10))
        x = range(mean(a₀)-3std(a₀), mean(a₀)+3std(a₀), length=100)
        plot!(hd, x, pdf.(a₀,x); label="prior", color=lines[1], kwargs...)
        return hd
    end
    function Plots.plot(d::MSDiffusivity, dms::Vector{<:Thermochron.Model}; framestyle=:box, title="", alpha=0.75, kwargs...) 
        ndomains = length(d.scale)
        hd = plot(; title, xlabel="Log10(scale [unitless])", ylabel="Probability Density", framestyle, kwargs...)
        for j in 1:ndomains
            a = dms .|> x->log10(x.scale[j])
            histogram!(hd, a; normalized=true, bins=(minimum(a)-0.05):0.1:(maximum(a)+0.1), 
                label=(j==1 ? "posterior" : ""), color=lines[1], lw=0, alpha, kwargs...
            )
            a₀ = Normal(log10(d.scale[j]), d.scale_logsigma[j]/log(10))
            x = range(mean(a₀)-3std(a₀), mean(a₀)+3std(a₀), length=100)
            plot!(hd, x, pdf.(a₀,x); label=(j==1 ? "prior" : ""), color=lines[1], kwargs...)
        end
        return hd
    end
    function Plots.plot(d::MDiffusivity, dms::Vector{<:Thermochron.Model}, r=100.0; framestyle=:box, layout=(2,1), size=(600,800), title="", alpha=0.75, kwargs...) 
        ndomains = length(d.D0)
        hd = plot(; xlabel="Log10(D₀/a² [1/s])", ylabel="Probability Density", framestyle, kwargs...)
        for j in 1:ndomains
            D0a2 = dms .|> x->log10(x.D0[j]/(r/10000)^2)
            histogram!(hd, D0a2; normalized=true, bins=(minimum(D0a2)-0.05):0.1:(maximum(D0a2)+0.1),
                label="", color=lines[j], lw=0, alpha, kwargs...
            )
            D0a2₀ = Normal(log10(d.D0[j]./(r/10000)^2), d.D0_logsigma[j]/log(10))
            x = range(mean(D0a2₀)-3std(D0a2₀), mean(D0a2₀)+3std(D0a2₀), length=100)
            plot!(hd, x, pdf.(D0a2₀,x); label="domain $j", color=lines[j], kwargs...)
        end

        he = plot(; framestyle, xlabel="Log10(Eₐ [kj/mol])", ylabel="Probability Density")
        for j in 1:ndomains
            Ea = dms .|> x->log10(x.Ea[j])
            histogram!(he, Ea; normalized=true, bins=(minimum(Ea)-0.0025):0.005:(maximum(Ea)+0.005), 
                label=(j==1 ? "posterior" : ""), color=lines[j], lw=0, alpha, kwargs...
            )
            Ea₀ = Normal(log10(d.Ea[j]), d.Ea_logsigma[j]/log(10))
            x = range(mean(Ea₀)-3std(Ea₀), mean(Ea₀)+3std(Ea₀), length=100)
            plot!(he, x, pdf.(Ea₀,x); label=(j==1 ? "prior" : ""), color=lines[j], kwargs...)
        end
        
        return plot(hd, he; layout, size, title, kwargs...)
    end

    # Arrhenius trends
    Plots.plot(ar::Arrhenius; framestyle=:box, kwargs...) = plot!(plot(), ar; framestyle, kwargs...)
    for P in (Plots.Plot, Plots.Subplot)
        @eval function Plots.plot!(hdl::($P), ar::Arrhenius; annotatesteps=false, title=ar.name, xlabel="1/T [1/K]", ylabel="ln(D/a²) [ln(1/s)]", framestyle=:box, color=:black, kwargs...)
            # Plot fitted data
            fit = ar.fit
            scatter!(hdl, ar.invTK[fit], ar.logD_a2[fit]; label="Data", title, xlabel, ylabel, framestyle, color, kwargs...)
            # Plot all other valid data
            valid = .!(isnan.(ar.invTK) .| isnan.(ar.logD_a2) .| isinf.(ar.logD_a2))
            scatter!(hdl, ar.invTK[valid], ar.logD_a2[valid]; label="Data (excluded)", alpha=0.1, color, kwargs...)
            if annotatesteps
                annotate!(hdl, value.(ar.invTK[valid]), value.(ar.logD_a2[valid]), text.(" " .* string.(findall(valid)), 6, :helvetica, :grey, :bottom, :left,))
            end
            # Plot and annotate York fit
            plot!(hdl, ar.yf, color=:blue, label="York fit")
            ln_D0_a2 = ar.yf.intercept
            ln_D0 = ln_D0_a2 + log(ar.a^2)
            ann = text(" MSWD = $(round(ar.yf.mswd, digits=2))\n Ea = $(ar.Ea) [kJ/mol]\n D0 = $(ar.D0) [cm²/s]\n ln(D0) = $ln_D0 [ln(cm²/s)]\n ln(D0/a²) = $ln_D0_a2 [ln(1/s)]", :blue, 9, :bottom, :left)
            annotate!(hdl, [first(xlims(hdl))], [first(ylims(hdl))], ann)
            return hdl
        end
    end

    # Constraint boxes
    lowerbound(x::Uniform) = x.a
    lowerbound(x::Distribution) = quantile(x, 0.025)
    upperbound(x::Uniform) = x.b
    upperbound(x::Distribution) = quantile(x, 0.975)

    Plots.plot(c::Constraint; framestyle=:box, kwargs...) = plot!(plot(), c; framestyle, kwargs...)
    for P in (Plots.Plot, Plots.Subplot)
        @eval function Plots.plot!(hdl::($P), c::Constraint; lw=2, fillalpha=0.1, color=:black, label="Constraints", kwargs...)
            for i in eachindex(c.agedist, c.Tdist)
                t, T = c.agedist[i], c.Tdist[i]
                x = [lowerbound(t), upperbound(t), upperbound(t), lowerbound(t)]
                y = [upperbound(T), upperbound(T), lowerbound(T), lowerbound(T)]
                plot!(hdl, Shape(x, y); lw, fillalpha, color, label, kwargs...)
                label = ""
            end
            return hdl
        end
    end


    """
    ```julia
    liveplot(; maxplots=512, maxplotsburnin=maxplots÷2, maxplotscollection=maxplots÷2)
    ```
    A `callback` for `MCMC` and `MCMC_varkinetics` that plots the t-T paths and the log likelihood while the inversion
    runs, at most `maxplotsburnin` times during the burn-in and `maxplotscollection` times during the collection.
    """
    Thermochron.liveplot(; kwargs...) = LivePlot(plotframe; kwargs...)

    function plotframe((; stage, n, nsteps, image, ages, temperatures, ll, path))
        h = heatmap(ages, temperatures, image, colormap=:viridis, clims=(0, Thermochron.nanpctile(image,99.5)),
            framestyle=:box,
            xlabel="Time [Ma]",
            ylabel="Temperature [°C]",
            colorbar_title="Number of paths",
            title="$(stage === :burnin ? "Burn-in" : "Collection"): $n of $nsteps steps",
            minorticks=true,
            tickdir=:out,
            xflip=true,
            yflip=true,
        )
        plot!(h, path.constraint, lw=1, linecolor=:red, legend=:none, xlims=xlims(h), ylims=ylims(h))
        x = 1:ceil(Int, n/50000):n
        l = plot(x, view(ll, x),
            framestyle=:box,
            xlims=(0,nsteps),
            xlabel="Step number",
            ylabel="Log likelihood",
            label="",
        )
        display(plot(h,l, layout=grid(2, 1, heights=[0.7,0.3]), size=(600,650)))
        return nothing
    end

end # module