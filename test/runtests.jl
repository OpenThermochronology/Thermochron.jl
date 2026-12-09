using Thermochron, Plots
using LinearAlgebra, Statistics
using Test

const GROUP = get(ENV, "GROUP", "All")
liveplotting = GROUP == "All" || GROUP == "Plot"
callback = liveplotting ? liveplot() : Returns(nothing)

# Ensure reproducible results
using Random
Random.seed!(12345)

@testset "Thermochron" begin
    @testset "Utilities" begin include("testutilities.jl") end
    @testset "Fission Track" begin include("testfissiontrack.jl") end
    @testset "Vitrinite Reflectance" begin include("testvitrinite.jl") end
    @testset "Generic Helium" begin include("testhelium.jl") end
    @testset "Apatite Helium" begin include("testheliumap.jl") end
    @testset "Zircon Helium" begin include("testheliumzrn.jl") end
    @testset "Argon" begin include("testargon.jl") end
    @testset "Step Heating" begin include("teststepheating.jl") end
    @testset "Inversion" begin include("testinversion.jl") end
    @testset "Integrated Examples (zrn)" begin include("testcompletezrn.jl") end
    @testset "Integrated Examples (all)" begin include("testcomplete.jl") end
end
