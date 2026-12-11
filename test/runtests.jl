using CliffordGeometry
using Test
using Aqua

@testset "CliffordGeometry.jl" begin
    include("pga2d.jl")
    include("pga2d_legacy.jl")
    @testset "Aqua" begin
        Aqua.test_all(CliffordGeometry; deps_compat = (check_extras = false,))
    end
end
