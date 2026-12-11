using CliffordGeometry
using Test
using Aqua

# Each frontend exports its own `Point` etc., so every test file runs in its own module.
testfile(file) = Base.include(Module(Symbol("Test_", splitext(file)[1])), joinpath(@__DIR__, file))

@testset "CliffordGeometry.jl" begin
    for file in ("pga2d.jl", "pga2d_legacy.jl", "pga3d.jl", "cga2d.jl", "cga3d.jl", "vga3d.jl", "sta.jl", "primitives.jl")
        testfile(file)
    end
    @testset "Aqua" begin
        Aqua.test_all(CliffordGeometry; deps_compat = (check_extras = false,))
    end
end
