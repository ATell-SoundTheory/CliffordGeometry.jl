using CliffordGeometry
using Test
using Aqua

# Each frontend exports its own `Point` etc., so every test file runs in its own module.
testfile(file) = Base.include(Module(Symbol("Test_", splitext(file)[1])), joinpath(@__DIR__, file))

@testset "CliffordGeometry.jl" begin
    for file in ("pga2d.jl", "pga2d_legacy.jl", "pga3d.jl", "cga2d.jl", "cga3d.jl", "vga2d.jl", "lsg2d.jl", "vga3d.jl", "sta.jl", "csta.jl", "primitives.jl", "conversions.jl")
        testfile(file)
    end
    @testset "no name clashes with CliffordAlgebras" begin
        CA = CliffordGeometry.CliffordAlgebras
        for M in (CliffordGeometry, CliffordGeometry.PGA2D, CliffordGeometry.PGA3D, CliffordGeometry.CGA2D,
                  CliffordGeometry.CGA3D, CliffordGeometry.VGA2D, CliffordGeometry.LSG2D, CliffordGeometry.VGA3D, CliffordGeometry.STA, CliffordGeometry.CSTA)
            @test isempty([n for n in names(M) if n in names(CA) && isdefined(M, n) && getfield(M, n) !== getfield(CA, n)])
        end
    end
    @testset "Aqua" begin
        Aqua.test_all(CliffordGeometry; deps_compat = (check_extras = false,))
    end
end
