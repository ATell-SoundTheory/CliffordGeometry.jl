using CliffordGeometry
using CliffordGeometry: primitives, PointPrim, LinePrim, CirclePrim, PlanePrim, SpherePrim, ArrowPrim, BivectorPrim
import CliffordGeometry.PGA2D as P2, CliffordGeometry.PGA3D as P3, CliffordGeometry.CGA2D as C2,
    CliffordGeometry.CGA3D as C3, CliffordGeometry.VGA3D as V3
using Test

@testset "drawing primitives" begin
    only1(x) = (p = primitives(x); @test length(p) == 1; p[1])
    @test only1(P2.Point(1, 2)) isa PointPrim && only1(P2.Point(1, 2)).p == [1, 2]
    @test only1(P2.Direction(1, 2)) isa ArrowPrim
    l = only1(P2.Line(0, 1, -2))
    @test l isa LinePrim && l.p ≈ [0, 2] && abs.(l.d) ≈ [1, 0]
    l3 = only1(P3.Line(P3.Point(1, 2, 0), P3.Point(1, 2, 5)))
    @test l3.p ≈ [1, 2, 0] && l3.d ≈ [0, 0, 1]
    pl = only1(P3.Plane(0, 0, 2, -4))
    @test pl isa PlanePrim && pl.p ≈ [0, 0, 2] && pl.n ≈ [0, 0, 1]
    c = only1(C2.Circle(C2.Point(1, 2), 3))
    @test c isa CirclePrim && c.c ≈ [1, 2] && c.r ≈ 3 && isempty(c.n)
    @test only1(C2.Line(1, 0, -1)) isa LinePrim
    @test isempty(primitives(C2.Circle(C2.Point(0, 0), 1im)))
    @test length(primitives(C2.Point(0, 0) ∨ C2.Point(1, 0))) == 2
    s = only1(C3.Sphere(C3.Point(1, 2, 3), 2))
    @test s isa SpherePrim && s.c ≈ [1, 2, 3] && s.r ≈ 2
    @test only1(C3.Plane(0, 0, 1, -1)) isa PlanePrim
    c3 = only1(C3.Circle(C3.Point(0, 0, 1), (0, 0, 1), 2))
    @test c3.c ≈ [0, 0, 1] && c3.r ≈ 2 && abs.(c3.n) ≈ [0, 0, 1]
    @test only1(V3.Vector3(1, 2, 3)).v ≈ [1, 2, 3]
    b = only1(V3.Vector3(2, 0, 0) ∧ V3.Vector3(0, 3, 0))
    @test b isa BivectorPrim
    n = [b.u[2] * b.v[3] - b.u[3] * b.v[2], b.u[3] * b.v[1] - b.u[1] * b.v[3], b.u[1] * b.v[2] - b.u[2] * b.v[1]]
    @test n ≈ [0, 0, 6]
    @test isempty(primitives(P2.rotation(1.0)))
    @test length(primitives([P2.Point(0, 0), P2.Point(1, 1)])) == 2
end
