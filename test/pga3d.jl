using CliffordGeometry, CliffordGeometry.PGA3D
using LinearAlgebra: cross, dot, norm as vnorm
using Test

@testset "PGA3D" begin
    rnd() = 4 * rand() - 2
    pt() = Point(rnd(), rnd(), rnd())
    xyz(p) = collect(coordinates(p))
    dvec(x) = collect(coordinates(x; homogeneous = true)[1:3])
    ldir(l) = collect(coordinates(l).direction)

    @testset "construction and coordinates" begin
        p = Point(1, 2, 3)
        @test p isa Point{Float64}
        @test coordinates(p) == (1.0, 2.0, 3.0)
        @test coordinates(Point(1 // 2, 1 // 3, 1 // 4)) === (1 // 2, 1 // 3, 1 // 4)
        @test isideal(Direction(1, 0, 0)) && !isideal(p)
        @test coordinates(Plane(1, 2, 3, 4)) == (1.0, 2.0, 3.0, 4.0)
        @test sprint(show, p) == "Point(1.0, 2.0, 3.0)"
        @test sprint(show, Direction(1, 0, 0)) == "Direction(1.0, 0.0, 0.0)"
        @test sprint(show, Plane(1, 2, 3, 4)) == "Plane(1.0, 2.0, 3.0, 4.0)"
        @test sprint(show, Line(Point(1, 0, 0), Point(1, 0, 2))) == "Line(Point(1.0, 0.0, 0.0), Direction(0.0, 0.0, 2.0))"
        @test_throws DomainError coordinates(Direction(1, 0, 0))
        @test Point(multivector(p)) == p
        # Plücker coordinates: moment = p × d
        for _ in 1:10
            p, q = pt(), pt()
            l = p ∨ q
            @test ldir(l) ≈ xyz(q) - xyz(p)
            @test collect(coordinates(l).moment) ≈ cross(xyz(p), xyz(q) - xyz(p))
        end
    end

    @testset "incidence and orientation" begin
        # meet of planes x = 1, y = 2, z = 3
        @test Plane(1, 0, 0, -1) ∧ Plane(0, 1, 0, -2) ∧ Plane(0, 0, 1, -3) ≈ Point(1, 2, 3)
        @test ldir(Plane(1, 0, 0, 0) ∧ Plane(0, 1, 0, 0)) ≈ [0, 0, 1]
        @test Plane(Point(0, 0, 2), Point(1, 0, 2), Point(0, 1, 2)) ≈ Plane(0, 0, 1, -2)
        @test Plane(Point(1, 0, 0), Point(0, 1, 0), Point(0, 0, 1)) ≈ Plane(1, 1, 1, -1)
        for _ in 1:20
            p, q, r = pt(), pt(), pt()
            π₁ = p ∨ q ∨ r
            @test π₁ ≈ Plane(p, q, r) ≈ (p ∨ q) ∨ r ≈ p ∨ (q ∨ r)
            n = cross(xyz(q) - xyz(p), xyz(r) - xyz(p))
            @test collect(coordinates(normalize(π₁))[1:3]) ≈ n / vnorm(n)
            @test distance(p, π₁) < 1e-9 && distance(r, π₁) < 1e-9
            l = pt() ∨ pt()
            x = l ∧ π₁
            @test distance(x, l) < 1e-9 && distance(x, π₁) < 1e-9
            π₂ = pt() ∨ pt() ∨ pt()
            m = π₁ ∧ π₂
            @test distance(m, project(p, m)) < 1e-9
            a, b = coordinates(normalize(π₁))[1:3], coordinates(normalize(π₂))[1:3]
            @test normalize(direction(m)) ≈ normalize(Direction(cross(collect(a), collect(b))...))
            @test Plane(l, p) ≈ l ∨ p
            @test distance(p, Plane(l, p)) < 1e-9
        end
        @test isideal(Plane(0, 0, 1, 0) ∧ Plane(0, 0, 1, -1))
        l = Line(Point(0, 0, 0), Direction(1, 1, 1))
        @test l ∧ Plane(1, 1, 1, -1) ≈ Point(1 / 3, 1 / 3, 1 / 3)
    end

    @testset "metric" begin
        for _ in 1:20
            p, q = pt(), pt()
            @test distance(p, q) ≈ vnorm(xyz(p) - xyz(q))
            a, b, c, d = rnd(), rnd(), rnd(), rnd()
            π₁ = Plane(a, b, c, d)
            x, y, z = coordinates(p)
            @test signed_distance(p, π₁) ≈ (a * x + b * y + c * z + d) / vnorm([a, b, c])
            # point-line distance via the cross product
            l = q ∨ pt()
            u = ldir(l)
            @test distance(p, l) ≈ vnorm(cross(xyz(p) - xyz(q), u)) / vnorm(u)
            # skew lines
            l1, l2 = pt() ∨ pt(), pt() ∨ pt()
            n = cross(ldir(l1), ldir(l2))
            p1 = xyz(project(Point(0, 0, 0), l1))
            p2 = xyz(project(Point(0, 0, 0), l2))
            @test distance(l1, l2) ≈ abs(dot(p2 - p1, n)) / vnorm(n)
        end
        @test distance(Line(Point(0, 0, 0), Direction(1, 0, 0)), Line(Point(0, 3, 4), Direction(2, 0, 0))) ≈ 5
        @test distance(Plane(0, 0, 1, 0), Plane(0, 0, -2, 6)) ≈ 3
        @test distance(Plane(0, 0, 1, 0), Plane(0, 1, 1, 0)) == 0
        @test distance(Line(Point(0, 0, 2), Direction(1, 1, 0)), Plane(0, 0, 1, 0)) ≈ 2
        @test angle(Plane(0, 0, 1, 0), Plane(0, 1, 1, 0)) ≈ π / 4
        @test angle(Line(Point(0, 0, 0), Direction(1, 0, 0)), Line(Point(0, 0, 0), Direction(-1, 0, 0))) ≈ π
        @test angle(Line(Point(0, 0, 0), Direction(1, 0, 1)), Plane(0, 0, 1, 0)) ≈ π / 4
        @test angle(Direction(1, 0, 0), Direction(0, 1, 0)) ≈ π / 2
    end

    @testset "constructions" begin
        p = Point(1, 2, 3)
        π₁ = Plane(0, 0, 1, -1)
        @test project(p, π₁) ≈ Point(1, 2, 1)
        zaxis = Line(Point(0, 0, 0), Direction(0, 0, 1))
        @test project(p, zaxis) ≈ Point(0, 0, 3)
        @test perpendicular(π₁, p) ≈ Line(Point(1, 2, 0), Direction(0, 0, 1))
        @test perpendicular(zaxis, p) ≈ Plane(0, 0, 1, -3)
        @test parallel(π₁, p) ≈ Plane(0, 0, 1, -3)
        @test parallel(zaxis, p) ≈ Line(p, Direction(0, 0, 1))
        l = Line(Point(0, 0, 5), Direction(1, 0, 1))
        @test project(l, Plane(0, 0, 1, 0)) ≈ Line(Point(-5, 0, 0), Direction(1, 0, 0))
        @test reflect(p, π₁) ≈ Point(1, 2, -1)
        @test reflect(p, Point(0, 0, 0)) ≈ Point(-1, -2, -3)
        @test midpoint(Point(0, 0, 0), Point(2, 4, 6)) ≈ Point(1, 2, 3)
        @test centroid(Point(0, 0, 0), Point(3, 0, 0), Point(0, 3, 3)) ≈ Point(1, 1, 1)
        @test bisector(Point(0, 0, 0), Point(0, 0, 2)) ≈ Plane(0, 0, 1, -1)
        b1, b2 = bisectors(Plane(1, 0, 0, 0), Plane(0, 1, 0, 0))
        @test distance(Point(1, 1, 7), b2) < 1e-12 && distance(Point(1, -1, 7), b1) < 1e-12
        for _ in 1:10
            p, q, r, c = pt(), pt(), pt(), pt()
            σ = pt() ∨ pt() ∨ pt()
            for m in (σ, c)
                @test reflect(p ∨ q, m) ≈ reflect(p, m) ∨ reflect(q, m)
                @test reflect(p ∨ q ∨ r, m) ≈ reflect(p, m) ∨ reflect(q, m) ∨ reflect(r, m)
            end
        end
    end

    @testset "motors" begin
        zaxis = Line(Point(0, 0, 0), Direction(0, 0, 1))
        R = rotation(zaxis, π / 2)
        @test R(Point(1, 0, 0)) ≈ Point(0, 1, 0)
        @test rotation(Line(Point(1, 0, 0), Direction(0, 0, 1)), π)(Point(0, 0, 5)) ≈ Point(2, 0, 5)
        T = translation(1, 2, 3)
        @test T(Point(0, 0, 0)) ≈ Point(1, 2, 3)
        @test T(Plane(0, 0, 1, 0)) ≈ Plane(0, 0, 1, -3)
        S = screw(zaxis, π / 2, 2)
        @test S(Point(1, 0, 0)) ≈ Point(0, 1, 2)
        @test sprint(show, T) == "translation(1.0, 2.0, 3.0)"
        @test startswith(sprint(show, R), "rotation(Line(Point(0.0, 0.0, 0.0), Direction(0.0, 0.0, 1.0)), 1.5708")
        @test startswith(sprint(show, S), "screw(Line(")
        @test angle(R) ≈ π / 2
        for _ in 1:20
            M = rotation(pt() ∨ pt(), 2π * rand()) * translation(rnd(), rnd(), rnd())
            p, q, r = pt(), pt(), pt()
            @test distance(M(p), M(q)) ≈ distance(p, q)
            @test M(p ∨ q) ≈ M(p) ∨ M(q)
            @test M(p ∨ q ∨ r) ≈ M(p) ∨ M(q) ∨ M(r)
            @test inv(M)(M(p)) ≈ p
            N = screw(pt() ∨ pt(), rnd(), rnd())
            @test (M * N)(p) ≈ M(N(p))
            @test (M^0.5 * M^0.5)(p) ≈ M(p)
            @test (N^(1 / 3))^3 ≈ N
            @test interpolate(M, N, 0)(p) ≈ M(p) && interpolate(M, N, 1)(p) ≈ N(p)
            a, b = pt() ∨ pt() ∨ pt(), pt() ∨ pt() ∨ pt()
            @test motor(a => b)(a) ≈ b
            l1, l2 = pt() ∨ pt(), pt() ∨ pt()
            @test motor(l1 => l2)(l1) ≈ l2
        end
        @test (translation(2, 0, 0)^0.5)(Point(0, 0, 0)) ≈ Point(1, 0, 0)
        @test Motor()(Point(1, 2, 3)) == Point(1, 2, 3)
    end

    @testset "type stability" begin
        p, q, r = Point(0, 0, 0), Point(1, 2, 3), Point(0, 1, 0)
        @test @inferred(p ∨ q) isa Line{Float64}
        @test @inferred(p ∨ q ∨ r) isa Plane{Float64}
        @test @inferred((p ∨ q) ∧ Plane(1, 0, 0, -1)) isa Point{Float64}
        M = rotation(p ∨ q, 1.0)
        @test @inferred(M(r)) isa Point{Float64}
        @test @inferred(M * M) isa Motor{Float64}
    end
end
