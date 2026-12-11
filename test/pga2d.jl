using CliffordGeometry, CliffordGeometry.PGA2D
using Test

@testset "PGA2D" begin
    rnd() = 4 * rand() - 2
    pt() = Point(rnd(), rnd())
    xy(p) = collect(coordinates(p))

    @testset "construction and coordinates" begin
        p = Point(1, 2)
        @test p isa Point{Float64}
        @test coordinates(p) == (1.0, 2.0)
        @test coordinates(Point(1 // 2, 3 // 4)) === (1 // 2, 3 // 4)
        @test coordinates(Line(1, 2, 3)) == (1.0, 2.0, 3.0)
        d = Direction(1, 2)
        @test isideal(d) && !isideal(p)
        @test coordinates(d; homogeneous = true) == (1.0, 2.0, 0.0)
        @test_throws DomainError coordinates(d)
        @test Point(multivector(p)) == p
        @test sprint(show, p) == "Point(1.0, 2.0)"
        @test sprint(show, d) == "Direction(1.0, 2.0)"
        @test sprint(show, Line(1, 2, 3)) == "Line(1.0, 2.0, 3.0)"
        @test Point(multivector(p) * 3) ≈ p
        @test !(Point(1, 2) ≈ Point(1, 2.1))
    end

    @testset "incidence" begin
        for _ in 1:20
            p, q = pt(), pt()
            l = p ∨ q
            @test l == join(p, q) == Line(p, q)
            @test distance(p, l) < 1e-12 && distance(q, l) < 1e-12
            dx, dy = xy(q) - xy(p)
            @test signed_angle(direction(l), Direction(dx, dy)) ≈ 0 atol = 1e-12
            r, s = pt(), pt()
            x = l ∧ (r ∨ s)
            @test distance(x, l) < 1e-9 && distance(x, r ∨ s) < 1e-9
        end
        @test isideal(Line(0, 1, 0) ∧ Line(0, 1, -3))
        @test sin(signed_angle(Line(0, 1, 0) ∧ Line(0, 1, -3), Direction(1, 0))) ≈ 0 atol = 1e-12
        l = Point(0, 1) ∨ Direction(1, 1)
        @test l ≈ Line(-1, 1, -1)
    end

    @testset "metric" begin
        for _ in 1:20
            p, q = pt(), pt()
            @test distance(p, q) ≈ hypot((xy(p) - xy(q))...)
            a, b, c = rnd(), rnd(), rnd()
            l = Line(a, b, c)
            x, y = coordinates(p)
            @test signed_distance(p, l) ≈ (a * x + b * y + c) / hypot(a, b)
            @test distance(l, p) ≈ abs(signed_distance(l, p))
            @test distance(project(p, l), p) ≈ distance(p, l)
            @test distance(project(p, l), l) < 1e-12
        end
        @test distance(Line(0, 1, 0), Line(0, 2, -6)) ≈ 3
        @test distance(Line(0, 1, 0), Line(0, -1, 3)) ≈ 3
        @test distance(Line(0, 1, 0), Line(1, 1, 0)) == 0
        @test angle(Line(0, 1, 0), Line(-1, 1, 0)) ≈ π / 4
        @test angle(Line(0, 1, 0), Line(0, -1, 0)) ≈ π
        @test signed_angle(Line(0, 1, 0), Line(-1, 1, 0)) ≈ π / 4
        @test signed_angle(Direction(1, 0), Direction(0, -1)) ≈ -π / 2
        @test angle(Point(1, 0), Point(0, 0), Point(0, 1)) ≈ π / 2
        @test_throws DomainError distance(Direction(1, 0), Point(0, 0))
    end

    @testset "constructions" begin
        l = Line(0, 1, 0)
        p = Point(3, 1)
        @test project(p, l) ≈ Point(3, 0)
        @test perpendicular(l, p) ≈ Line(-1, 0, 3)
        @test angle(perpendicular(l, p), l) ≈ π / 2
        @test parallel(l, p) ≈ Line(0, 1, -1)
        @test midpoint(Point(0, 0), Point(2, 4)) ≈ Point(1, 2)
        b = bisector(Point(0, 0), Point(2, 0))
        @test distance(b, Point(1, 5)) < 1e-12
        b1, b2 = bisectors(Line(0, 1, 0), Line(-1, 0, 0))
        @test distance(b1, Point(1, 1)) < 1e-12 && distance(b2, Point(1, -1)) < 1e-12
        @test reflect(Point(1, 2), l) ≈ Point(1, -2)
        @test reflect(Line(1, 1, 0), l) ≈ Line(-1, 1, 0)
        @test reflect(Point(1, 2), Point(0, 0)) ≈ Point(-1, -2)
        @test normal(Line(1, 2, 3)) == Direction(1, 2)
    end

    @testset "triangles and polygons" begin
        A, B, C = Point(0, 0), Point(4, 0), Point(0, 3)
        @test area(A, B, C) ≈ 6
        @test area(A, C, B) ≈ -6
        @test area([A, B, Point(4, 3), C]) ≈ 12
        @test perimeter([A, B, C]) ≈ 12
        @test centroid(A, B, C) ≈ Point(4 / 3, 1)
        @test centroid([A, B, C]) ≈ centroid(A, B, C)
        @test incenter(A, B, C) ≈ Point(1, 1)
        @test incircle(A, B, C).radius ≈ 1
        @test circumcenter(A, B, C) ≈ Point(2, 1.5)
        @test circumcircle(A, B, C).radius ≈ 2.5
        @test orthocenter(A, B, C) ≈ A
        for _ in 1:10
            P, Q, R = pt(), pt(), pt()
            c = circumcenter(P, Q, R)
            @test distance(c, P) ≈ distance(c, Q) ≈ distance(c, R)
            i = incenter(P, Q, R)
            @test distance(i, P ∨ Q) ≈ distance(i, Q ∨ R) ≈ distance(i, R ∨ P)
        end
    end

    @testset "motors" begin
        R = rotation(Point(1, 1), π / 2)
        @test R(Point(0, 0)) ≈ Point(2, 0)
        @test rotation(π / 2)(Point(1, 0)) ≈ Point(0, 1)
        @test translation(2, -1)(Point(1, 1)) ≈ Point(3, 0)
        @test translation(2, -1)(Line(0, 1, 0)) ≈ Line(0, 1, 1)
        @test sprint(show, R) == "rotation(Point(1.0, 1.0), 1.5708)"
        @test sprint(show, translation(2, -1)) == "translation(2.0, -1.0)"
        @test angle(R) ≈ π / 2 && center(R) ≈ Point(1, 1)
        for _ in 1:20
            M = rotation(pt(), 2π * rand()) * translation(rnd(), rnd())
            p, q = pt(), pt()
            @test distance(M(p), M(q)) ≈ distance(p, q)
            @test M(p ∨ q) ≈ M(p) ∨ M(q)
            @test inv(M)(M(p)) ≈ p
            N = translation(rnd(), rnd())
            @test (M * N)(p) ≈ M(N(p))
            @test (M^0.5 * M^0.5)(p) ≈ M(p)
            @test interpolate(M, N, 0)(p) ≈ M(p) && interpolate(M, N, 1)(p) ≈ N(p)
        end
        l1, l2 = Line(0, 1, 0), Line(1, 0, -1)
        @test motor(l1 => l2)(l1) ≈ l2
        @test motor(l1 => Line(0, 1, -2))(l1) ≈ Line(0, 1, -2)
        @test (translation(1, 0)^0.5)(Point(0, 0)) ≈ Point(0.5, 0)
        @test Motor()(Point(1, 2)) == Point(1, 2)
        @test rotation(Point(0, 0), 2π) ≈ Motor()
    end

    @testset "exact rationals" begin
        p, q, r = Point(0 // 1, 0 // 1), Point(1 // 1, 0 // 1), Point(0 // 1, 1 // 1)
        @test coordinates((p ∨ q) ∧ (r ∨ Point(1 // 2, 1 // 2))) === (1 // 1, 0 // 1)
        @test area(p, q, r) === 1 // 2
        @test coordinates(midpoint(q, r)) === (1 // 2, 1 // 2)
    end

    @testset "type stability" begin
        p, q = Point(0, 0), Point(1, 2)
        @test @inferred(p ∨ q) isa Line{Float64}
        @test @inferred((p ∨ q) ∧ Line(1, 0, 0)) isa Point{Float64}
        M = rotation(p, 1.0)
        @test @inferred(M(q)) isa Point{Float64}
        @test @inferred(distance(p, q)) isa Float64
        @test @inferred(M * M) isa Motor{Float64}
    end
end
