using CliffordGeometry, CliffordGeometry.CGA2D
using Test

@testset "CGA2D" begin
    rnd() = 4 * rand() - 2
    pt() = Point(rnd(), rnd())
    xy(p) = collect(coordinates(p))
    dist(a, b) = hypot((xy(a) - xy(b))...)

    @testset "construction and display" begin
        p = Point(1, 2)
        @test coordinates(p) == (1.0, 2.0)
        @test p ≈ Point(3 * multivector(p))
        @test p ≈ Point(-multivector(p))
        @test isideal(Infinity()) && !isideal(p)
        c = Circle(Point(1, 2), 3)
        @test center(c) ≈ Point(1, 2) && radius(c) ≈ 3
        @test isimaginary(Circle(Point(1, 2), 3im)) && !isimaginary(c)
        @test_throws DomainError radius(Circle(Point(1, 2), 3im))
        l = Line(1, 2, 3)
        @test isflat(l) && !isflat(c)
        @test coordinates(l) == (1.0, 2.0, 3.0)
        @test normal(l) == (1.0, 2.0)
        @test_throws DomainError coordinates(c)
        @test sprint(show, p) == "Point(1.0, 2.0)"
        @test sprint(show, Infinity()) == "Infinity()"
        @test sprint(show, c) == "Circle(Point(1.0, 2.0), 3.0)"
        @test sprint(show, Circle(Point(1, 2), 3im)) == "Circle(Point(1.0, 2.0), 3.0im)"
        @test sprint(show, l) == "Line(1.0, 2.0, 3.0)"
        @test sprint(show, Point(0, 0) ∨ Point(2, 0)) == "PointPair(Point(0.0, 0.0), Point(2.0, 0.0))"
    end

    @testset "joins" begin
        for _ in 1:20
            p, q, r = pt(), pt(), pt()
            c = Circle(p, q, r)
            @test c ≈ p ∨ q ∨ r ≈ circumcircle(p, q, r)
            @test dist(center(c), p) ≈ dist(center(c), q) ≈ dist(center(c), r) ≈ radius(c)
            pp = p ∨ q
            a, b = points(pp)
            @test (a ≈ p && b ≈ q) || (a ≈ q && b ≈ p)
            @test center(pp) ≈ Point(((xy(p) + xy(q)) / 2)...)
            @test radius(pp) ≈ dist(p, q) / 2
            l = Line(p, q)
            @test isflat(l)
            @test distance(p, l) < 1e-9 && distance(q, l) < 1e-9
        end
        # collinear points give a line
        @test isflat(Circle(Point(0, 0), Point(1, 1), Point(2, 2)))
        # the bisector P̂ - Q̂ of normalized points is flat up to rounding
        bis = Circle(multivector(normalize(Point(-1.2, -0.7))) - multivector(normalize(Point(1.4, -0.6))))
        @test isflat(bis) && length(CliffordGeometry.primitives(bis)) == 1
        @test Circle(Point(0, 0), Point(1, 1), Point(2, 2)) ≈ Line(1, -1, 0)
    end

    @testset "intersections" begin
        c = Circle(Point(0, 0), 1)
        a, b = points(c ∧ Line(1, 0, -0.5))
        @test sort([xy(a)[2], xy(b)[2]]) ≈ [-sqrt(3) / 2, sqrt(3) / 2]
        @test xy(a)[1] ≈ 0.5 && xy(b)[1] ≈ 0.5
        for _ in 1:20
            c1 = Circle(pt(), 1 + rand())
            c2 = Circle(pt(), 1 + rand())
            pp = c1 ∧ c2
            d, r1, r2 = dist(center(c1), center(c2)), radius(c1), radius(c2)
            if abs(r1 - r2) < d < r1 + r2
                @test !isimaginary(pp)
                for x in points(pp)
                    @test distance(x, c1) < 1e-9 && distance(x, c2) < 1e-9
                end
            else
                @test isimaginary(pp)
                @test_throws DomainError points(pp)
            end
        end
        pp = Line(1, 0, -1) ∧ Line(0, 1, -2)
        @test isflat(pp)
        p, q = points(pp)
        @test p ≈ Point(1, 2) && isideal(q)
    end

    @testset "metric" begin
        for _ in 1:20
            p, q = pt(), pt()
            @test distance(p, q) ≈ dist(p, q)
            c = Circle(pt(), 0.5 + rand())
            @test power(p, c) ≈ dist(p, center(c))^2 - radius(c)^2
            @test signed_distance(p, c) ≈ dist(p, center(c)) - radius(c)
            @test distance(project(p, c), c) < 1e-9
            @test dist(project(p, c), p) ≈ distance(p, c)
            a, b, d = rnd(), rnd(), rnd()
            l = Line(a, b, d)
            x, y = coordinates(p)
            @test signed_distance(p, l) ≈ (a * x + b * y + d) / hypot(a, b)
            @test distance(project(p, l), l) < 1e-9
        end
        c = Circle(Point(0, 0), 1)
        @test angle(c, Line(1, 0, 0)) ≈ π / 2
        @test angle(c, Circle(Point(1, 1), 1)) ≈ π / 2
        @test angle(c, Circle(Point(2, 0), 1)) ≈ π
        @test angle(Line(0, 1, 0), Line(-1, 1, 0)) ≈ π / 4
    end

    @testset "versors" begin
        c = Circle(Point(0, 0), 2)
        @test inversion(c)(Point(4, 0)) ≈ Point(1, 0)
        @test inversion(c)(Line(1, 0, -4)) ≈ Circle(Point(0.5, 0), 0.5)
        @test reflect(Point(1, 2), Line(0, 1, 0)) ≈ Point(1, -2)
        @test reflection(Line(1, -1, 0))(Point(1, 0)) ≈ Point(0, 1)
        @test translation(1, 2)(Point(0, 0)) ≈ Point(1, 2)
        @test rotation(π / 2)(Point(1, 0)) ≈ Point(0, 1)
        @test rotation(Point(1, 0), π / 2)(Point(0, 0)) ≈ Point(1, -1)
        @test dilation(Point(1, 1), 2)(Point(2, 1)) ≈ Point(3, 1)
        @test dilation(3)(Circle(Point(1, 0), 1)) ≈ Circle(Point(3, 0), 3)
        @test_throws DomainError dilation(-1)
        for _ in 1:20
            V = rotation(pt(), 2π * rand()) * translation(rnd(), rnd()) * dilation(pt(), 0.5 + rand())
            W = inversion(Circle(pt(), 0.5 + rand()))
            p, q, r = pt(), pt(), pt()
            for U in (V, W, V * W)
                @test U(Circle(p, q, r)) ≈ Circle(U(p), U(q), U(r))
                @test U(p ∨ q) ≈ U(p) ∨ U(q)
                @test inv(U)(U(p)) ≈ p
            end
            @test (V * W)(p) ≈ V(W(p))
            # inversion is an involution and preserves angles
            @test W(W(p)) ≈ p
            c1, c2 = Circle(pt(), 1.0), Circle(pt(), 1.5)
            @test angle(W(c1), W(c2)) ≈ angle(c1, c2) || angle(W(c1), W(c2)) ≈ π - angle(c1, c2)
        end
        @test rotation(1.0) * inversion(c) isa Versor{:odd}
        @test inversion(c) * inversion(c) isa Versor{:even}
    end

    @testset "type stability" begin
        p, q, r = Point(0, 0), Point(1, 2), Point(2, 0)
        @test @inferred(p ∨ q ∨ r) isa Circle{Float64}
        @test @inferred(Circle(p, 1.0) ∧ Circle(q, 2.0)) isa PointPair{Float64}
        V = rotation(1.0) * inversion(Circle(p, 1.0))
        @test @inferred(V(q)) isa Point{Float64}
        @test @inferred(V * V) isa Versor{:even}
    end
end
