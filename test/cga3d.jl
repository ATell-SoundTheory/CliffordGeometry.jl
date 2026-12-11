using CliffordGeometry, CliffordGeometry.CGA3D
using LinearAlgebra: cross, dot, norm as vnorm
using Test

@testset "CGA3D" begin
    rnd() = 4 * rand() - 2
    pt() = Point(rnd(), rnd(), rnd())
    xyz(p) = collect(coordinates(p))
    dist(a, b) = vnorm(xyz(a) - xyz(b))

    @testset "construction and display" begin
        p = Point(1, 2, 3)
        @test coordinates(p) == (1.0, 2.0, 3.0)
        @test p ≈ Point(-2 * multivector(p))
        s = Sphere(Point(1, 2, 3), 2)
        @test center(s) ≈ p && radius(s) ≈ 2
        @test isimaginary(Sphere(p, 2im))
        pl = Plane(1, 2, 3, 4)
        @test isflat(pl) && coordinates(pl) == (1.0, 2.0, 3.0, 4.0)
        @test collect(normal(pl)) ≈ [1, 2, 3] / sqrt(14)
        @test sprint(show, p) == "Point(1.0, 2.0, 3.0)"
        @test sprint(show, s) == "Sphere(Point(1.0, 2.0, 3.0), 2.0)"
        @test sprint(show, pl) == "Plane(1.0, 2.0, 3.0, 4.0)"
        c = Circle(Point(0, 0, 1), (0, 0, 2), 3)
        @test center(c) ≈ Point(0, 0, 1) && radius(c) ≈ 3
        @test collect(normal(c)) ≈ [0, 0, 1] || collect(normal(c)) ≈ [0, 0, -1]
        @test startswith(sprint(show, c), "Circle(Point(0.0, 0.0, 1.0), (0.0, 0.0, ")
        l = Line(Point(1, 2, 0), Point(1, 2, 3))
        @test isflat(l) && collect(direction(l)) ≈ [0, 0, 1]
        @test sprint(show, l) == "Line(Point(1.0, 2.0, 0.0), Point(1.0, 2.0, 1.0))"
    end

    @testset "joins" begin
        for _ in 1:20
            p, q, r, s = pt(), pt(), pt(), pt()
            sp = Sphere(p, q, r, s)
            @test sp ≈ p ∨ q ∨ r ∨ s
            @test dist(center(sp), p) ≈ dist(center(sp), q) ≈ dist(center(sp), s) ≈ radius(sp)
            c = Circle(p, q, r)
            @test c ≈ circumcircle(p, q, r)
            @test dist(center(c), p) ≈ dist(center(c), q) ≈ dist(center(c), r) ≈ radius(c)
            n = cross(xyz(q) - xyz(p), xyz(r) - xyz(p))
            @test abs(dot(collect(normal(c)), n / vnorm(n))) ≈ 1
            @test distance(p, carrier(c)) < 1e-9
            pl = Plane(p, q, r)
            @test isflat(pl) && distance(r, pl) < 1e-9
            l = Line(p, q)
            d = xyz(q) - xyz(p)
            @test collect(direction(l)) ≈ d / vnorm(d)
            @test distance(p, l) < 1e-9 && distance(q, l) < 1e-9
            a, b = points(p ∨ q)
            @test a ≈ p && b ≈ q
            @test center(p ∨ q) ≈ Point(((xyz(p) + xyz(q)) / 2)...)
            @test radius(p ∨ q) ≈ dist(p, q) / 2
        end
        @test isflat(Sphere(Point(0, 0, 0), Point(1, 0, 0), Point(0, 1, 0), Point(1, 1, 0)))
        @test isflat(Circle(Point(0, 0, 0), Point(1, 1, 1), Point(2, 2, 2)))
    end

    @testset "meets" begin
        c = Sphere(Point(0, 0, 0), 1) ∧ Sphere(Point(1, 0, 0), 1)
        @test center(c) ≈ Point(0.5, 0, 0) && radius(c) ≈ sqrt(3) / 2
        a, b = points(c ∧ Plane(0, 1, 0, 0))
        @test sort([xyz(a)[3], xyz(b)[3]]) ≈ [-sqrt(3) / 2, sqrt(3) / 2]
        for _ in 1:20
            s1, s2, s3 = Sphere(pt(), 1 + rand()), Sphere(pt(), 1 + rand()), Sphere(pt(), 1 + rand())
            pp = s1 ∧ s2 ∧ s3
            if !isimaginary(pp)
                for x in points(pp)
                    @test distance(x, s1) < 1e-8 && distance(x, s2) < 1e-8 && distance(x, s3) < 1e-8
                end
            end
            c = s1 ∧ s2
            if !isimaginary(c)
                q = project(pt(), c)
                @test distance(q, s1) < 1e-8 && distance(q, s2) < 1e-8
            end
        end
        # a line through a plane meets it in a flat point pair
        l = Line(Point(0, 0, -1), Point(1, 1, 1))
        p, q = points(l ∧ Plane(0, 0, 1, 0))
        @test p ≈ Point(0.5, 0.5, 0) && isideal(q)
        @test isflat(Plane(1, 0, 0, 0) ∧ Plane(0, 1, 0, 0))
        @test collect(direction(Plane(1, 0, 0, 0) ∧ Plane(0, 1, 0, 0))) .|> abs ≈ [0, 0, 1]
    end

    @testset "metric" begin
        for _ in 1:20
            p, q = pt(), pt()
            @test distance(p, q) ≈ dist(p, q)
            s = Sphere(pt(), 0.5 + rand())
            @test power(p, s) ≈ dist(p, center(s))^2 - radius(s)^2
            @test distance(project(p, s), s) < 1e-9
            a, b, c, d = rnd(), rnd(), rnd(), rnd()
            pl = Plane(a, b, c, d)
            x, y, z = coordinates(p)
            @test signed_distance(p, pl) ≈ (a * x + b * y + c * z + d) / vnorm([a, b, c])
            @test distance(project(p, pl), pl) < 1e-9
            l = Line(pt(), pt())
            f = project(p, l)
            @test distance(f, l) < 1e-9
            @test abs(dot(xyz(p) - xyz(f), collect(direction(l)))) < 1e-9
            circ = Circle(pt(), pt(), pt())
            f = project(p, circ)
            @test distance(f, circ) < 1e-9
            @test abs(dist(f, center(circ)) - radius(circ)) < 1e-9
        end
        @test angle(Sphere(Point(0, 0, 0), 1), Sphere(Point(sqrt(2), 0, 0), 1)) ≈ π / 2
        @test angle(Plane(0, 0, 1, 0), Plane(0, 1, 1, 0)) ≈ π / 4
    end

    @testset "versors" begin
        s = Sphere(Point(0, 0, 0), 2)
        @test inversion(s)(Point(4, 0, 0)) ≈ Point(1, 0, 0)
        @test inversion(s)(Plane(0, 0, 1, -4)) ≈ Sphere(Point(0, 0, 0.5), 0.5)
        @test reflect(Point(1, 2, 3), Plane(0, 0, 1, 0)) ≈ Point(1, 2, -3)
        @test translation(1, 2, 3)(Point(0, 0, 0)) ≈ Point(1, 2, 3)
        zaxis = Line(Point(0, 0, 0), Point(0, 0, 1))
        @test rotation(zaxis, π / 2)(Point(1, 0, 0)) ≈ Point(0, 1, 0)
        @test rotation(Line(Point(1, 0, 0), Point(1, 0, 1)), π)(Point(0, 0, 5)) ≈ Point(2, 0, 5)
        @test dilation(Point(1, 1, 1), 2)(Point(2, 1, 1)) ≈ Point(3, 1, 1)
        for _ in 1:10
            V = rotation(Line(pt(), pt()), 2π * rand()) * translation(rnd(), rnd(), rnd()) * dilation(pt(), 0.5 + rand())
            W = inversion(Sphere(pt(), 0.5 + rand()))
            p, q, r, t = pt(), pt(), pt(), pt()
            for U in (V, W, V * W)
                @test U(Sphere(p, q, r, t)) ≈ Sphere(U(p), U(q), U(r), U(t))
                @test U(Circle(p, q, r)) ≈ Circle(U(p), U(q), U(r))
                @test U(p ∨ q) ≈ U(p) ∨ U(q)
                @test inv(U)(U(p)) ≈ p
            end
            @test (V * W)(p) ≈ V(W(p))
        end
    end

    @testset "type stability" begin
        p, q, r, s = Point(0, 0, 0), Point(1, 2, 0), Point(2, 0, 1), Point(0, 1, 1)
        @test @inferred(p ∨ q ∨ r ∨ s) isa Sphere{Float64}
        @test @inferred(p ∨ q ∨ r) isa Circle{Float64}
        @test @inferred(Sphere(p, 1.0) ∧ Sphere(q, 2.0)) isa Circle{Float64}
        V = translation(1.0, 0.0, 0.0) * inversion(Sphere(p, 1.0))
        @test @inferred(V(q)) isa Point{Float64}
    end
end
