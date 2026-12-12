using CliffordGeometry, CliffordGeometry.LSG2D
using CliffordAlgebras: scalar, ⋅
using Test

@testset "LSG2D" begin
    rnd() = 4 * rand() - 2
    rc() = Circle(rnd(), rnd(), rnd())
    # orientation (sign of the signed area) of the images of three consecutive points on c
    function image_orientation(V, c)
        (x, y), r = center(c), radius(c)
        img = [center(V(Point(x + abs(r) * cos(t), y + abs(r) * sin(t)))) for t in (0.0, 0.2, 0.4)]
        sign((img[2][1] - img[1][1]) * (img[3][2] - img[1][2]) - (img[2][2] - img[1][2]) * (img[3][1] - img[1][1]))
    end

    @testset "cycles" begin
        a = Circle(1, 2, 3)
        @test iscircle(a) && !ispoint(a) && !isline(a) && coordinates(a) == (1.0, 2.0, 3.0)
        @test center(a) == (1.0, 2.0) && radius(a) == 3.0 && radius(flip(a)) == -3.0
        p = Point(1, 2)
        @test ispoint(p) && flip(p) ≈ p && Circle(p, 2) ≈ Circle(1, 2, 2) && Point([1, 2]) ≈ p
        l = Line(0, 2, 2)                     # y = 1, normalized to (0, 1, 1)
        @test isline(l) && normal(l) == (0.0, 1.0) && distance(l) == 1.0 && flip(l) ≈ Line(0, -1, -1)
        @test Line(Point(0, 1), Point(1, 1)) ≈ l && Line(Point(1, 1), Point(0, 1)) ≈ flip(l)
        @test isinfinity(Infinity()) && !isinfinity(l)
        @test Cycle(3 * multivector(a)) ≈ a && Cycle(-multivector(a)) ≈ a && !(flip(a) ≈ a)   # projective, oriented
        @test sprint(show, a) == "Circle(1.0, 2.0, 3.0)" && sprint(show, p) == "Point(1.0, 2.0)"
        @test sprint(show, l) == "Line(0.0, 1.0, 1.0)" && sprint(show, Infinity()) == "Infinity()"
        for x in (a, p, l, Infinity())
            @test abs(scalar(multivector(x) ⋅ multivector(x))) < 1e-12     # null vectors
        end
    end

    @testset "oriented contact" begin
        a = Circle(0, 0, 1)
        @test istangent(a, Circle(3, 0, -2)) && !istangent(a, Circle(3, 0, 2))     # external
        @test istangent(a, Circle(1, 0, 2)) && !istangent(a, Circle(1, 0, -2))     # internal
        @test istangent(a, Line(0, 1, -1)) && !istangent(a, flip(Line(0, 1, -1)))
        @test istangent(a, Point(0, 1)) && istangent(Line(0, 1, -1), Point(5, -1)) && istangent(Line(1, 1, 3), Infinity())
        @test tangent_length(Circle(0, 0, 1), Circle(5, 0, 2)) ≈ sqrt(24)
        @test tangent_length(a, Circle(3, 0, -2)) < 1e-7
        @test tangent_length(Point(0, 0), Point(3, 4)) ≈ 5
        @test_throws DomainError tangent_length(Circle(0, 0, 3), Circle(0, 0, -1))
    end

    @testset "Apollonius' problem" begin
        for _ in 1:20
            cs = (Circle(-2 + rnd() / 4, rnd() / 4, 0.5 + rand() / 2), Circle(2 + rnd() / 4, rnd() / 4, 0.5 + rand() / 2),
                  Circle(rnd() / 4, 3 + rnd() / 4, 0.5 + rand() / 2))
            sols = apollonius(cs...; orientations = :all)
            @test length(sols) == 8          # three disjoint circles have eight tangent circles
            @test all(s -> count(c -> istangent(s, c) || istangent(s, flip(c)), cs) == 3, sols)
            for s in apollonius(cs...)
                @test all(c -> istangent(s, c), cs)
            end
        end
        # three points: the circumcircle (both orientations are the same unoriented circle)
        sols = apollonius(Point(1, 0), Point(0, 1), Point(-1, 0))
        @test length(sols) == 2 && all(s -> abs(radius(s)) ≈ 1 && all(abs.(center(s)) .< 1e-9), sols)
        # two lines and a circle
        sols = apollonius(Line(0, 1, -1), Line(0, -1, -1), Circle(3, 0, 0.5))
        @test !isempty(sols) && all(s -> istangent(s, Line(0, 1, -1)) && istangent(s, Line(0, -1, -1)), sols)
    end

    @testset "Lie transformations" begin
        a, b = Circle(0, 0, 1), Circle(3, 0, -2)
        for V in (translation(1, -2), rotation(0.7), rotation(Point(1, 1), 0.3), dilation(2.5), offset(0.4),
                  inversion(Circle(5, 1, 2)), inversion(Line(1, 1, 3)))
            @test istangent(V(a), V(b))                     # oriented contact is preserved
            @test abs(scalar(multivector(V(a)) ⋅ multivector(V(a)))) < 1e-9
        end
        @test translation(1, 2)(a) ≈ Circle(1, 2, 1) && rotation(π / 2)(Circle(1, 0, 0.5)) ≈ Circle(0, 1, 0.5)
        @test dilation(2)(a) ≈ Circle(0, 0, 2) && dilation(Point(1, 0), 2)(Point(0, 0)) ≈ Point(-1, 0)
        @test offset(0.5)(a) ≈ Circle(0, 0, 1.5) && offset(0.5)(Point(1, 1)) ≈ Circle(1, 1, 0.5)
        @test offset(0.5)(Line(0, 1, -1)) ≈ Line(0, 1, -1.5) && offset(-1)(a) ≈ Point(0, 0)
        # inversion maps points like the CGA2D inversion and reverses orientations
        V = inversion(Circle(0, 0, 2))
        @test V(Point(4, 0)) ≈ Point(1, 0)
        for _ in 1:10
            c = Circle(3 + rnd() / 2, rnd(), 0.3 + rand() / 2)
            @test sign(radius(V(c))) == image_orientation(V, c) == -1
            @test sign(radius(rotation(0.4)(c))) == image_orientation(rotation(0.4), c) == 1
        end
        @test (translation(1, 0) * rotation(0.5))(a) ≈ translation(1, 0)(rotation(0.5)(a))
        @test inv(offset(0.3))(offset(0.3)(rc())) isa Cycle
    end

    @testset "conformal" begin
        @test conformal(Circle(1, 2, -3)) ≈ CliffordGeometry.CGA2D.Circle(CliffordGeometry.CGA2D.Point(1, 2), 3)
        @test conformal(Point(1, 2)) ≈ CliffordGeometry.CGA2D.Point(1, 2)
        @test conformal(Line(0, 1, 1)) ≈ CliffordGeometry.CGA2D.Line(0, 1, -1)
        @test Versor(CliffordGeometry.CGA2D.translation(1, 2))(Point(0, 0)) ≈ Point(1, 2)
    end

    @testset "primitives" begin
        @test length(CliffordGeometry.primitives(Circle(0, 0, 1))) == 2
        @test length(CliffordGeometry.primitives(Line(0, 1, 0))) == 2
        @test length(CliffordGeometry.primitives(Point(0, 0))) == 1 && isempty(CliffordGeometry.primitives(Infinity()))
    end
end
