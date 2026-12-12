using CliffordGeometry, CliffordGeometry.CSTA
using LinearAlgebra: eigvals, Hermitian, normalize as vnormalize
using Test

@testset "CSTA" begin
    STA = CliffordGeometry.STA
    mink(a, b) = a[1] * b[1] - a[2] * b[2] - a[3] * b[3] - a[4] * b[4]
    rv() = Tuple(randn(4))
    # a random event p and a lightlike displacement from it
    function lightlike_pair()
        p = rv()
        n = vnormalize(randn(3))
        s = 0.5 + rand()
        Event(p...), Event((p .+ s .* (1, n...))...)
    end
    rconf() = translation(rv()...) * Versor(STA.boost(0.4 * (2rand() - 1), 0.3 * (2rand() - 1), 0.2 * (2rand() - 1))) *
              Versor(STA.rotation(Tuple(randn(3)), randn())) * special_conformal((0.1 .* rv())...) * dilation(0.5 + rand())

    @testset "events" begin
        X = Event(1, 2, 3, 4)
        @test coordinates(X) == (1.0, 2.0, 3.0, 4.0) && Event([1, 2, 3, 4]) ≈ X && Event(STA.FourVector(1, 2, 3, 4)) ≈ X
        @test fourvector(X) ≈ STA.FourVector(1, 2, 3, 4) && sprint(show, X) == "Event(1.0, 2.0, 3.0, 4.0)"
        o = Event(0, 0, 0, 0)
        @test interval(o, Event(2, 1, 0, 0)) ≈ 3 && istimelike(o, Event(2, 1, 0, 0))
        @test islightlike(o, Event(1, 0, 1, 0)) && isspacelike(o, Event(0, 1, 0, 0))
        @test abs(CliffordGeometry.CliffordAlgebras.scalar(multivector(X) * multivector(X))) < 1e-12
    end

    @testset "conformal transformations" begin
        for _ in 1:20
            x, a, b = rv(), rv(), 0.1 .* rv()
            X = Event(x...)
            @test coordinates(translation(a...)(X)) |> collect ≈ collect(x .+ a)
            @test coordinates(dilation(2.5)(X)) |> collect ≈ collect(2.5 .* x)
            @test coordinates(special_conformal(b...)(X)) |> collect ≈
                  collect((x .- b .* mink(x, x)) ./ (1 - 2 * mink(b, x) + mink(b, b) * mink(x, x)))
            @test coordinates(inversion()(X)) |> collect ≈ collect(x ./ mink(x, x))
            L = STA.boost(0.3, -0.2, 0.1) * STA.rotation((1, 2, 3), 0.7)
            @test fourvector(Versor(L)(X)) ≈ L(STA.FourVector(x...))
            # conformal maps preserve lightlike separation
            p, q = lightlike_pair()
            V = rconf()
            @test islightlike(V(p), V(q))
        end
        V = rconf()
        @test (inv(V) * V)(Event(1, 2, 3, 4)) ≈ Event(1, 2, 3, 4)
    end

    @testset "twistors" begin
        @test sort(round.(eigvals(Hermitian(CSTA._FORM)); digits = 10)) == [-1, -1, 1, 1]    # signature (2,2)
        for _ in 1:20
            p, q = lightlike_pair()
            Z = twistor(p, q)
            @test isnull(Z) && incident(Z, p) && incident(Z, q)
            # the twistor of the ray is independent of the chosen pair of its events
            (t0, x0...), (t1, x1...) = coordinates(p), coordinates(q)
            r = Event((coordinates(p) .+ 2.7 .* (coordinates(q) .- coordinates(p)))...)
            @test incident(Z, r) && twistor(p, r) ≈ Z
            # the light ray of a null twistor
            ray = lightray(Z)
            d = coordinates(ray.direction)
            @test abs(mink(d, d)) < 1e-9 && incident(Z, ray.origin)
            @test incident(Z, Event((coordinates(ray.origin) .+ 1.3 .* d)...))
            @test vnormalize(collect(d)) ≈ vnormalize(collect(coordinates(q) .- coordinates(p)))
            # conformal transformations act compatibly on events and twistors
            V = rconf()
            W = V(Z)
            @test incident(W, V(p)) && incident(W, V(q)) && isnull(W)
            Y = Twistor(randn(ComplexF64, 4))
            @test inner(V(Y), V(Z)) ≈ inner(Y, Z) && inner(V(Y), V(Y)) ≈ inner(Y, Y)
            @test !isnull(Y) && !incident(Y, p)
            # rays through a common event give orthogonal twistors
            n = vnormalize(randn(3))
            Z2 = twistor(p, Event((coordinates(p) .+ (1, n...))...))
            @test abs(inner(Z, Z2)) < 1e-9
        end
        # skew rays do not meet
        Z1 = twistor(Event(0, 0, 0, 0), Event(1, 1, 0, 0))
        Z2 = twistor(Event(0, 0, 0, 1), Event(1, 0, 1, 1))
        @test abs(inner(Z1, Z2)) > 0.1
        @test_throws DomainError twistor(Event(0, 0, 0, 0), Event(0, 1, 0, 0))
        @test_throws DomainError lightray(Twistor(1, 0, 0, 0) |> Z -> isnull(Z) ? Twistor(1, 2im, 3, 0) : Z)
        @test_throws ArgumentError inversion()(Z1)
        @test Twistor(2im .* collect(coordinates(Z1))) ≈ Z1 && !(Z1 ≈ Z2)
    end
end
