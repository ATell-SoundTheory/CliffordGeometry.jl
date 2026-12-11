using CliffordGeometry, CliffordGeometry.STA
using Test

@testset "STA" begin
    rv() = 0.9 .* (2 .* rand(3) .- 1) ./ sqrt(3)

    @testset "four-vectors" begin
        a = FourVector(2, 1, 0, 0)
        @test coordinates(a) == (2.0, 1.0, 0.0, 0.0)
        @test dot(a, a) ≈ 3
        @test istimelike(a) && isspacelike(FourVector(0, 1, 0, 0)) && islightlike(FourVector(1, 1, 0, 0))
        @test interval(FourVector(0, 0, 0, 0), FourVector(5, 3, 0, 0)) ≈ 16
        @test proper_time(FourVector(0, 0, 0, 0), FourVector(5, 3, 0, 0)) ≈ 4
        @test_throws DomainError proper_time(FourVector(0, 0, 0, 0), FourVector(1, 3, 0, 0))
        u = fourvelocity(0.6, 0, 0)
        @test u ≈ FourVector(1.25, 0.75, 0, 0)
        @test dot(u, u) ≈ 1
        @test collect(velocity(u)) ≈ [0.6, 0, 0]
        @test lorentz_factor(u) ≈ 1.25 && rapidity(u) ≈ atanh(0.6)
        @test_throws DomainError fourvelocity(1, 0, 0)
        @test sprint(show, a) == "FourVector(2.0, 1.0, 0.0, 0.0)"
        @test u + a ≈ FourVector(3.25, 1.75, 0, 0)
    end

    @testset "Lorentz transformations" begin
        t = FourVector(1, 0, 0, 0)
        @test boost(0.6, 0, 0)(t) ≈ fourvelocity(0.6, 0, 0)
        @test boost((1, 0, 0), atanh(0.6))(t) ≈ fourvelocity(0.6, 0, 0)
        @test rotation((0, 0, 1), π / 2)(FourVector(0, 1, 0, 0)) ≈ FourVector(0, 0, 1, 0)
        @test collect(coordinates(fourvelocity(0.6, 0, 0); observer = fourvelocity(0.6, 0, 0))) ≈ [1, 0, 0, 0]
        for _ in 1:20
            v, w = rv(), rv()
            L = boost(v...) * rotation(Tuple(randn(3)), 2π * rand())
            a, b = FourVector(randn(4)...), FourVector(randn(4)...)
            @test dot(L(a), L(b)) ≈ dot(a, b)
            @test inv(L)(L(a)) ≈ a
            u1, u2 = fourvelocity(v...), fourvelocity(w...)
            @test lorentz(u1 => u2)(u1) ≈ u2
            # relativistic velocity addition along one axis
            β1, β2 = 0.9 * rand(), 0.9 * rand()
            @test velocity((boost(β1, 0, 0) * boost(β2, 0, 0))(t))[1] ≈ (β1 + β2) / (1 + β1 * β2)
            F = Field(Tuple(randn(3)), Tuple(randn(3)))
            @test all(invariants(L(F)) .≈ invariants(F))
            @test L(lorentz_force(F, u1)) ≈ lorentz_force(L(F), L(u1))
        end
    end

    @testset "electromagnetic fields" begin
        E, B = (1.0, 2.0, 3.0), (-1.0, 0.5, 2.0)
        F = Field(E, B)
        @test all(electric(F) .≈ E) && all(magnetic(F) .≈ B)
        I1, I2 = invariants(F)
        @test I1 ≈ sum(abs2, E) - sum(abs2, B)
        @test I2 ≈ sum(E .* B)
        @test sprint(show, Field((1, 0, 0), (0, 0, 2))) == "Field((1.0, 0.0, 0.0), (0.0, 0.0, 2.0))"
        # Lorentz force q γ (E + v × B)
        u = fourvelocity(0.6, 0, 0)
        @test lorentz_force(Field((0, 0, 0), (0, 0, 1)), u) ≈ FourVector(0, 0, -0.75, 0)
        @test lorentz_force(Field((2, 0, 0), (0, 0, 0)), FourVector(1, 0, 0, 0); q = 3) ≈ FourVector(0, 6, 0, 0)
        # a pure magnetic field seen from a moving frame acquires E = -v × B (to first order γ)
        Fm = boost(-0.6, 0, 0)(Field((0, 0, 0), (0, 0, 1)))
        @test collect(electric(Fm)) ≈ [0, 0.75, 0] || collect(electric(Fm)) ≈ [0, -0.75, 0]
        @test magnetic(Fm)[3] ≈ 1.25
    end
end
