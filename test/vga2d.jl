using CliffordGeometry, CliffordGeometry.VGA2D
using Test

@testset "VGA2D" begin
    rv() = Vector2(randn(), randn())

    @testset "vector algebra" begin
        u, v = Vector2(1, 2), Vector2(-1, 3)
        @test u + v ≈ Vector2(0, 5) && 2u ≈ Vector2(2, 4) && !(u ≈ 2u)
        @test dot(u, v) ≈ 5 && cross(u, v) ≈ 5 && u ∧ v ≈ 5 && v ∧ u ≈ -5
        @test norm(Vector2(3, 4)) ≈ 5 && norm(normalize(u)) ≈ 1
        @test signed_angle(Vector2(1, 0), Vector2(1, 1)) ≈ π / 4
        @test signed_angle(Vector2(1, 1), Vector2(1, 0)) ≈ -π / 4
        @test angle(Vector2(1, 1), Vector2(1, 0)) ≈ π / 4
        @test perpendicular(Vector2(1, 2)) ≈ Vector2(-2, 1)
        @test project(u, Vector2(2, 0)) ≈ Vector2(1, 0) && reject(u, Vector2(2, 0)) ≈ Vector2(0, 2)
        @test reflect(u, Vector2(0, 1)) ≈ Vector2(1, -2)
        @test Vector2(1 + 2im) ≈ u && complex(u) == 1 + 2im
        @test Vector2([1, 2]) ≈ u && Vector2((1, 2)) ≈ u && coordinates(u) == (1.0, 2.0)
        @test sprint(show, u) == "Vector2(1.0, 2.0)"
    end

    @testset "rotors" begin
        R = rotation(π / 2)
        @test R(Vector2(1, 0)) ≈ Vector2(0, 1)
        @test angle(rotation(3.0)) ≈ 3.0 && angle(rotation(-1.0)) ≈ -1.0
        @test rotation_matrix(R) ≈ [0 -1; 1 0]
        @test sprint(show, R) == "rotation(1.5708)" && sprint(show, Rotor()) == "Rotor()"
        for _ in 1:20
            a, b, θ, φ = rv(), rv(), 4rand() - 2, 4rand() - 2
            Rθ, Rφ = rotation(θ), rotation(φ)
            @test (Rθ * Rφ)(a) ≈ Rθ(Rφ(a)) && (Rθ * Rφ) ≈ rotation(θ + φ)
            @test inv(Rθ)(Rθ(a)) ≈ a
            @test normalize(rotor(a => b)(a)) ≈ normalize(b)
            @test Rotor(rotation_matrix(Rθ)) ≈ Rθ
            @test collect(coordinates(Rθ(a))) ≈ rotation_matrix(Rθ) * collect(coordinates(a))
            @test complex(Rθ(a)) ≈ complex(Rθ) * complex(a) && Rotor(complex(Rθ)) ≈ Rθ
            @test Rθ^0.5 * Rθ^0.5 ≈ Rθ
            @test interpolate(Rθ, Rφ, 0) ≈ Rθ && interpolate(Rθ, Rφ, 1) ≈ Rφ
        end
    end
end
