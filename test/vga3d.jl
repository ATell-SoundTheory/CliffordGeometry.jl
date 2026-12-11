using CliffordGeometry, CliffordGeometry.VGA3D
using LinearAlgebra: I as Id, det
using Test

@testset "VGA3D" begin
    rv() = Vector3(randn(), randn(), randn())
    vec3(v) = collect(coordinates(v))

    @testset "vector algebra" begin
        u, v = Vector3(1, 2, 3), Vector3(-1, 0, 2)
        @test u + v ≈ Vector3(0, 2, 5) && u - v ≈ Vector3(2, 2, 1) && 2u ≈ Vector3(2, 4, 6) && u / 2 ≈ Vector3(0.5, 1, 1.5)
        @test !(u ≈ 2u)
        @test dot(u, v) ≈ 5
        @test cross(u, v) ≈ Vector3(4, -5, 2)
        @test coordinates(u ∧ v) == coordinates(cross(u, v))
        @test normal(u ∧ v) ≈ cross(u, v)
        @test norm(u) ≈ sqrt(14) && norm(u ∧ v) ≈ norm(cross(u, v))
        @test angle(Vector3(1, 0, 0), Vector3(1, 1, 0)) ≈ π / 4
        @test project(u, Vector3(0, 0, 2)) ≈ Vector3(0, 0, 3)
        @test project(u, Vector3(1, 0, 0) ∧ Vector3(0, 1, 0)) ≈ Vector3(1, 2, 0)
        @test reject(u, Vector3(0, 0, 1)) ≈ Vector3(1, 2, 0)
        @test reflect(u, Vector3(0, 0, 1)) ≈ Vector3(1, 2, -3)
        @test reflect(u, Vector3(1, 0, 0) ∧ Vector3(0, 1, 0)) ≈ Vector3(1, 2, -3)
        @test sprint(show, u) == "Vector3(1.0, 2.0, 3.0)"
        @test sprint(show, Bivector3(1, 2, 3)) == "Bivector3(1.0, 2.0, 3.0)"
        for _ in 1:20
            a, b = rv(), rv()
            @test vec3(project(a, b)) + vec3(reject(a, b)) ≈ vec3(a)
            @test abs(dot(reject(a, b), b)) < 1e-12
            B = a ∧ b
            c = rv()
            @test abs(dot(reject(c, B), a)) < 1e-12 && abs(dot(reject(c, B), b)) < 1e-12
        end
    end

    @testset "rotors" begin
        R = rotation(Vector3(0, 0, 1), π / 2)
        @test R(Vector3(1, 0, 0)) ≈ Vector3(0, 1, 0)
        @test rotation(Vector3(1, 0, 0) ∧ Vector3(0, 1, 0), π / 2)(Vector3(1, 0, 0)) ≈ Vector3(0, 1, 0)
        @test angle(R) ≈ π / 2 && axis(R) ≈ Vector3(0, 0, 1)
        @test sprint(show, R) == "rotation(Vector3(0.0, 0.0, 1.0), 1.5708)"
        @test sprint(show, Rotor()) == "Rotor()"
        @test rotation_matrix(R) ≈ [0 -1 0; 1 0 0; 0 0 1]
        for _ in 1:20
            n, θ = rv(), π * rand()
            R = rotation(n, θ)
            @test angle(R) ≈ θ && axis(R) ≈ normalize(n)
            u, v = rv(), rv()
            @test dot(R(u), R(v)) ≈ dot(u, v)
            @test R(cross(u, v)) ≈ cross(R(u), R(v))
            @test R(u ∧ v) ≈ R(u) ∧ R(v)
            @test inv(R)(R(u)) ≈ u
            S = rotation(rv(), 2π * rand())
            @test (R * S)(u) ≈ R(S(u))
            M = rotation_matrix(R)
            @test M' * M ≈ Id && det(M) ≈ 1
            @test M * vec3(u) ≈ vec3(R(u))
            @test Rotor(M) ≈ R
            @test Rotor(rotation_matrix(S)) ≈ S
            @test (R^0.5 * R^0.5) ≈ R
            @test interpolate(R, S, 0) ≈ R && interpolate(R, S, 1) ≈ S
            @test angle(interpolate(Rotor(), R, 0.25)) ≈ θ / 4
            a, b = rv(), rv()
            @test normalize(rotor(a => b)(a)) ≈ normalize(b)
            @test angle(rotor(a => b)) ≈ angle(a, b)
        end
        a = Vector3(1, 2, 3)
        @test normalize(rotor(a => -a)(a)) ≈ -normalize(a)
        # Shepperd branches
        for R in (rotation(Vector3(1, 0, 0), 3.0), rotation(Vector3(0, 1, 0), 3.0), rotation(Vector3(0, 0, 1), 3.0))
            @test Rotor(rotation_matrix(R)) ≈ R
        end
    end

    @testset "type stability" begin
        u, v = Vector3(1, 2, 3), Vector3(0, 1, 0)
        R = rotation(u, 1.0)
        @test @inferred(R(v)) isa Vector3{Float64}
        @test @inferred(u ∧ v) isa Bivector3{Float64}
        @test @inferred(R * R) isa Rotor{Float64}
        @test @inferred(u + v) isa Vector3{Float64}
    end
end
