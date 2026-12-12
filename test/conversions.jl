using CliffordGeometry
using CliffordGeometry: VGA2D, VGA3D, PGA2D, PGA3D, CGA2D, CGA3D, STA
using StaticArrays, Rotations
using Test

@testset "conversions" begin
    @testset "points and vectors from coordinate collections" begin
        @test PGA2D.Point((1, 2)) ≈ PGA2D.Point(1, 2) && PGA2D.Direction([1, 2]) ≈ PGA2D.Direction(1, 2)
        @test PGA3D.Point(SVector(1, 2, 3)) ≈ PGA3D.Point(1, 2, 3) && PGA3D.Direction((1, 2, 3)) ≈ PGA3D.Direction(1, 2, 3)
        @test CGA2D.Point([1.0, 2.0]) ≈ CGA2D.Point(1, 2) && CGA3D.Point(SVector(1, 2, 3)) ≈ CGA3D.Point(1, 2, 3)
        @test VGA3D.Vector3([1, 2, 3]) ≈ VGA3D.Vector3(1, 2, 3) && STA.FourVector((1, 2, 3, 4)) ≈ STA.FourVector(1, 2, 3, 4)
        p = PGA3D.Point(0.5, -1, 2)
        @test PGA3D.Point(coordinates(p)) ≈ p
        @test_throws DimensionMismatch PGA2D.Point([1, 2, 3])
    end

    @testset "quaternions and Rotations.jl" begin
        for _ in 1:20
            R = VGA3D.rotation(VGA3D.Vector3(randn(), randn(), randn()), 3 * rand())
            q = VGA3D.quaternion(R)
            @test sum(abs2, q) ≈ 1 && VGA3D.Rotor(q) ≈ R
            # quaternion conventions agree with Rotations.jl and the rotation matrix
            @test QuatRotation(R) ≈ RotMatrix{3}(VGA3D.rotation_matrix(R)) && RotMatrix(R) ≈ VGA3D.rotation_matrix(R)
            @test VGA3D.Rotor(QuatRotation(q...)) ≈ R && VGA3D.Rotor(RotXYZ(0.1, 0.2, 0.3)) ≈ VGA3D.Rotor(Matrix(RotXYZ(0.1, 0.2, 0.3)))
        end
        @test VGA3D.quaternion(VGA3D.rotation(VGA3D.Vector3(0, 0, 1), π / 2)) |> collect ≈ [cos(π / 4), 0, 0, sin(π / 4)]
        R2 = VGA2D.rotation(0.7)
        @test Angle2d(R2) ≈ Angle2d(0.7) && RotMatrix(R2) ≈ RotMatrix{2}(0.7) && VGA2D.Rotor(Angle2d(0.7)) ≈ R2
    end

    @testset "homogeneous matrices" begin
        for _ in 1:20
            axis = PGA3D.Line(PGA3D.Point(randn(), randn(), randn()), PGA3D.Point(randn(), randn(), randn()))
            M = PGA3D.translation(randn(), randn(), randn()) * PGA3D.rotation(axis, 3 * rand())
            H = homogeneous_matrix(M)
            x = randn(3)
            @test (H * [x; 1])[1:3] ≈ collect(coordinates(M(PGA3D.Point(x))))
            @test PGA3D.Motor(H) ≈ M && H[4, :] == [0, 0, 0, 1]
            M2 = PGA2D.translation(randn(), randn()) * PGA2D.rotation(PGA2D.Point(randn(), randn()), 3 * rand())
            H2 = homogeneous_matrix(M2)
            y = randn(2)
            @test (H2 * [y; 1])[1:2] ≈ collect(coordinates(M2(PGA2D.Point(y))))
            @test PGA2D.Motor(H2) ≈ M2
        end
        @test homogeneous_matrix(PGA3D.Motor()) ≈ [1 0 0 0; 0 1 0 0; 0 0 1 0; 0 0 0 1]
    end
end
