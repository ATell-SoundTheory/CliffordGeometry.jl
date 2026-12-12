# Conversions

Objects convert to and from the representations used elsewhere in the Julia ecosystem.

## Coordinates

Points, directions and vectors accept their coordinates as separate numbers, a tuple, or any
vector, including `StaticArrays.SVector` and `GeometryBasics.Point`; `coordinates` returns a
tuple:

```@example conversions
using CliffordGeometry, StaticArrays
using CliffordGeometry: PGA3D, VGA3D

p = PGA3D.Point(SVector(1.0, 2.0, 3.0))
coordinates(p), PGA3D.Point(coordinates(p)) ≈ p, SVector(coordinates(p))
```

## Rotations: matrices and quaternions

Rotors convert to and from rotation matrices (`rotation_matrix`, `Rotor(M)`) and, in 3D,
unit quaternions `(w, x, y, z)` (`quaternion`, `Rotor(q)`):

```@example conversions
R = VGA3D.rotation(VGA3D.Vector3(0, 0, 1), π / 2)
q = VGA3D.quaternion(R)
q, VGA3D.Rotor(q) ≈ R, VGA3D.rotation_matrix(R)
```

With [Rotations.jl](https://github.com/JuliaGeometry/Rotations.jl) loaded, rotors also
convert to `QuatRotation`, `RotMatrix` and (in 2D) `Angle2d`. Since Rotations.jl rotations are
matrices, `Rotor(r)` accepts any of them:

```@example conversions
using Rotations
QuatRotation(R), VGA3D.Rotor(RotXYZ(0.1, 0.2, 0.3))
```

## Rigid motions: homogeneous matrices

Motors of PGA2D and PGA3D convert to and from homogeneous transformation matrices
`[R t; 0 1]`:

```@example conversions
M = PGA3D.translation(1, 2, 3) * PGA3D.rotation(PGA3D.Line(PGA3D.Point(0, 0, 0), PGA3D.Point(0, 0, 1)), π / 2)
H = homogeneous_matrix(M)
```

```@example conversions
H * [1, 0, 0, 1], coordinates(M(PGA3D.Point(1, 0, 0))), PGA3D.Motor(H) ≈ M
```
