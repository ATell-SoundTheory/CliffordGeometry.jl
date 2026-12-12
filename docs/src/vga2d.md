# VGA2D: plane vectors and rotors

```@docs
CliffordGeometry.VGA2D
```

## Vectors

```@example vga2d
using CliffordGeometry.VGA2D

u, v = Vector2(1, 0), Vector2(1, 2)
(dot = dot(u, v), area = u ∧ v, angle = signed_angle(u, v), perpendicular = perpendicular(v),
 project = project(v, u), reject = reject(v, u), reflect = reflect(v, Vector2(1, 0)))
```

The outer product `u ∧ v` of plane vectors is a multiple of the unit bivector `e12`, the
oriented unit area; it is returned as that multiple, the signed area `u × v`.

## Rotors and complex numbers

The even subalgebra of Cl(2) is the complex numbers, with the bivector `e12` as imaginary
unit (`e12² = -1`). Plane rotors are its unit elements:

```@example vga2d
R = rotation(π / 3)
R(u), angle(R), rotation_matrix(R), complex(R)
```

`complex(R)` is `exp(iθ)` for the rotation by `θ` (the rotor itself holds the half angle),
so rotating a vector is multiplying complex numbers:

```@example vga2d
complex(R(v)) ≈ complex(R) * complex(v)
```

```@example vga2d
import CairoMakie

fig = draw([rotation(θ)(Vector2(1, 0.3)) for θ in range(0, π; length = 7)]...; color = :purple)
fig
```

## Reference

```@autodocs
Modules = [CliffordGeometry.VGA2D]
Order = [:constant, :type, :function]
```
