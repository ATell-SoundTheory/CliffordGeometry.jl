# VGA3D: vectors and rotors

```@docs
CliffordGeometry.VGA3D
```

## Vectors and bivectors

```@example vga3d
using CliffordGeometry.VGA3D

u, v = Vector3(1, 0, 0), Vector3(1, 2, 0)
(dot = dot(u, v), cross = cross(u, v), wedge = u ∧ v, angle = angle(u, v),
 project = project(v, u), reject = reject(v, u), reflect = reflect(v, Vector3(1, 0, 0)))
```

The bivector `u ∧ v` is the oriented plane element spanned by `u` and `v`. It shares its
coordinates with `u × v`, but unlike the cross product it is defined in any dimension and
transforms correctly under reflections.

## Rotors

```@example vga3d
R = rotation(Vector3(0, 0, 1), π / 2)
R(Vector3(1, 0, 0)), axis(R), angle(R), rotation_matrix(R)
```

Rotors compose with `*`, convert to and from rotation matrices, and interpolate along
great circles (slerp):

```@example vga3d
R1 = rotation(Vector3(1, 0, 0), π / 2)
R2 = rotation(Vector3(0, 1, 0), π / 2)
Rotor(rotation_matrix(R1 * R2)) ≈ R1 * R2, interpolate(R1, R2, 0.5)
```

```@example vga3d
import CairoMakie

a = Vector3(1, 0, 0)
R = rotor(a => Vector3(0, 0.6, 0.8)) * rotation(Vector3(1, 1, 1), 2π / 3)
fig = draw(Vector3(1, 0, 0) ∧ Vector3(0, 1, 0); color = :gray, figure = (; size = (600, 500)))
draw!([interpolate(Rotor(), R, t)(a) for t in range(0, 1; length = 6)]...; color = :purple)
fig
```

## Reference

```@autodocs
Modules = [CliffordGeometry.VGA3D]
Order = [:constant, :type, :function]
```
