# PGA3D: space geometry

```@docs
CliffordGeometry.PGA3D
```

## Incidence

Points join to lines and planes; planes meet in lines and points. All of it is oriented:
`p ∨ q` runs from `p` to `q`, the plane through three points has its normal by the
right-hand rule, and two planes meet in a line with direction `n₁ × n₂`.

```@example pga3d
using CliffordGeometry.PGA3D

p, q, r = Point(1, 0, 0), Point(0, 1, 0), Point(0, 0, 1)
π₁ = p ∨ q ∨ r
l = Line(Point(0, 0, 0), Direction(1, 2, 3))
(plane = π₁, normal = normal(π₁), crossing = l ∧ π₁, axis = Plane(1, 0, 0, 0) ∧ Plane(0, 1, 0, 0))
```

Lines carry Plücker coordinates:

```@example pga3d
coordinates(Point(1, 0, 0) ∨ Point(1, 0, 1))
```

## Distances and angles

`distance` works between all pairs of points, lines and planes, including skew lines:

```@example pga3d
l1 = Line(Point(0, 0, 0), Direction(1, 0, 0))
l2 = Line(Point(0, 0, 2), Direction(0, 1, 0))
distance(l1, l2), angle(l1, l2), distance(Point(3, 4, 5), π₁), angle(l, π₁)
```

## Motors

A [`Motor`](@ref CliffordGeometry.PGA3D.Motor) is any rigid motion: a rotation about a line, a translation, or a
screw motion combining both. Motors compose, invert, take fractional powers and
interpolate along screw motions. (Motors form a double cover: a full turn `M` and `-M` are
the same motion, so `interpolate` always takes the shortest path.)

```@example pga3d
axis = Line(Point(1, 0, 0), Direction(0, 0, 1))
R = rotation(axis, π / 2)
S = screw(axis, π / 2, 1)
R(Point(0, 0, 0)), S(Point(0, 0, 0)), S^0.5, motor(Plane(0, 0, 1, 0) => Plane(1, 0, 0, -2))
```

```@example pga3d
import CairoMakie

zaxis = Line(Point(0, 0, 0), Direction(0, 0, 1))
ps = [screw(zaxis, 4π * t, 3t)(Point(1, 0, 0)) for t in range(0, 1; length = 41)]
fig = draw(zaxis; color = :gray, extent = 3, figure = (; size = (600, 500)))
draw!(ps; color = :purple, markersize = 8)
fig
```

## Reference

```@autodocs
Modules = [CliffordGeometry.PGA3D]
Order = [:constant, :type, :function]
```
