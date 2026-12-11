# CGA3D: spheres

```@docs
CliffordGeometry.CGA3D
```

## Spheres, circles and point pairs

```@example cga3d
using CliffordGeometry.CGA3D

s1 = Sphere(Point(0, 0, 0), 1)
s2 = Sphere(Point(1, 0, 0), 1)
c = s1 ∧ s2                                 # a circle
(circle = c, center = center(c), radius = radius(c), carrier = carrier(c))
```

```@example cga3d
points(c ∧ Plane(0, 0, 1, 0))               # where the circle crosses z = 0
```

Spheres and circles through points, and lines and planes as their flat limits:

```@example cga3d
Sphere(Point(1, 0, 0), Point(0, 1, 0), Point(-1, 0, 0), Point(0, 0, 1)),
Circle(Point(1, 0, 0), Point(0, 1, 0), Point(0, 0, 1)),
Line(Point(0, 0, 0), Point(1, 1, 0)) ∧ Plane(1, 0, 0, -2)
```

## Conformal maps

```@example cga3d
import CairoMakie

s = Sphere(Point(0, 0, 0), 1)
planes = [Plane(0, 0, 1, -z) for z in (1.5, 2.0, 3.0)]
fig = draw(s; color = :gray, figure = (; size = (600, 500)))
draw!(inversion(s).(planes)...; color = :steelblue)
fig
```

Inversion in the unit sphere maps the planes `z = 1.5, 2, 3` to spheres through the
origin.

## Reference

```@autodocs
Modules = [CliffordGeometry.CGA3D]
Order = [:constant, :type, :function]
```
