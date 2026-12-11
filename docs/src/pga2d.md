# PGA2D: plane geometry

```@docs
CliffordGeometry.PGA2D
```

## Points, directions and lines

```@example pga2d
using CliffordGeometry.PGA2D

p = Point(1, 2)
d = Direction(1, 1)        # a point at infinity
l = Line(1, -1, 0)         # x - y = 0
coordinates(p), coordinates(l), isideal(d)
```

Lines are oriented: `Line(a, b, c)` has normal `(a, b)` and direction `(b, -a)`, and the
line `p ∨ q` runs from `p` to `q`. Joining a point with a direction gives the line through
the point in that direction; two parallel lines meet in a direction.

```@example pga2d
p ∨ Point(3, 0), p ∨ d, Line(0, 1, 0) ∧ Line(0, 1, -2)
```

## Metric constructions

```@example pga2d
A, B, C = Point(0, 0), Point(4, 0), Point(0, 3)
(
    area = area(A, B, C),
    perimeter = perimeter([A, B, C]),
    angle_at_A = angle(B, A, C),
    altitude = distance(A, B ∨ C),
    incircle = incircle(A, B, C),
    circumcircle = circumcircle(A, B, C),
)
```

```@example pga2d
import CairoMakie

fig = draw(A, B, C, A ∨ B, B ∨ C, C ∨ A; color = :black, axis = (; limits = (-2, 6, -2, 5)))
draw!(perpendicular(B ∨ C, A), perpendicular(C ∨ A, B), perpendicular(A ∨ B, C); color = :steelblue, linewidth = 1)
draw!(bisector(A, B), bisector(B, C), bisector(C, A); color = :orange, linewidth = 1)
draw!(orthocenter(A, B, C), circumcenter(A, B, C), centroid(A, B, C); color = :red)
fig
```

The orthocenter, circumcenter and centroid lie on the Euler line.

## Motors

Rotations and translations are [`Motor`](@ref CliffordGeometry.PGA2D.Motor)s. They compose with `*`, have
fractional powers, and interpolate along the shortest rigid motion.

```@example pga2d
R = rotation(Point(2, 1), π / 2)
T = translation(1, 0)
(R * T)(Point(0, 0)), R^0.5, motor(Line(0, 1, 0) => Line(1, 0, -1))
```

```@example pga2d
square = [Point(0, 0), Point(1, 0), Point(1, 1), Point(0, 1)]
M = translation(4, 1) * rotation(Point(0.5, 0.5), 2π / 3)
fig = CairoMakie.Figure()
ax = CairoMakie.Axis(fig[1, 1]; aspect = CairoMakie.DataAspect())
for t in range(0, 1; length = 7)
    ps = interpolate(Motor(), M, t).(square)
    CairoMakie.poly!(ax, [CairoMakie.Point2f(coordinates(q)...) for q in ps]; color = (:purple, 0.1 + 0.6t), strokewidth = 1)
end
draw!(ax, center(M); color = :black)
fig
```

The interpolated motors rotate the square about the fixed point of `M`.

## Reference

```@autodocs
Modules = [CliffordGeometry.PGA2D]
Order = [:constant, :type, :function]
```
