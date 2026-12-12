# LSG2D: oriented circles and tangency

```@docs
CliffordGeometry.LSG2D
```

## Cycles and oriented contact

A circle carries an orientation in the sign of its radius (counterclockwise for `r > 0`), a
line in the direction in which it is traversed. Two cycles are in oriented contact when they
touch and run in the same direction at the point of contact; this is a single linear
condition, the vanishing of the inner product of their null vectors:

```@example lsg2d
using CliffordGeometry.LSG2D

a = Circle(0, 0, 1)
(external = istangent(a, Circle(3, 0, -2)),   # touching from outside: opposite orientations
 internal = istangent(a, Circle(1, 0, 2)),    # touching from inside: equal orientations
 line = istangent(a, Line(0, 1, -1)),          # y = -1, traversed in +x direction
 point = istangent(a, Point(0, 1)))            # points on a cycle touch it
```

## Apollonius' problem

The cycles touching three given cycles are the null vectors orthogonal to all three, so
[`apollonius`](@ref CliffordGeometry.LSG2D.apollonius) solves a small linear problem and a quadratic
equation. With fixed orientations there are at most two solutions; trying all orientations
gives the eight circles tangent to three circles:

```@example lsg2d
import CairoMakie

given = (Circle(-2, 0, 1), Circle(2, 0.5, 0.7), Circle(0, 3, 1.2))
sols = apollonius(given...; orientations = :all)
fig = draw(given...; color = :black, linewidth = 2)
draw!(fig.content[1], sols...; color = :tomato)
fig
```

Points and lines are cycles too, so the same call finds circles through points or tangent to
lines:

```@example lsg2d
apollonius(Point(0, 0), Line(0, 1, -1), Circle(3, 1, 1))
```

## Lie transformations

The Möbius transformations of [`CGA2D`](@ref CliffordGeometry.CGA2D) act on cycles, as does the
Laguerre [`offset`](@ref CliffordGeometry.LSG2D.offset), which grows every radius by the same amount
(points become circles) and moves lines sideways. Both preserve oriented contact:

```@example lsg2d
V = offset(0.5)
b = Circle(3, 0, -2)
V(a), V(b), istangent(V(a), V(b))
```

```@example lsg2d
config = (Circle(0, 0, 1), Circle(3, 0, -2), Line(0, 1, -1), Point(-1.5, 1))
fig = draw(config...; color = :black, linewidth = 2)
for δ in (0.25, 0.5, 0.75)
    draw!(fig.content[1], map(offset(δ), config)...; color = :steelblue)
end
fig
```

## Reference

```@autodocs
Modules = [CliffordGeometry.LSG2D]
Order = [:constant, :type, :function]
```
