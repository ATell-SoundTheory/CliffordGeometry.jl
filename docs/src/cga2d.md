# CGA2D: circles

```@docs
CliffordGeometry.CGA2D
```

## Circles, lines and point pairs

In conformal geometry lines are circles through infinity, so one type,
[`Circle`](@ref CliffordGeometry.CGA2D.Circle), covers both, and constructions handle them uniformly: the
"circle" through three collinear points is a line.

```@example cga2d
using CliffordGeometry.CGA2D

p, q, r = Point(1, 0), Point(0, 1), Point(-1, 0)
c = p ∨ q ∨ r
(circle = c, center = center(c), radius = radius(c), collinear = Point(0, 0) ∨ Point(1, 1) ∨ Point(2, 2))
```

Circles intersect in [`PointPair`](@ref CliffordGeometry.CGA2D.PointPair)s, which may be real, *flat* (one point and
infinity, where two lines meet) or *imaginary* (circles that miss each other):

```@example cga2d
c1, c2 = Circle(Point(0, 0), 1), Circle(Point(1, 0), 1)
points(c1 ∧ c2), points(Line(1, 0, 0) ∧ Line(0, 1, -2)), c1 ∧ Circle(Point(5, 0), 1)
```

The intersection angle and the power of a point:

```@example cga2d
angle(c1, c2), angle(c1, Circle(Point(1, 1), 1)), power(Point(3, 0), c1)
```

## Conformal maps

A [`Versor`](@ref CliffordGeometry.CGA2D.Versor) is a translation, rotation, dilation, inversion or any composition of
these (a Möbius transformation). Inversion in a circle maps circles and lines to circles and
lines and preserves angles:

```@example cga2d
import CairoMakie

unit = Circle(Point(0, 0), 1)
inv_unit = inversion(unit)
grid = [[Line(1, 0, -x) for x in -2:0.5:2]; [Line(0, 1, -y) for y in -2:0.5:2]]
fig = draw(unit; color = :black, axis = (; limits = (-2.2, 2.2, -2.2, 2.2)))
draw!(grid...; color = (:gray, 0.5), linewidth = 1)
draw!(inv_unit.(grid)...; color = :steelblue, linewidth = 1)
fig
```

```@example cga2d
V = rotation(π / 4) * dilation(2) * inversion(Circle(Point(1, 0), 1))
V isa Versor{:odd}, V(Point(3, 0)), V(Line(0, 1, 0))
```

## Reference

```@autodocs
Modules = [CliffordGeometry.CGA2D]
Order = [:constant, :type, :function]
```
