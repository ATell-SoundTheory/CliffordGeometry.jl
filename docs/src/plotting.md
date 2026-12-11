# Plotting

CliffordGeometry draws its objects with Makie or Plots.jl through package extensions: load
either plotting package and the corresponding methods become available.

## Makie

```@example plotting
import CairoMakie
using CliffordGeometry
import CliffordGeometry.CGA2D as C

p, q, r = C.Point(0, 0), C.Point(3, 0), C.Point(1, 2)
fig = draw(p, q, r, C.Circle(p, q, r), C.Line(p, q); color = :black)
draw!(C.Circle(C.Point(1, 1), 1); color = :red, linewidth = 3)
fig
```

- [`draw`](@ref)`(objects...; figure, axis, kwargs...)` creates a figure with a 2D axis, or
  a 3D axis if any object is three-dimensional.
- [`draw!`](@ref)`([ax,] objects...; kwargs...)` adds objects to an axis (by default the
  current one).
- Keyword arguments: `color`, `linewidth`, `markersize`, `alpha` (for surfaces) and
  `extent` (the half-size of the region in which infinite 3D lines and planes are drawn;
  by default a margin around the finite objects); others are passed on to Makie.
  Infinite 2D lines always span the axis limits.
- Vectors and tuples of objects can be passed as well.

Objects without a drawable shape (transformations, imaginary circles and spheres, objects at
infinity) are skipped.

!!! note "Name clashes"
    Makie exports `Point`, `Circle` and `Sphere` (from GeometryBasics) as well as
    `translation`, and Plots exports `center`. Loading a plotting package with `using`
    next to a frontend therefore makes these names ambiguous. Load the plotting package
    with `import CairoMakie` (and qualify the few Makie functions you need), or import the
    clashing names explicitly, e.g. `using CliffordGeometry.CGA2D: Point, Circle`.

## Plots.jl

```julia
import Plots
using CliffordGeometry.PGA2D
A, B, C = Point(0, 0), Point(4, 0), Point(1, 3)
Plots.plot(A, B, C, A ∨ B, B ∨ C, C ∨ A; color = :black)
Plots.plot!([circumcenter(A, B, C), incenter(A, B, C)]; color = :red)
```

The recipe supports the same objects. Infinite 2D lines span the axis limits; 3D lines and
planes are drawn within ±3 of their point closest to the origin, and spheres and planes as
wireframes.
