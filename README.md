# CliffordGeometry.jl

[![Docs](https://img.shields.io/badge/docs-dev-blue.svg)](https://ATell-SoundTheory.github.io/CliffordGeometry.jl/dev)
[![Runtests](https://github.com/ATell-SoundTheory/CliffordGeometry.jl/actions/workflows/Runtests.yml/badge.svg)](https://github.com/ATell-SoundTheory/CliffordGeometry.jl/actions/workflows/Runtests.yml)

Typed geometric frontends for
[CliffordAlgebras.jl](https://github.com/ATell-SoundTheory/CliffordAlgebras.jl): points,
lines, planes, circles, spheres, rigid motions, conformal maps, rotations and Lorentz
transformations as small immutable types that dispatch on what they are and print as
geometry.

| Module | Algebra | Objects |
|--------|---------|---------|
| `CliffordGeometry.PGA2D` | Cl(2,0,1) | `Point`, `Direction`, `Line`, `Motor` |
| `CliffordGeometry.PGA3D` | Cl(3,0,1) | `Point`, `Direction`, `Line`, `Plane`, `Motor` |
| `CliffordGeometry.CGA2D` | Cl(3,1)   | `Point`, `Circle`, `Line`, `PointPair`, `Versor` |
| `CliffordGeometry.CGA3D` | Cl(4,1)   | `Point`, `Sphere`, `Plane`, `Circle`, `Line`, `PointPair`, `Versor` |
| `CliffordGeometry.LSG2D` | Cl(3,2)   | `Cycle` (oriented circle, line, point), `Versor` |
| `CliffordGeometry.VGA2D` | Cl(2)     | `Vector2`, `Rotor` |
| `CliffordGeometry.VGA3D` | Cl(3)     | `Vector3`, `Bivector3`, `Rotor` |
| `CliffordGeometry.STA`   | Cl(1,3)   | `FourVector`, `Field`, `Lorentz` |
| `CliffordGeometry.CSTA` | Cl(2,4)   | `Event`, `Versor`, `Twistor` |

All objects have fixed multivector layouts, so operations are type stable and allocation
free; `multivector(x)` gives access to the underlying `MultiVector` for anything else.

## Installation

```julia
using Pkg
Pkg.add(url = "https://github.com/ATell-SoundTheory/CliffordGeometry.jl")
```

## Examples

Plane geometry:

```julia
julia> using CliffordGeometry.PGA2D

julia> A, B, C = Point(0, 0), Point(4, 0), Point(0, 3);

julia> B ∨ C                              # the line through B and C
Line(-3.0, -4.0, 12.0)

julia> project(A, B ∨ C)                  # foot of the altitude from A
Point(1.44, 1.92)

julia> incircle(A, B, C)
(center = Point(1.0, 1.0), radius = 1.0)

julia> M = rotation(Point(1, 1), π / 2); M(A)
Point(2.0, 0.0)
```

Circles and inversions:

```julia
julia> using CliffordGeometry.CGA2D

julia> c = Circle(Point(0, 0), 1);

julia> points(c ∧ Line(1, 0, -0.5))       # where the circle meets x = 0.5
(Point(0.5, -0.866025), Point(0.5, 0.866025))

julia> inversion(c)(Line(1, 0, -2))       # inversion maps lines to circles
Circle(Point(0.25, 0.0), 0.25)
```

Rigid motions in space:

```julia
julia> using CliffordGeometry.PGA3D

julia> axis = Line(Point(0, 0, 0), Direction(0, 0, 1));

julia> screw(axis, π / 2, 1)(Point(1, 0, 0))
Point(0.0, 1.0, 1.0)

julia> distance(axis, Line(Point(0, 3, 4), Direction(1, 0, 0)))   # skew lines
3.0
```

Rotations and relativity:

```julia
julia> using CliffordGeometry.VGA3D

julia> R = rotor(Vector3(1, 0, 0) => Vector3(0, 1, 0))
rotation(Vector3(0.0, 0.0, 1.0), 1.5708)

julia> using CliffordGeometry.STA

julia> lorentz_force(Field((0, 0, 0), (0, 0, 1)), fourvelocity(0.6, 0, 0))
FourVector(0.0, 0.0, -0.75, 0.0)
```

Each frontend exports its types together with the shared verbs (`meet`, `distance`,
`project`, …). To use several frontends at once, load the verbs with
`using CliffordGeometry` and qualify the types, e.g. `import CliffordGeometry.PGA3D as P3`.

## Plotting

With a Makie backend, `draw(objects...)` and `draw!(ax, objects...)` display any objects;
with Plots.jl, `plot(objects...)` works directly. Load the plotting package with `import`
(e.g. `import CairoMakie`), since Makie also exports `Point`, `Circle` and `Sphere`.

## PGA2D.jl

`CliffordGeometry.PGA2D` supersedes [PGA2D.jl](https://github.com/ATell-SoundTheory/PGA2D.jl).
Its functions are still available as deprecated aliases; see the migration guide in the
documentation.
