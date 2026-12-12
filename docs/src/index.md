# CliffordGeometry.jl

Typed geometric frontends for
[CliffordAlgebras.jl](https://github.com/ATell-SoundTheory/CliffordAlgebras.jl).

Geometric algebras represent points, lines, circles, rotations and much more as
multivectors, and a handful of products (`∧`, `∨`, the sandwich product) construct,
intersect and transform them. CliffordGeometry wraps these multivectors in small immutable
types such as `Point`, `Line`, `Circle` and `Motor`, so that

- operations dispatch on what an object *is*: `p ∨ q` of two points is a line, `l ∧ m` of
  two lines is a point, `distance` works between any pair of objects for which it makes sense;
- results print as geometry (`Point(1.0, 2.0)`, `Circle(Point(0.0, 0.0), 1.0)`,
  `rotation(Point(1.0, 1.0), 1.5708)`) instead of as multivector coefficients;
- every object has a fixed coefficient layout, so all operations are type stable and run
  at the speed of the underlying multivector arithmetic, with no allocations;
- the multivector is always available through [`multivector`](@ref) for anything the
  frontends do not cover.

## Frontends

| Module | Algebra | Objects | Typical use |
|--------|---------|---------|-------------|
| [`PGA2D`](pga2d.md) | Cl(2,0,1) | `Point`, `Direction`, `Line`, `Motor` | plane geometry, constructions, rigid motions |
| [`PGA3D`](pga3d.md) | Cl(3,0,1) | `Point`, `Direction`, `Line`, `Plane`, `Motor` | 3D geometry, robotics, graphics |
| [`CGA2D`](cga2d.md) | Cl(3,1)   | `Point`, `Circle`, `Line`, `PointPair`, `Versor` | circles, inversions, Möbius maps |
| [`CGA3D`](cga3d.md) | Cl(4,1)   | `Point`, `Sphere`, `Plane`, `Circle`, `Line`, `PointPair`, `Versor` | spheres, circles, conformal maps |
| [`LSG2D`](lsg2d.md) | Cl(3,2)   | `Cycle`, `Versor` | oriented circles, tangency, Apollonius, offsets |
| [`VGA2D`](vga2d.md) | Cl(2)     | `Vector2`, `Rotor` | plane vectors, rotations, complex numbers |
| [`VGA3D`](vga3d.md) | Cl(3)     | `Vector3`, `Bivector3`, `Rotor` | vectors, rotations, interpolation |
| [`STA`](sta.md)     | Cl(1,3)   | `FourVector`, `Field`, `Lorentz` | special relativity, electromagnetism |
| [`CSTA`](csta.md) | Cl(2,4)   | `Event`, `Versor`, `Twistor` | conformal spacetime, twistors |

## Installation

```julia
using Pkg
Pkg.add(url = "https://github.com/ATell-SoundTheory/CliffordGeometry.jl")
```

## A first example

```@example index
using CliffordGeometry.PGA2D

A, B, C = Point(0, 0), Point(4, 0), Point(1, 3)
side = B ∨ C                       # the line through B and C
foot = project(A, side)            # foot of the altitude from A
distance(A, side), distance(A, foot)
```

```@example index
M = rotation(circumcenter(A, B, C), π / 3)
M(A), M(B)
```

## Working with several frontends

Each frontend is a submodule that exports its object types together with the generic
verbs (`meet`, `distance`, `project`, …). The verbs are shared functions, so loading two
frontends never makes them ambiguous, but type names such as `Point` exist in several
frontends. When you need more than one, load the verbs from the core module and qualify the
types:

```@example index
using CliffordGeometry                 # the generic verbs
import CliffordGeometry.PGA3D as P3
import CliffordGeometry.CGA3D as C3

l = P3.Line(P3.Point(0, 0, 0), P3.Point(1, 1, 1))
s = C3.Sphere(C3.Point(0, 0, 0), 1)
distance(P3.Point(1, 0, 0), l), radius(s)
```

## Conventions

- Numbers: integer arguments are converted to floating point; other number types are kept,
  so rational inputs give exact results where the construction allows it.
- Equality: `==` compares the stored multivectors exactly. `≈` compares geometry: objects
  are normalized first, so `Point(1, 2) ≈ Point(2 * multivector(Point(1, 2)))`.
  Transformations `T` and `-T` act identically and compare equal, and so do the unoriented
  conformal objects. Vectors and other [`LinearObject`](@ref)s compare exactly, since their
  magnitude matters.
- Orientation: PGA objects are oriented. `p ∨ q` runs from `p` to `q`, planes through three
  points follow the right-hand rule, and rotations are counterclockwise (2D) or right-handed
  (3D).
- Transformations are applied by calling them, `T(x)`, and compose with `*`, so that
  `(T1 * T2)(x) == T1(T2(x))`.

## Plotting

With a Makie backend loaded, [`draw`](@ref) and [`draw!`](@ref) display any objects; with
Plots.jl, `plot` and `plot!` work directly. See [Plotting](plotting.md).
