# Migrating from PGA2D.jl

[`CliffordGeometry.PGA2D`](@ref) supersedes the
[PGA2D.jl](https://github.com/ATell-SoundTheory/PGA2D.jl) package. The old names still work
and print a deprecation warning (when Julia runs with `--depwarn=yes`, e.g. in tests);
replace

```julia
using PGA2D
```

with

```julia
using CliffordGeometry.PGA2D
```

## What changed

- Objects have types. `point`, `line` and `direction` returned plain multivectors; `Point`,
  `Line` and `Direction` return typed objects, so functions dispatch on their arguments and
  the type-encoding suffixes (`_pp`, `_ll`, `_lp`, …) are gone.
- Printing a `CliffordAlgebra(:PGA2D)` multivector is no longer affected by loading the
  package (PGA2D.jl changed `show` for all such multivectors).
- `normalize` is `LinearAlgebra.normalize`, extended to the new types.
- Lines are oriented consistently: `p ∨ q` runs from `p` to `q`, and `parallel(l, p)` keeps
  the orientation of `l`.
- `rotation(P, α)` rotates counterclockwise; the old `motor_pa(P, α)` rotated clockwise.

## Name mapping

| PGA2D.jl | CliffordGeometry.PGA2D |
|----------|------------------------|
| `point(x, y)`, `direction(x, y)`, `line(a, b, c)` | `Point(x, y)`, `Direction(x, y)`, `Line(a, b, c)` |
| `point_coordinates`, `direction_coordinates`, `line_coordinates` | `coordinates` (`coordinates(d; homogeneous = true)` for directions) |
| `is_point`, `is_direction`, `is_line`, `is_motor` | `x isa Point && !isideal(x)`, `isideal`, `x isa Line`, `x isa Motor` |
| `join_pp(P, Q)`, `meet_ll(l, m)` | `P ∨ Q`, `l ∧ m` |
| `l_ortho_lp(l, P)`, `l_para_lp(l, P)` | `perpendicular(l, P)`, `parallel(l, P)` |
| `p_proj_lp(l, P)` | `project(P, l)` |
| `d_ortho_l(l)` | `normal(l)` |
| `line_pd(d, P)` | `P ∨ d` |
| `dist_pp`, `dist_lp`, `dist_ll` | `distance` (for lines: zero unless parallel) |
| `dist_orient_lp(l, P)` | `signed_distance(l, P)` |
| `angle_ll`, `angle_dl`, `angle_dd` | `angle` (oriented, in `[0, π]`) |
| `angle_*_signed` | `signed_angle` |
| `l_bisect_ll`, `l_bisect_pp`, `p_bisect_pp` | `bisectors`, `bisector`, `midpoint` |
| `reflect_l(x, l)` | `reflect(x, l)` |
| `area_ppp`, `area_loop`, `length_loop` | `area`, `area`, `perimeter` |
| `motor_pa(P, α)`, `motor_ll(l1, l2)` | `rotation(P, α)` / `translation(dx, dy)`, `motor(l1 => l2)` |
| `move_pa`, `move_ll`, `move_m(x, M)` | `M(x)` |
| `incenter_ppp`, `circumcenter_ppp`, `orthocenter_ppp` | `incenter`, `circumcenter`, `orthocenter` |
| `incircle_ppp`, `circumcircle_ppp` | `incircle`, `circumcircle` |
| `try_*` | check with `isideal` or catch the `DomainError` |

## Legacy reference

```@autodocs
Modules = [CliffordGeometry.PGA2D.Legacy]
```
