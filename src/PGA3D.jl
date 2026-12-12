"""
    CliffordGeometry.PGA3D

Euclidean space geometry in the projective geometric algebra Cl(3,0,1)
(`CliffordAlgebra(:PGA3D)` with basis `e1, e2, e3, e0`, `e0² = 0`).

Objects:
- [`Point`](@ref CliffordGeometry.PGA3D.Point): a point `(x, y, z)` (a trivector), or with
  [`Direction`](@ref CliffordGeometry.PGA3D.Direction) an ideal point (a direction).
- [`Line`](@ref CliffordGeometry.PGA3D.Line): an oriented line (a bivector). `p ∨ q` runs from `p` to `q`; two planes meet in a
  line with direction `n₁ × n₂`.
- [`Plane`](@ref CliffordGeometry.PGA3D.Plane): the oriented plane `a x + b y + c z + d = 0` with normal `(a, b, c)` (a vector).
  The plane through three points has the normal given by the right-hand rule.
- [`Motor`](@ref CliffordGeometry.PGA3D.Motor): a proper rigid motion (rotation, translation or screw motion).

```julia
using CliffordGeometry.PGA3D
p, q, r = Point(1, 0, 0), Point(0, 1, 0), Point(0, 0, 1)
π₁ = Plane(p, q, r)                    # x + y + z = 1
l = Line(Point(0, 0, 0), Direction(1, 1, 1))
x = l ∧ π₁                             # Point(0.333, 0.333, 0.333)
M = rotation(Line(Point(0, 0, 0), Direction(0, 0, 1)), π / 2)
M(p)                                   # Point(0.0, 1.0, 0.0)
```
"""
module PGA3D

using CliffordAlgebras
using CliffordAlgebras: MultiVector
using ..CliffordGeometry
using ..CliffordGeometry: Transformation
using ..CliffordGeometry: _gradeblock, _evenblock, _relayout, _coef, _numtype, _tol, _normalize_by, _vec
using ..CliffordGeometry: _s, _tuple, _unpack, _quaternion
using ..CliffordGeometry: Primitive, PointPrim, LinePrim, PlanePrim, ArrowPrim
import ..CliffordGeometry: homogeneous_matrix, multivector, coordinates, weight, isideal, meet, distance, signed_distance,
    project, reflect, perpendicular, parallel, midpoint, bisector, bisectors, normal, direction, centroid,
    motor, interpolate, center, primitives, ∧, ∨
import LinearAlgebra: normalize

export draw, draw!
export Point, Direction, Line, Plane, Motor
export multivector, coordinates, weight, isideal, meet, distance, signed_distance
export project, reflect, perpendicular, parallel, midpoint, bisector, bisectors, normal, direction, centroid
export translation, rotation, screw, motor, interpolate, homogeneous_matrix, center, normalize, ∧, ∨

"The algebra Cl(3,0,1) used by this frontend."
const ALGEBRA = CliffordAlgebra(:PGA3D)
const CA = typeof(ALGEBRA)
const _e1, _e2, _e3, _e0 = ALGEBRA.e1, ALGEBRA.e2, ALGEBRA.e3, ALGEBRA.e0
const _E123, _E032, _E013, _E021 = _e1 * _e2 * _e3, _e0 * _e3 * _e2, _e0 * _e1 * _e3, _e0 * _e2 * _e1
const _E23, _E31, _E12 = _e2 * _e3, _e3 * _e1, _e1 * _e2
const _E01, _E02, _E03 = _e0 * _e1, _e0 * _e2, _e0 * _e3
const _I = _e1 * _e2 * _e3 * _e0
const _G1, _G2, _G3 = _gradeblock(CA, 1), _gradeblock(CA, 2), _gradeblock(CA, 3)
const _EV = _evenblock(CA)

const PlaneMV{T} = MultiVector{CA,T,_G1,4}
const LineMV{T} = MultiVector{CA,T,_G2,6}
const PointMV{T} = MultiVector{CA,T,_G3,4}
const MotorMV{T} = MultiVector{CA,T,_EV,8}

"""
    Point(x, y, z)
    Point(mv::MultiVector)

A point of Euclidean space, stored as the trivector `x e032 + y e013 + z e021 + w e123`.
Integer coordinates are converted to floating point; rationals stay exact. A point with zero
[`weight`](@ref CliffordGeometry.weight) is a direction, see [`Direction`](@ref CliffordGeometry.PGA3D.Direction).
"""
struct Point{T<:Real} <: GeometricObject
    mv::PointMV{T}
    Point{T}(mv::PointMV{T}) where {T<:Real} = new{T}(mv)
end
Point(mv::MultiVector{CA,T}) where {T} = Point{T}(_relayout(PointMV{T}, mv))
function Point(x::Real, y::Real, z::Real)
    T = _numtype(x, y, z)
    Point(T(x) * _E032 + T(y) * _E013 + T(z) * _E021 + one(T) * _E123)
end

"""
    Direction(x, y, z)

The ideal point (point at infinity) in direction `(x, y, z)`. Parallel lines and planes
meet in directions.
"""
function Direction(x::Real, y::Real, z::Real)
    T = _numtype(x, y, z)
    Point(T(x) * _E032 + T(y) * _E013 + T(z) * _E021)
end
Point(v::Union{AbstractVector,Tuple}) = Point(_unpack(v, Val(3))...)
Direction(v::Union{AbstractVector,Tuple}) = Direction(_unpack(v, Val(3))...)

"""
    Line(p::Point, q::Point)
    Line(mv::MultiVector)

The line through `p` and `q`, directed from `p` to `q` (same as `p ∨ q`). If `q` is a
[`Direction`](@ref CliffordGeometry.PGA3D.Direction), the line through `p` in that direction.
"""
struct Line{T<:Real} <: GeometricObject
    mv::LineMV{T}
    Line{T}(mv::LineMV{T}) where {T<:Real} = new{T}(mv)
end
Line(mv::MultiVector{CA,T}) where {T} = Line{T}(_relayout(LineMV{T}, mv))
Line(p::Point, q::Point) = p ∨ q

"""
    Plane(a, b, c, d)
    Plane(p::Point, q::Point, r::Point)
    Plane(l::Line, p::Point)
    Plane(mv::MultiVector)

The oriented plane `a x + b y + c z + d = 0` with normal `(a, b, c)`. The plane through three
points is oriented by the right-hand rule (counterclockwise points seen from the tip of the
normal); `Plane(l, p)` contains `l` and `p`, with normal `direction(l) × (p - l)`.
"""
struct Plane{T<:Real} <: GeometricObject
    mv::PlaneMV{T}
    Plane{T}(mv::PlaneMV{T}) where {T<:Real} = new{T}(mv)
end
Plane(mv::MultiVector{CA,T}) where {T} = Plane{T}(_relayout(PlaneMV{T}, mv))
function Plane(a::Real, b::Real, c::Real, d::Real)
    T = _numtype(a, b, c, d)
    Plane(T(a) * _e1 + T(b) * _e2 + T(c) * _e3 + T(d) * _e0)
end
Plane(p::Point, q::Point, r::Point) = p ∨ q ∨ r
Plane(l::Line, p::Point) = l ∨ p

"""
    Motor

A proper rigid motion of space, represented by a normalized even multivector `M` acting by
the sandwich product `M x M̃`. Create motors with [`rotation`](@ref CliffordGeometry.PGA3D.rotation),
[`translation`](@ref CliffordGeometry.PGA3D.translation), [`screw`](@ref CliffordGeometry.PGA3D.screw) and [`motor`](@ref CliffordGeometry.motor);
apply them by calling, `M(x)`; compose with `*`; invert with `inv`; take powers `M^t` and
[`interpolate`](@ref CliffordGeometry.interpolate). `Motor()` is the identity.
"""
struct Motor{T<:Real} <: Transformation
    mv::MotorMV{T}
    Motor{T}(mv::MotorMV{T}) where {T<:Real} = new{T}(mv)
end
Motor(mv::MultiVector{CA,T}) where {T} = Motor{T}(_relayout(MotorMV{T}, mv))
Motor(a::Real) = Motor(MultiVector(CA, a))
Motor() = Motor(1.0)
Base.one(::Type{Motor{T}}) where {T} = Motor(MultiVector(CA, one(T)))
Base.one(M::Motor) = one(typeof(M))

# ---------------------------------------------------------------------------------------
# Coordinates and predicates

weight(p::Point) = _coef(p.mv, _E123)

"""
    coordinates(p::Point; homogeneous = false)
    coordinates(pl::Plane)
    coordinates(l::Line)

`(x, y, z)` for a point (with `homogeneous = true`: `(x w, y w, z w, w)`, which also works
for directions); `(a, b, c, d)` for the plane `a x + b y + c z + d = 0`; and the Plücker
coordinates `(direction = (dx, dy, dz), moment = p × d)` of a line through `p`.
"""
function coordinates(p::Point; homogeneous::Bool = false)
    w = weight(p)
    x, y, z = _coef(p.mv, _E032), _coef(p.mv, _E013), _coef(p.mv, _E021)
    homogeneous && return (x, y, z, w)
    iszero(w) && throw(DomainError(p, "an ideal point (direction) has no Euclidean coordinates; use coordinates(p; homogeneous = true)"))
    (x / w, y / w, z / w)
end
coordinates(pl::Plane) = (_coef(pl.mv, _e1), _coef(pl.mv, _e2), _coef(pl.mv, _e3), _coef(pl.mv, _e0))
function coordinates(l::Line)
    d = _ldir(l)
    # the ideal part of the line through p with direction d is (p × d)·(e01, e02, e03)
    (direction = d, moment = (_coef(l.mv, _E01), _coef(l.mv, _E02), _coef(l.mv, _E03)))
end

_ldir(l::Line) = (_coef(l.mv, _E23), _coef(l.mv, _E31), _coef(l.mv, _E12))
_pdir(d::Point) = isideal(d) ? coordinates(d; homogeneous = true)[1:3] : throw(DomainError(d, "expected a direction"))
_norm3(v) = sqrt(v[1]^2 + v[2]^2 + v[3]^2)
_dot3(u, v) = u[1] * v[1] + u[2] * v[2] + u[3] * v[3]
_cross3(u, v) = (u[2] * v[3] - u[3] * v[2], u[3] * v[1] - u[1] * v[3], u[1] * v[2] - u[2] * v[1])

isideal(p::Point) = iszero(weight(p))
isideal(l::Line) = all(iszero, _ldir(l))
isideal(pl::Plane) = (c = coordinates(pl); iszero(c[1]) && iszero(c[2]) && iszero(c[3]))

function normalize(p::Point)
    w = weight(p)
    iszero(w) && return _normalize_by(p, _norm3(coordinates(p; homogeneous = true)))
    _normalize_by(p, w)
end
function normalize(l::Line)
    n = _norm3(_ldir(l))
    iszero(n) && return _normalize_by(l, _norm3(coordinates(l).moment))
    _normalize_by(l, n)
end
function normalize(pl::Plane)
    a, b, c, d = coordinates(pl)
    n = _norm3((a, b, c))
    _normalize_by(pl, iszero(n) ? abs(d) : n)
end

"""
    normalize(M::Motor)

Scales a motor to unit norm, `M M̃ = 1`. Since `M M̃ = s + p I` is a dual number in general,
this divides by its dual-number square root.
"""
function normalize(M::Motor)
    mm = M.mv * reverse(M.mv)
    s, p = scalar(mm), _coef(mm, _I)
    s <= 0 && throw(DomainError(M, "cannot be normalized"))
    r = sqrt(s)
    Motor(M.mv * ((1 - p / (2s) * _I) / r))
end

# ---------------------------------------------------------------------------------------
# Incidence

"""
    p ∨ q, join(p, q)       # line through two points (from p to q)
    l ∨ p, join(l, p)       # plane through a line and a point
    p ∨ q ∨ r               # plane through three points

The join is oriented: lines run from the first point to the second, and planes through
three points follow the right-hand rule.
"""
Base.join(p::Point, q::Point) = Line(-(p.mv ∨ q.mv))
Base.join(l::Line, p::Point) = Plane(l.mv ∨ p.mv)
Base.join(p::Point, l::Line) = Plane(p.mv ∨ l.mv)
∨(p::Point, q::Point) = join(p, q)
∨(l::Line, p::Point) = join(l, p)
∨(p::Point, l::Line) = join(p, l)

"""
    π₁ ∧ π₂, meet(π₁, π₂)       # line of two planes, direction n₁ × n₂
    l ∧ pl, meet(l, pl)           # point where a line crosses a plane
    π₁ ∧ π₂ ∧ π₃                # point of three planes

Parallel objects meet at infinity (in an ideal line or a direction).
"""
meet(a::Plane, b::Plane) = Line(a.mv ∧ b.mv)
meet(l::Line, pl::Plane) = Point(-(l.mv ∧ pl.mv))
meet(pl::Plane, l::Line) = meet(l, pl)
∧(a::Plane, b::Plane) = meet(a, b)
∧(l::Line, pl::Plane) = meet(l, pl)
∧(pl::Plane, l::Line) = meet(pl, l)

# ---------------------------------------------------------------------------------------
# Metric

_finite(p::Point) = isideal(p) ? throw(DomainError(p, "expected a finite point, got a direction")) : p
_some_point(l::Line) = project(Point(0, 0, 0), l)

distance(p::Point, q::Point) = _norm3(_ldir(normalize(_finite(p)) ∨ normalize(_finite(q))))

"""
    signed_distance(p::Point, pl::Plane)
    signed_distance(pl::Plane, p::Point)

Distance of `p` from the plane `pl`, positive on the side its normal points to.
"""
signed_distance(p::Point, pl::Plane) = scalar(pl.mv ∨ normalize(_finite(p)).mv) / _norm3(coordinates(pl)[1:3])
signed_distance(pl::Plane, p::Point) = signed_distance(p, pl)
distance(p::Point, pl::Plane) = abs(signed_distance(p, pl))
distance(pl::Plane, p::Point) = distance(p, pl)

function distance(p::Point, l::Line)
    pl = normalize(_finite(p)) ∨ normalize(l)
    _norm3(coordinates(pl)[1:3])
end
distance(l::Line, p::Point) = distance(p, l)

"""
    distance(l1::Line, l2::Line)

Shortest distance between two lines (also for skew and parallel lines).
"""
function distance(l1::Line, l2::Line)
    n1, n2 = normalize(l1), normalize(l2)
    s = _norm3(_cross3(_ldir(n1), _ldir(n2)))
    s <= _tol(typeof(s)) && return distance(_some_point(n1), n2)
    abs(scalar(n1.mv ∨ n2.mv)) / s
end

"""
    distance(a::Plane, b::Plane)
    distance(l::Line, pl::Plane)

Zero if the objects intersect; otherwise the distance between them (they are parallel, to
within `√eps`).
"""
function distance(a::Plane, b::Plane)
    na, nb = coordinates(normalize(a)), coordinates(normalize(b))
    _norm3(_cross3(na, nb)) > _tol(typeof(na[1])) && return zero(na[1])
    abs(na[4] - sign(_dot3(na, nb)) * nb[4])
end
function distance(l::Line, pl::Plane)
    d, n = _ldir(normalize(l)), coordinates(normalize(pl))
    abs(_dot3(d, n)) > _tol(typeof(d[1])) && return zero(d[1])
    distance(_some_point(l), pl)
end
distance(pl::Plane, l::Line) = distance(l, pl)

_angle3(u, v) = atan(_norm3(_cross3(u, v)), _dot3(u, v))

"""
    angle(a, b)

Angle in `[0, π]` between two oriented lines (their directions), two planes (their normals)
or two directions; angle in `[0, π/2]` between a line and a plane.
"""
Base.angle(a::Line, b::Line) = _angle3(_ldir(a), _ldir(b))
Base.angle(a::Plane, b::Plane) = _angle3(coordinates(a)[1:3], coordinates(b)[1:3])
Base.angle(a::Point, b::Point) = _angle3(_pdir(a), _pdir(b))
function Base.angle(l::Line, pl::Plane)
    θ = _angle3(_ldir(l), coordinates(pl)[1:3])
    abs(π / 2 - θ)
end
Base.angle(pl::Plane, l::Line) = angle(l, pl)

"""
    direction(l::Line)

The direction of a line, as a [`Direction`](@ref CliffordGeometry.PGA3D.Direction).
"""
direction(l::Line) = Direction(_ldir(l)...)

"""
    normal(pl::Plane)

The normal `(a, b, c)` of the plane `a x + b y + c z + d = 0`, as a [`Direction`](@ref CliffordGeometry.PGA3D.Direction).
"""
normal(pl::Plane) = ((a, b, c, _) = coordinates(pl); Direction(a, b, c))

# ---------------------------------------------------------------------------------------
# Constructions

"""
    project(p::Point, l::Line)
    project(p::Point, pl::Plane)
    project(l::Line, pl::Plane)

Orthogonal projection of a point onto a line or plane, or of a line onto a plane.
"""
project(p::Point, l::Line) = Point((l.mv ⋅ p.mv) * l.mv)
project(p::Point, pl::Plane) = Point((pl.mv ⋅ p.mv) * pl.mv)
project(l::Line, pl::Plane) = Line(-(pl.mv ⋅ l.mv) * pl.mv)

"""
    perpendicular(pl::Plane, p::Point)   # line through p along the normal of pl
    perpendicular(l::Line, p::Point)    # plane through p with normal direction(l)
"""
perpendicular(pl::Plane, p::Point) = Line(pl.mv ⋅ p.mv)
perpendicular(l::Line, p::Point) = Plane(-(l.mv ⋅ p.mv))

"""
    parallel(pl::Plane, p::Point)
    parallel(l::Line, p::Point)

The plane or line through `p` parallel to `pl` or `l`, with the same orientation.
"""
parallel(pl::Plane, p::Point) = Plane(-(pl.mv ⋅ p.mv) * p.mv)
parallel(l::Line, p::Point) = p ∨ direction(l)

"""
    reflect(x, pl::Plane)
    reflect(x, p::Point)

Reflects a point, line or plane in a plane, or in a point (point reflection). Reflection
commutes with joins: `reflect(p ∨ q, pl) == reflect(p, pl) ∨ reflect(q, pl)`.
"""
reflect(p::Point, pl::Plane) = (n = normalize(pl).mv; Point(n * p.mv * n))
reflect(l::Line, pl::Plane) = (n = normalize(pl).mv; Line(-(n * l.mv * n)))
reflect(σ::Plane, pl::Plane) = (n = normalize(pl).mv; Plane(n * σ.mv * n))
reflect(x::Point, c::Point) = (n = normalize(_finite(c)).mv; Point(n * x.mv * n))
reflect(x::Line, c::Point) = (n = normalize(_finite(c)).mv; Line(n * x.mv * n))
reflect(x::Plane, c::Point) = (n = normalize(_finite(c)).mv; Plane(n * x.mv * n))

midpoint(p::Point, q::Point) = Point(normalize(_finite(p)).mv + normalize(_finite(q)).mv)
centroid(p::Point, ps::Point...) = Point(sum(normalize(_finite(q)).mv for q in (p, ps...)))
centroid(ps::AbstractVector{<:Point}) = centroid(ps...)

"""
    bisector(p::Point, q::Point)

The plane of points equidistant from `p` and `q`, with normal pointing from `p` to `q`.
"""
bisector(p::Point, q::Point) = perpendicular(p ∨ q, midpoint(p, q))

"""
    bisectors(a::Plane, b::Plane)

The two bisecting planes of `a` and `b`.
"""
bisectors(a::Plane, b::Plane) = (an = normalize(a).mv; bn = normalize(b).mv; (Plane(an + bn), Plane(an - bn)))

# ---------------------------------------------------------------------------------------
# Motors

"""
    rotation(axis::Line, θ)

Rotation by `θ` radians about `axis`, counterclockwise when looking against the axis
direction (right-hand rule).
"""
function rotation(axis::Line, θ::Real)
    s, c = sincos(θ / 2)
    Motor(c - s * normalize(axis).mv)
end

"""
    translation(dx, dy, dz)

Translation by the vector `(dx, dy, dz)`.
"""
function translation(dx::Real, dy::Real, dz::Real)
    T = _numtype(dx, dy, dz)
    Motor(one(T) - (T(dx) / 2) * _E01 - (T(dy) / 2) * _E02 - (T(dz) / 2) * _E03)
end

"""
    screw(axis::Line, θ, d)

Screw motion: rotation by `θ` about `axis` combined with translation by `d` along it.
"""
function screw(axis::Line, θ::Real, d::Real)
    a = normalize(axis)
    dx, dy, dz = _ldir(a)
    rotation(a, θ) * translation(d * dx, d * dy, d * dz)
end

"""
    motor(a::Plane => b::Plane)
    motor(a::Line => b::Line)

The rigid motion that maps `a` onto `b` along the shortest path (for lines: the screw
motion along their common perpendicular).
"""
motor(p::Pair{<:Plane,<:Plane}) = normalize(Motor(1 + normalize(p.second).mv * normalize(p.first).mv))
motor(p::Pair{<:Line,<:Line}) = normalize(Motor(1 - normalize(p.second).mv * normalize(p.first).mv))

function homogeneous_matrix(M::Motor)
    t = coordinates(M(Point(0, 0, 0)))
    cols = map(e -> coordinates(M(Point(e...))) .- t, ((1, 0, 0), (0, 1, 0), (0, 0, 1)))
    H = [i == j ? 1.0 : 0.0 for i in 1:4, j in 1:4]
    for j in 1:3, i in 1:3
        H[i, j] = cols[j][i]
    end
    H[1:3, 4] .= t
    H
end

"""
    Motor(H::AbstractMatrix)

The motor of a 4×4 homogeneous matrix `[R t; 0 1]` of a rotation `R` followed by the
translation `t` (see [`homogeneous_matrix`](@ref CliffordGeometry.homogeneous_matrix)).
"""
function Motor(H::AbstractMatrix{<:Real})
    size(H) == (4, 4) || throw(DimensionMismatch("expected a 4×4 homogeneous matrix"))
    w, x, y, z = _quaternion(H[1:3, 1:3])
    v = sqrt(x^2 + y^2 + z^2)
    R = iszero(v) ? Motor() : rotation(Line(Point(0, 0, 0), Point(x, y, z)), 2 * atan(v, w))
    translation(H[1, 4], H[2, 4], H[3, 4]) * R
end

(M::Motor)(p::Point) = Point(M.mv ≀ p.mv)
(M::Motor)(l::Line) = Line(M.mv ≀ l.mv)
(M::Motor)(pl::Plane) = Plane(M.mv ≀ pl.mv)
Base.:*(M::Motor, N::Motor) = Motor(M.mv * N.mv)
Base.inv(M::Motor) = (n = normalize(M); Motor(reverse(n.mv)))

# A normalized motor is M = cos Φ + sin Φ L̂ with the dual angle Φ = φ + δ I (half the
# rotation angle and half the translation along the unit axis L̂). Returns (φ, δ, L̂), or
# `nothing` for a pure translation.
function _screw(M::Motor)
    m = normalize(M).mv
    if scalar(m) < 0
        m = -m
    end
    c = scalar(m)
    B = Line(m).mv
    sφ = _norm3((_coef(B, _E23), _coef(B, _E31), _coef(B, _E12)))
    sφ <= _tol(typeof(c)) && return nothing
    φ = atan(sφ, c)
    δ = -_coef(m, _I) / sφ
    # L̂ = (sin φ + δ cos φ I)⁻¹ B = (1 - δ cot φ I) B / sin φ
    L = (B - (δ * c / sφ) * (_I * B)) / sφ
    (φ, δ, L)
end

function Base.:^(M::Motor, t::Real)
    sc = _screw(M)
    if sc === nothing
        m = normalize(M).mv
        m = scalar(m) < 0 ? -m : m
        return Motor(1 + t * Line(m).mv)
    end
    φ, δ, L = sc
    s, c = sincos(t * φ)
    Motor((c - t * δ * s * _I) + (s + t * δ * c * _I) * L)
end

interpolate(M1::Motor, M2::Motor, t::Real) = M1 * (inv(M1) * M2)^t

"""
    angle(M::Motor)

Rotation angle of a motor in `[0, π]` about its (oriented) screw axis.
"""
function Base.angle(M::Motor)
    sc = _screw(M)
    sc === nothing ? 0.0 : 2 * sc[1]
end

# ---------------------------------------------------------------------------------------
# Display and plotting


function Base.show(io::IO, p::Point)
    if isideal(p)
        print(io, "Direction("); _tuple(io, coordinates(p; homogeneous = true)[1:3]); print(io, ")")
    else
        print(io, "Point("); _tuple(io, coordinates(p)); print(io, ")")
    end
end
Base.show(io::IO, pl::Plane) = (print(io, "Plane("); _tuple(io, coordinates(pl)); print(io, ")"))
function Base.show(io::IO, l::Line)
    if isideal(l)
        print(io, "Line(0 at infinity; moment "); _tuple(io, coordinates(l).moment); print(io, ")")
    else
        print(io, "Line("); show(io, _some_point(l)); print(io, ", "); show(io, direction(l)); print(io, ")")
    end
end
function Base.show(io::IO, M::Motor)
    iszero(M.mv) && return print(io, "Motor(0)")
    sc = _screw(M)
    if sc === nothing
        m = normalize(M).mv
        s = sign(scalar(m))
        print(io, "translation("); _tuple(io, (-2s * _coef(m, _E01), -2s * _coef(m, _E02), -2s * _coef(m, _E03))); print(io, ")")
        return
    end
    φ, δ, L = sc
    axis = Line(-L)
    if abs(δ) <= _tol(typeof(δ))
        print(io, "rotation("); show(io, axis); print(io, ", "); _s(io, 2φ); print(io, ")")
    else
        print(io, "screw("); show(io, axis); print(io, ", "); _s(io, 2φ); print(io, ", "); _s(io, 2δ); print(io, ")")
    end
end

function primitives(p::Point)
    isideal(p) && return Primitive[ArrowPrim(zeros(3), _vec(coordinates(p; homogeneous = true)[1:3]))]
    Primitive[PointPrim(_vec(coordinates(p)))]
end
function primitives(l::Line)
    isideal(l) && return Primitive[]
    n = normalize(l)
    Primitive[LinePrim(_vec(coordinates(_some_point(n))), _vec(_ldir(n)))]
end
function primitives(pl::Plane)
    isideal(pl) && return Primitive[]
    n = normalize(pl)
    a, b, c, d = coordinates(n)
    Primitive[PlanePrim(_vec((-a * d, -b * d, -c * d)), _vec((a, b, c)))]
end

end
