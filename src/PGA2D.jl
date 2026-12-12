"""
    CliffordGeometry.PGA2D

Euclidean plane geometry in the projective geometric algebra Cl(2,0,1)
(`CliffordAlgebra(:PGA2D)` with basis `e1, e2, e0`, `e0² = 0`).

Objects:
- [`Point`](@ref CliffordGeometry.PGA2D.Point): a point `(x, y)`, or with [`Direction`](@ref CliffordGeometry.PGA2D.Direction) an
  ideal point (a direction, i.e. a point at infinity). Stored as the bivector
  `x e20 + y e01 + w e12`.
- [`Line`](@ref CliffordGeometry.PGA2D.Line): the oriented line `a x + b y + c = 0`, stored as `a e1 + b e2 + c e0`. Its normal
  `(a, b)` points to the left of its direction `(b, -a)`.
- [`Motor`](@ref CliffordGeometry.PGA2D.Motor): a rotation or translation (a proper rigid motion).

```julia
using CliffordGeometry.PGA2D
p, q = Point(0, 0), Point(4, 2)
l = p ∨ q                         # line through p and q
m = Line(1, 0, -1)                # x = 1
x = l ∧ m                         # Point(1.0, 0.5)
M = rotation(Point(1, 1), π / 2)  # quarter turn about (1, 1)
M(p)                              # Point(2.0, 0.0)
```
"""
module PGA2D

using CliffordAlgebras
using CliffordAlgebras: MultiVector
using ..CliffordGeometry
using ..CliffordGeometry: Transformation
using ..CliffordGeometry: _gradeblock, _evenblock, _relayout, _coef, _numtype, _tol, _normalize_by
using ..CliffordGeometry: _s, _tuple, _unpack
using ..CliffordGeometry: Primitive, PointPrim, LinePrim, ArrowPrim
import ..CliffordGeometry: homogeneous_matrix, multivector, coordinates, weight, isideal, meet, distance, signed_distance,
    signed_angle, project, reflect, perpendicular, parallel, midpoint, bisector, bisectors, normal,
    direction, area, perimeter, centroid, incenter, circumcenter, orthocenter, incircle, circumcircle,
    motor, interpolate, center, radius, primitives, ∧, ∨
import LinearAlgebra: normalize

export draw, draw!
export Point, Direction, Line, Motor
export multivector, coordinates, weight, isideal, meet, distance, signed_distance, signed_angle
export project, reflect, perpendicular, parallel, midpoint, bisector, bisectors, normal, direction
export area, perimeter, centroid, incenter, circumcenter, orthocenter, incircle, circumcircle
export translation, rotation, motor, interpolate, homogeneous_matrix, center, normalize, ∧, ∨

"The algebra Cl(2,0,1) used by this frontend."
const ALGEBRA = CliffordAlgebra(:PGA2D)
const CA = typeof(ALGEBRA)
const _e1, _e2, _e0 = ALGEBRA.e1, ALGEBRA.e2, ALGEBRA.e0
const _E12, _E20, _E01 = _e1 * _e2, _e2 * _e0, _e0 * _e1
const _G1 = _gradeblock(CA, 1)
const _G2 = _gradeblock(CA, 2)
const _EV = _evenblock(CA)

const PointMV{T} = MultiVector{CA,T,_G2,3}
const LineMV{T} = MultiVector{CA,T,_G1,3}
const MotorMV{T} = MultiVector{CA,T,_EV,4}

"""
    Point(x, y)
    Point(mv::MultiVector)

A point of the Euclidean plane. Integer coordinates are converted to floating point; other
number types (e.g. `Rational`) are kept, so constructions with rational inputs stay exact.

`Point(mv)` wraps the grade-2 part of a `CliffordAlgebra(:PGA2D)` multivector. A point with
zero [`weight`](@ref CliffordGeometry.weight) is an ideal point, see [`Direction`](@ref CliffordGeometry.PGA2D.Direction).
"""
struct Point{T<:Real} <: GeometricObject
    mv::PointMV{T}
    Point{T}(mv::PointMV{T}) where {T<:Real} = new{T}(mv)
end
Point(mv::MultiVector{CA,T}) where {T} = Point{T}(_relayout(PointMV{T}, mv))
function Point(x::Real, y::Real)
    T = _numtype(x, y)
    Point(T(x) * _E20 + T(y) * _E01 + one(T) * _E12)
end

"""
    Direction(x, y)

The ideal point (point at infinity) in direction `(x, y)`. Directions are `Point`s with zero
weight: lines through a direction are parallel to it, and two parallel lines meet in one.
"""
function Direction(x::Real, y::Real)
    T = _numtype(x, y)
    Point(T(x) * _E20 + T(y) * _E01)
end
Point(v::Union{AbstractVector,Tuple}) = Point(_unpack(v, Val(2))...)
Direction(v::Union{AbstractVector,Tuple}) = Direction(_unpack(v, Val(2))...)

"""
    Line(a, b, c)
    Line(p::Point, q::Point)
    Line(mv::MultiVector)

The oriented line `a x + b y + c = 0` with normal `(a, b)` and direction `(b, -a)`.
`Line(p, q)` is the line through `p` and `q`, directed from `p` to `q` (same as `p ∨ q`).
"""
struct Line{T<:Real} <: GeometricObject
    mv::LineMV{T}
    Line{T}(mv::LineMV{T}) where {T<:Real} = new{T}(mv)
end
Line(mv::MultiVector{CA,T}) where {T} = Line{T}(_relayout(LineMV{T}, mv))
function Line(a::Real, b::Real, c::Real)
    T = _numtype(a, b, c)
    Line(T(a) * _e1 + T(b) * _e2 + T(c) * _e0)
end
Line(p::Point, q::Point) = p ∨ q

"""
    Motor

A proper rigid motion of the plane (rotation or translation), represented by a normalized
even multivector `M`; it acts on objects by the sandwich product `M x M̃`. Create motors
with [`rotation`](@ref CliffordGeometry.PGA2D.rotation), [`translation`](@ref CliffordGeometry.PGA2D.translation)
and [`motor`](@ref CliffordGeometry.motor); apply them by calling, `M(x)`; compose them
with `*`; invert with `inv`. `Motor()` is the identity.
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

weight(p::Point) = _coef(p.mv, _E12)

"""
    coordinates(p::Point; homogeneous = false)
    coordinates(l::Line)

`(x, y)` for a point; throws a `DomainError` for ideal points (directions). With
`homogeneous = true` returns `(x w, y w, w)`, which also works for directions (`w = 0`).
For a line `a x + b y + c = 0` returns `(a, b, c)`.
"""
function coordinates(p::Point; homogeneous::Bool = false)
    w, x, y = weight(p), _coef(p.mv, _E20), _coef(p.mv, _E01)
    homogeneous && return (x, y, w)
    iszero(w) && throw(DomainError(p, "an ideal point (direction) has no Euclidean coordinates; use coordinates(p; homogeneous = true)"))
    (x / w, y / w)
end
coordinates(l::Line) = (_coef(l.mv, _e1), _coef(l.mv, _e2), _coef(l.mv, _e0))

isideal(p::Point) = iszero(weight(p))
isideal(l::Line) = (c = coordinates(l); iszero(c[1]) && iszero(c[2]))

function normalize(p::Point)
    w = weight(p)
    if iszero(w)
        x, y, _ = coordinates(p; homogeneous = true)
        return _normalize_by(p, hypot(x, y))
    end
    _normalize_by(p, w)
end
function normalize(l::Line)
    a, b, c = coordinates(l)
    n = hypot(a, b)
    _normalize_by(l, iszero(n) ? abs(c) : n)
end
normalize(M::Motor) = _normalize_by(M, sqrt(abs2(scalar(M.mv)) + abs2(_coef(M.mv, _E12))))

# ---------------------------------------------------------------------------------------
# Incidence

"""
    p ∨ q
    join(p::Point, q::Point)

The line through `p` and `q`, directed from `p` to `q`. Joining a point with a
[`Direction`](@ref CliffordGeometry.PGA2D.Direction) gives the line through the point in that direction.
"""
Base.join(p::Point, q::Point) = Line(p.mv ∨ q.mv)
∨(p::Point, q::Point) = join(p, q)

"""
    l ∧ m
    meet(l::Line, m::Line)

The intersection point of two lines; an ideal point (direction) if they are parallel and
zero if they coincide.
"""
meet(l::Line, m::Line) = Point(l.mv ∧ m.mv)
∧(l::Line, m::Line) = meet(l, m)

# ---------------------------------------------------------------------------------------
# Metric

_finite(p::Point) = isideal(p) ? throw(DomainError(p, "expected a finite point, got a direction")) : p

distance(p::Point, q::Point) = norm(normalize(_finite(p)).mv ∨ normalize(_finite(q)).mv)

"""
    signed_distance(p::Point, l::Line)
    signed_distance(l::Line, p::Point)

Distance of `p` from `l`, positive on the side the normal of `l` points to (left of the
line's direction).
"""
signed_distance(p::Point, l::Line) = scalar(normalize(_finite(p)).mv ∨ l.mv) / norm(l.mv)
signed_distance(l::Line, p::Point) = signed_distance(p, l)
distance(p::Point, l::Line) = abs(signed_distance(p, l))
distance(l::Line, p::Point) = distance(p, l)

"""
    distance(l::Line, m::Line)

Distance between two lines: zero if they intersect, the offset between them if they are
parallel (to within `√eps`).
"""
function distance(l::Line, m::Line)
    a1, b1, c1 = coordinates(normalize(l))
    a2, b2, c2 = coordinates(normalize(m))
    abs(a1 * b2 - b1 * a2) > _tol(typeof(a1)) && return zero(a1)
    abs(c1 - sign(a1 * a2 + b1 * b2) * c2)
end

_dir(l::Line) = (c = coordinates(l); (c[2], -c[1]))
_dir(d::Point) = isideal(d) ? coordinates(d; homogeneous = true)[1:2] : throw(DomainError(d, "expected a direction"))

"""
    angle(l::Line, m::Line)
    angle(d1::Point, d2::Point)
    angle(p::Point, vertex::Point, q::Point)

Angle in `[0, π]` between the directions of two oriented lines or two directions, or the
angle at `vertex` in the triangle `p, vertex, q`.
"""
Base.angle(a::Union{Line,Point}, b::Union{Line,Point}) = abs(signed_angle(a, b))
function Base.angle(p::Point, v::Point, q::Point)
    (px, py), (vx, vy), (qx, qy) = coordinates(p), coordinates(v), coordinates(q)
    angle(Direction(px - vx, py - vy), Direction(qx - vx, qy - vy))
end

"""
    signed_angle(a, b)

Counterclockwise angle in `(-π, π]` from the direction of `a` to that of `b`, where each
argument is a `Line` or a direction.
"""
function signed_angle(a::Union{Line,Point}, b::Union{Line,Point})
    (x1, y1), (x2, y2) = _dir(a), _dir(b)
    atan(x1 * y2 - y1 * x2, x1 * x2 + y1 * y2)
end

"""
    normal(l::Line)

The normal direction `(a, b)` of the line `a x + b y + c = 0`, as a [`Direction`](@ref CliffordGeometry.PGA2D.Direction).
"""
normal(l::Line) = ((a, b, _) = coordinates(l); Direction(a, b))

"""
    direction(l::Line)

The direction `(b, -a)` of the line `a x + b y + c = 0`, as a [`Direction`](@ref CliffordGeometry.PGA2D.Direction).
"""
direction(l::Line) = Direction(_dir(l)...)

# ---------------------------------------------------------------------------------------
# Constructions

"""
    project(p::Point, l::Line)

The foot of the perpendicular from `p` onto `l`.
"""
project(p::Point, l::Line) = Point((l.mv ⋅ p.mv) * l.mv)

"""
    perpendicular(l::Line, p::Point)

The line through `p` perpendicular to `l`, directed along the normal of `l`.
"""
perpendicular(l::Line, p::Point) = Line(l.mv ⋅ p.mv)

"""
    parallel(l::Line, p::Point)

The line through `p` parallel to `l`, with the same orientation.
"""
parallel(l::Line, p::Point) = Line(-(l.mv ⋅ p.mv) * p.mv)

"""
    reflect(x, l::Line)
    reflect(x, p::Point)

Reflects a point or line in the line `l`, or in the point `p` (a half turn about `p`).
"""
reflect(p::Point, l::Line) = (n = normalize(l).mv; Point(n * p.mv * n))
reflect(m::Line, l::Line) = (n = normalize(l).mv; Line(n * m.mv * n))
reflect(x::Union{Point,Line}, p::Point) = rotation(p, π)(x)

midpoint(p::Point, q::Point) = Point(normalize(_finite(p)).mv + normalize(_finite(q)).mv)

"""
    bisector(p::Point, q::Point)

The perpendicular bisector of `p` and `q`, directed along the normal of `p ∨ q`.
"""
bisector(p::Point, q::Point) = perpendicular(p ∨ q, midpoint(p, q))

"""
    bisectors(l::Line, m::Line)

The two angle bisectors of `l` and `m`: first the one between the directions of `l` and
`m`, then the one between `l` and the reversed `m`.
"""
bisectors(l::Line, m::Line) = (ln = normalize(l).mv; mn = normalize(m).mv; (Line(ln + mn), Line(ln - mn)))

# ---------------------------------------------------------------------------------------
# Triangles and polygons

"""
    area(p1, p2, p3)
    area(points::AbstractVector{<:Point})

Signed area of a triangle or simple polygon; positive for counterclockwise vertices.
"""
area(p1::Point, p2::Point, p3::Point) =
    scalar(normalize(_finite(p1)).mv ∨ normalize(_finite(p2)).mv ∨ normalize(_finite(p3)).mv) / 2
function area(ps::AbstractVector{<:Point})
    length(ps) < 3 && return zero(float(eltype(first(ps))))
    sum(area(ps[1], ps[k], ps[k+1]) for k in 2:length(ps)-1)
end

"""
    perimeter(points::AbstractVector{<:Point})

Length of the closed polygon through `points`.
"""
perimeter(ps::AbstractVector{<:Point}) = sum(distance(ps[k], ps[mod1(k + 1, length(ps))]) for k in eachindex(ps))

centroid(p::Point, ps::Point...) = Point(sum(normalize(_finite(q)).mv for q in (p, ps...)))
centroid(ps::AbstractVector{<:Point}) = centroid(ps...)

function incenter(p1::Point, p2::Point, p3::Point)
    a, b, c = distance(p2, p3), distance(p3, p1), distance(p1, p2)
    Point(a * normalize(p1).mv + b * normalize(p2).mv + c * normalize(p3).mv)
end
circumcenter(p1::Point, p2::Point, p3::Point) = bisector(p1, p2) ∧ bisector(p2, p3)
orthocenter(p1::Point, p2::Point, p3::Point) = perpendicular(p2 ∨ p3, p1) ∧ perpendicular(p3 ∨ p1, p2)

"""
    incircle(p1, p2, p3) -> (center = ..., radius = ...)
    circumcircle(p1, p2, p3) -> (center = ..., radius = ...)

Inscribed and circumscribed circles of a triangle as named tuples. (Use
[`CGA2D`](@ref CliffordGeometry.CGA2D) for circles as geometric objects.)
"""
incircle(p1::Point, p2::Point, p3::Point) = (c = incenter(p1, p2, p3); (center = c, radius = distance(c, p1 ∨ p2)))
circumcircle(p1::Point, p2::Point, p3::Point) = (c = circumcenter(p1, p2, p3); (center = c, radius = distance(c, p1)))

# ---------------------------------------------------------------------------------------
# Motors

"""
    rotation(center::Point, α)
    rotation(α)

Counterclockwise rotation by `α` radians about `center` (default: the origin).
"""
function rotation(c::Point, α::Real)
    s, co = sincos(α / 2)
    Motor(co - s * normalize(_finite(c)).mv)
end
rotation(α::Real) = rotation(Point(0, 0), α)

"""
    translation(dx, dy)

Translation by the vector `(dx, dy)`.
"""
function translation(dx::Real, dy::Real)
    T = _numtype(dx, dy)
    Motor(one(T) + (T(dy) / 2) * _E20 - (T(dx) / 2) * _E01)
end

"""
    motor(l1::Line => l2::Line)

The rigid motion that maps `l1` onto `l2` (rotating about their intersection, or
translating if they are parallel). Undefined for antiparallel lines.
"""
motor(p::Pair{<:Line,<:Line}) = normalize(Motor(1 + normalize(p.second).mv * normalize(p.first).mv))

function homogeneous_matrix(M::Motor)
    t = coordinates(M(Point(0, 0)))
    a = coordinates(M(Point(1, 0)))
    c, s = a[1] - t[1], a[2] - t[2]
    [c -s t[1]; s c t[2]; 0 0 1]
end

"""
    Motor(H::AbstractMatrix)

The motor of a 3×3 homogeneous matrix `[R t; 0 1]` of a rotation `R` followed by the
translation `t` (see [`homogeneous_matrix`](@ref CliffordGeometry.homogeneous_matrix)).
"""
function Motor(H::AbstractMatrix{<:Real})
    size(H) == (3, 3) || throw(DimensionMismatch("expected a 3×3 homogeneous matrix"))
    translation(H[1, 3], H[2, 3]) * rotation(atan(H[2, 1] - H[1, 2], H[1, 1] + H[2, 2]))
end

(M::Motor)(p::Point) = Point(M.mv ≀ p.mv)
(M::Motor)(l::Line) = Line(M.mv ≀ l.mv)
Base.:*(M::Motor, N::Motor) = Motor(M.mv * N.mv)
Base.inv(M::Motor) = Motor(reverse(M.mv) / scalar(M.mv * reverse(M.mv)))

# Splits a normalized motor (with nonnegative scalar part) into (half-angle θ, unit bivector B)
# with M = cos θ + sin θ B, or θ = 0 and B = M - 1 for a translation.
function _polar(M::Motor)
    m = normalize(M).mv
    s = scalar(m)
    if s < 0
        m, s = -m, -s
    end
    w = _coef(m, _E12)
    B = m - s
    abs(w) <= _tol(typeof(s)) * abs(s) && return (zero(s), B, true)
    θ = atan(abs(w), s)
    (θ, B / sin(θ), false)
end

"""
    M^t

Fractional power of a motor: the same motion scaled by `t` (e.g. `M^0.5` rotates by half
the angle about the same center).
"""
function Base.:^(M::Motor, t::Real)
    θ, B, istranslation = _polar(M)
    istranslation && return Motor(1 + t * B)
    s, c = sincos(t * θ)
    Motor(c + s * B)
end

interpolate(M1::Motor, M2::Motor, t::Real) = M1 * (inv(M1) * M2)^t

"""
    center(M::Motor)

The fixed point of a rotation (a [`Direction`](@ref CliffordGeometry.PGA2D.Direction) for a translation).
"""
center(M::Motor) = Point(-grade(M.mv, 2))

"""
    angle(M::Motor)

The counterclockwise rotation angle of a motor in `(-π, π]` (zero for translations).
"""
function Base.angle(M::Motor)
    m = normalize(M).mv
    rem2pi(2 * atan(-_coef(m, _E12), scalar(m)), RoundNearest)
end

# ---------------------------------------------------------------------------------------
# Display and plotting


function Base.show(io::IO, p::Point)
    if isideal(p)
        print(io, "Direction("); _tuple(io, coordinates(p; homogeneous = true)[1:2]); print(io, ")")
    else
        print(io, "Point("); _tuple(io, coordinates(p)); print(io, ")")
    end
end

function Base.show(io::IO, l::Line)
    print(io, "Line("); _tuple(io, coordinates(l)); print(io, ")")
end

function Base.show(io::IO, M::Motor)
    if iszero(M.mv)
        return print(io, "Motor(0)")
    end
    θ, B, istranslation = _polar(M)
    if istranslation
        m = normalize(M).mv
        s = sign(scalar(m))
        print(io, "translation("); _tuple(io, (-2s * _coef(m, _E01), 2s * _coef(m, _E20))); print(io, ")")
    else
        print(io, "rotation("); show(io, center(M)); print(io, ", "); _s(io, angle(M)); print(io, ")")
    end
end

function primitives(p::Point)
    isideal(p) && return Primitive[ArrowPrim([0.0, 0.0], CliffordGeometry._vec(coordinates(p; homogeneous = true)[1:2]))]
    Primitive[PointPrim(CliffordGeometry._vec(coordinates(p)))]
end
function primitives(l::Line)
    isideal(l) && return Primitive[]
    a, b, c = Float64.(coordinates(l))
    n2 = a^2 + b^2
    Primitive[LinePrim([-a * c / n2, -b * c / n2], [b, -a] ./ sqrt(n2))]
end

include("PGA2D_legacy.jl")

end
