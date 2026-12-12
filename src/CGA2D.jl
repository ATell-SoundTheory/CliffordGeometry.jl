"""
    CliffordGeometry.CGA2D

Circles, lines and conformal maps of the plane in the conformal geometric algebra Cl(3,1)
(`CliffordAlgebra(:CGA2D)` with basis `e1, e2, e₊, e₋`; `e∞ = e₋ + e₊`, `e₀ = (e₋ - e₊)/2`).

Objects (all in the *inner* or dual representation, so that intersection is `∧`):
- [`Point`](@ref CliffordGeometry.CGA2D.Point): the null vector `x + ½x² e∞ + e₀`; [`Infinity`](@ref CliffordGeometry.CGA2D.Infinity) is the point `e∞`.
- [`Circle`](@ref CliffordGeometry.CGA2D.Circle): a generalized circle, i.e. a circle `c + ½(c² - r²) e∞ + e₀` or a line
  `n - d e∞` (a circle through infinity, constructed with [`Line`](@ref CliffordGeometry.CGA2D.Line)). Circles with negative
  squared radius are imaginary.
- [`PointPair`](@ref CliffordGeometry.CGA2D.PointPair): a pair of points, e.g. the intersection of two circles. It can be real, a flat
  pair (a point and infinity, where two lines meet), or imaginary (circles that miss).
- [`Versor`](@ref CliffordGeometry.CGA2D.Versor): a conformal map: translations, rotations, dilations, inversions and their
  compositions (Möbius transformations).

Conformal objects are unoriented: `x ≈ -x`.

```julia
using CliffordGeometry.CGA2D
c = Circle(Point(0, 0), 1)
l = Line(1, 0, -0.5)                  # x = 0.5
points(c ∧ l)                         # (Point(0.5, -0.866), Point(0.5, 0.866))
Circle(Point(1, 0), Point(0, 1), Point(-1, 0)) ≈ c
inversion(c)(Point(2, 0))             # Point(0.5, 0.0)
inversion(c)(Line(1, 0, -2))          # Circle(Point(0.25, 0.0), 0.25)
```
"""
module CGA2D

using CliffordAlgebras
using CliffordAlgebras: MultiVector
using ..CliffordGeometry
using ..CliffordGeometry: Transformation
using ..CliffordGeometry: _gradeblock, _evenblock, _oddblock, _relayout, _coef, _numtype, _tol, _normalize_by, _vec
using ..CliffordGeometry: _s, _tuple, _unpack, Primitive, PointPrim, LinePrim, CirclePrim
import ..CliffordGeometry: multivector, coordinates, weight, isideal, isflat, isimaginary, meet, distance,
    signed_distance, project, reflect, center, radius, normal, points, power, circumcircle,
    inversion, reflection, primitives, _unoriented, ∧, ∨
import LinearAlgebra: normalize

export draw, draw!
export Point, Infinity, Circle, Line, PointPair, Versor
export multivector, coordinates, weight, isideal, isflat, isimaginary, meet, distance, signed_distance
export project, reflect, center, radius, normal, points, power, circumcircle
export translation, rotation, dilation, inversion, reflection, normalize, ∧, ∨

"The algebra Cl(3,1) used by this frontend."
const ALGEBRA = CliffordAlgebra(:CGA2D)
const CA = typeof(ALGEBRA)
const _e1, _e2, _ep, _em = ALGEBRA.e1, ALGEBRA.e2, ALGEBRA.e₊, ALGEBRA.e₋
const _EUCLID = (_e1, _e2)
const _ei = _em + _ep
const _eo = (_em - _ep) / 2
const _E12 = _e1 * _e2
const _E = _ei ∧ _eo
const _I = pseudoscalar(ALGEBRA)
const _G1, _G2 = _gradeblock(CA, 1), _gradeblock(CA, 2)
const _EV, _OD = _evenblock(CA), _oddblock(CA)
const _NV = length(_EV)

const VecMV{T} = MultiVector{CA,T,_G1,4}
const BivMV{T} = MultiVector{CA,T,_G2,6}

"""
    Point(x, y)
    Point(mv::MultiVector)

A point of the plane, embedded as the null vector `x e1 + y e2 + ½(x² + y²) e∞ + e₀`.
"""
struct Point{T<:Real} <: GeometricObject
    mv::VecMV{T}
    Point{T}(mv::VecMV{T}) where {T<:Real} = new{T}(mv)
end
Point(mv::MultiVector{CA,T}) where {T} = Point{T}(_relayout(VecMV{T}, mv))
function Point(x::Real, y::Real)
    T = _numtype(x, y)
    x, y = T(x), T(y)
    Point(x * _e1 + y * _e2 + ((x^2 + y^2) / 2) * _ei + _eo)
end
Point(v::Union{AbstractVector,Tuple}) = Point(_unpack(v, Val(2))...)

"""
    Circle(center::Point, r)
    Circle(p::Point, q::Point, r::Point)
    Circle(mv::MultiVector)

The circle with the given center and radius, or the circle through three points (a line if
they are collinear). An imaginary radius `r = ρ * im` gives the imaginary circle with
squared radius `-ρ²`. Lines are circles through infinity, see [`Line`](@ref CliffordGeometry.CGA2D.Line).
"""
struct Circle{T<:Real} <: GeometricObject
    mv::VecMV{T}
    Circle{T}(mv::VecMV{T}) where {T<:Real} = new{T}(mv)
end
Circle(mv::MultiVector{CA,T}) where {T} = Circle{T}(_relayout(VecMV{T}, mv))
function Circle(c::Point, r::Real)
    m = normalize(_finite(c)).mv
    Circle(m - (r^2 / 2) * _ei)
end
function Circle(c::Point, r::Complex)
    iszero(real(r)) || throw(DomainError(r, "the radius must be real or imaginary"))
    m = normalize(_finite(c)).mv
    Circle(m + (imag(r)^2 / 2) * _ei)
end
Circle(p::Point, q::Point, r::Point) = p ∨ q ∨ r

"""
    Line(a, b, c)
    Line(p::Point, q::Point)

The line `a x + b y + c = 0` (normal `(a, b)`), or the line through two points, as a
[`Circle`](@ref CliffordGeometry.CGA2D.Circle) through infinity.
"""
function Line(a::Real, b::Real, c::Real)
    T = _numtype(a, b, c)
    Circle(T(a) * _e1 + T(b) * _e2 - T(c) * _ei)
end
Line(p::Point, q::Point) = p ∨ q ∨ Infinity()

"""
    PointPair(p::Point, q::Point)
    PointPair(mv::MultiVector)

The pair of points `p` and `q` (same as `p ∨ q`). Point pairs also arise as intersections
`c1 ∧ c2` of circles; use [`points`](@ref CliffordGeometry.points) to extract them.
"""
struct PointPair{T<:Real} <: GeometricObject
    mv::BivMV{T}
    PointPair{T}(mv::BivMV{T}) where {T<:Real} = new{T}(mv)
end
PointPair(mv::MultiVector{CA,T}) where {T} = PointPair{T}(_relayout(BivMV{T}, mv))


_unoriented(::Union{Point,Circle,PointPair}) = true

include("conformal_common.jl")

# ---------------------------------------------------------------------------------------
# Predicates and coordinates

"""
    weight(x)

`-x ⋅ e∞`: one for normalized points; for circles the weight of the center (zero for
lines).
"""
weight(c::Circle) = -_dot(c.mv, _ei)

isflat(c::Circle) = _isflat_vector(c.mv)
isimaginary(c::Circle) = _dot(c.mv, c.mv) < 0


"""
    coordinates(l::Circle)

`(a, b, c)` for a line `a x + b y + c = 0`; throws a `DomainError` for round circles (use
[`center`](@ref CliffordGeometry.center) and [`radius`](@ref CliffordGeometry.radius)).
"""
function coordinates(l::Circle)
    isflat(l) || throw(DomainError(l, "a round circle has no line coordinates; use center and radius"))
    (_coef(l.mv, _e1), _coef(l.mv, _e2), _dot(l.mv, _eo))
end

function normalize(c::Circle)
    w = weight(c)
    _normalize_by(c, iszero(w) ? hypot(_coef(c.mv, _e1), _coef(c.mv, _e2)) : w)
end

# ---------------------------------------------------------------------------------------
# Incidence

"""
    p ∨ q              # point pair
    p ∨ q ∨ r          # circle through three points (a line if they are collinear)
    join(p, q), join(pp, r)
"""
Base.join(pp::PointPair, r::Point) = Circle(_inner(_outer(pp.mv) ∧ r.mv))
Base.join(p::Point, pp::PointPair) = join(pp, p)
∨(pp::PointPair, r::Point) = join(pp, r)
∨(p::Point, pp::PointPair) = join(p, pp)

"""
    c1 ∧ c2
    meet(c1::Circle, c2::Circle)

The intersection of two circles or lines, as a [`PointPair`](@ref CliffordGeometry.CGA2D.PointPair).
"""
meet(a::Circle, b::Circle) = PointPair(a.mv ∧ b.mv)
∧(a::Circle, b::Circle) = meet(a, b)

# ---------------------------------------------------------------------------------------
# Metric

"""
    center(c::Circle)

Center of a round circle (also of an imaginary one).
"""
function center(c::Circle)
    isflat(c) && throw(DomainError(c, "a line has no center"))
    w = weight(c)
    Point(_coef(c.mv, _e1) / w, _coef(c.mv, _e2) / w)
end

_radius2(c::Circle) = _dot(c.mv, c.mv) / weight(c)^2

"""
    radius(c::Circle)
    radius(pp::PointPair)

Radius of a circle or half the distance between the points of a pair. Throws a
`DomainError` for lines and imaginary objects.
"""
function radius(c::Circle)
    isflat(c) && throw(DomainError(c, "a line has no radius"))
    r2 = _radius2(c)
    r2 < 0 && throw(DomainError(c, "an imaginary circle has an imaginary radius $(sqrt(-r2))im"))
    sqrt(r2)
end

"""
    signed_distance(p::Point, l::Circle)

Signed distance from a line (positive on the side of its normal), or for a round circle the
distance from the circle, positive outside.
"""
function signed_distance(p::Point, c::Circle)
    if isflat(c)
        a, b, _ = coordinates(c)
        return _dot(normalize(_finite(p)).mv, c.mv) / hypot(a, b)
    end
    distance(p, center(c)) - radius(c)
end
signed_distance(c::Circle, p::Point) = signed_distance(p, c)
distance(p::Point, c::Circle) = abs(signed_distance(p, c))
distance(c::Circle, p::Point) = distance(p, c)

"""
    power(p::Point, c::Circle)

`d² - r²`, where `d` is the distance from `p` to the center of `c`: negative inside the
circle, zero on it, and the squared tangent length outside.
"""
function power(p::Point, c::Circle)
    isflat(c) && throw(DomainError(c, "the power of a point is defined for round circles"))
    -2 * _dot(normalize(_finite(p)).mv, normalize(c).mv)
end

"""
    angle(c1::Circle, c2::Circle)

Intersection angle of two circles or lines in `[0, π]` (the angle between their normals at
an intersection point). Zero for tangent circles; `π/2` for orthogonal ones.
"""
function Base.angle(a::Circle, b::Circle)
    na, nb = _dot(a.mv, a.mv), _dot(b.mv, b.mv)
    (na <= 0 || nb <= 0) && throw(DomainError((a, b), "angles are defined between real circles"))
    acos(clamp(_dot(a.mv, b.mv) / sqrt(na * nb), -1, 1))
end

"""
    normal(l::Circle)

The normal `(a, b)` of a line `a x + b y + c = 0`.
"""
normal(l::Circle) = ((a, b, _) = coordinates(l); (a, b))

"""
    project(p::Point, c::Circle)

The point of the circle or line `c` closest to `p`.
"""
function project(p::Point, c::Circle)
    x, y = coordinates(p)
    if isflat(c)
        a, b, _ = coordinates(c)
        s = signed_distance(p, c) / hypot(a, b)
        return Point(x - s * a, y - s * b)
    end
    cx, cy = coordinates(center(c))
    r = radius(c)
    d = hypot(x - cx, y - cy)
    iszero(d) && throw(DomainError(p, "the center has no unique closest point on the circle"))
    Point(cx + r * (x - cx) / d, cy + r * (y - cy) / d)
end

circumcircle(p::Point, q::Point, r::Point) = Circle(p, q, r)

# ---------------------------------------------------------------------------------------
# Versors

(V::Versor)(p::Point) = Point(V.mv ≀ p.mv)
(V::Versor)(c::Circle) = Circle(V.mv ≀ c.mv)
(V::Versor)(pp::PointPair) = PointPair(V.mv ≀ pp.mv)

"""
    rotation(center::Point, α)
    rotation(α)

Counterclockwise rotation by `α` about `center` (default: the origin).
"""
function rotation(c::Point, α::Real)
    s, co = sincos(α / 2)
    t = _translator(c)
    t * Versor{:even}(co - s * _E12) * inv(t)
end
rotation(α::Real) = rotation(Point(0, 0), α)

"""
    inversion(c::Circle)

Inversion in the circle `c` (reflection if `c` is a line).
"""
inversion(c::Circle) = normalize(Versor{:odd}(c.mv))

"""
    reflection(l::Circle)

Reflection in the line `l` (inversion if `l` is a round circle).
"""
reflection(l::Circle) = inversion(l)

"""
    reflect(x, c::Circle)

Inverts a point, circle or point pair in the circle `c`, or reflects it in the line `c`.
"""
reflect(x::Union{Point,Circle,PointPair}, c::Circle) = inversion(c)(x)

# ---------------------------------------------------------------------------------------
# Display and plotting

function Base.show(io::IO, c::Circle)
    if isflat(c)
        print(io, "Line("); _tuple(io, coordinates(c)); print(io, ")")
    else
        r2 = _radius2(c)
        print(io, "Circle("); show(io, center(c)); print(io, ", ")
        r2 < 0 ? (_s(io, sqrt(-r2)); print(io, "im")) : _s(io, sqrt(r2))
        print(io, ")")
    end
end

function primitives(c::Circle)
    if isflat(c)
        a, b, d = Float64.(coordinates(c))
        n2 = a^2 + b^2
        return Primitive[LinePrim([-a * d / n2, -b * d / n2], [b, -a] ./ sqrt(n2))]
    end
    isimaginary(c) && return Primitive[]
    Primitive[CirclePrim(_vec(coordinates(center(c))), Float64(radius(c)), Float64[])]
end

end
