"""
    CliffordGeometry.CGA3D

Spheres, planes, circles, lines and conformal maps of space in the conformal geometric
algebra Cl(4,1) (`CliffordAlgebra(:CGA3D)` with basis `e1, e2, e3, e₊, e₋`;
`e∞ = e₋ + e₊`, `e₀ = (e₋ - e₊)/2`).

Objects (all in the *inner* or dual representation, so that intersection is `∧`):
- [`Point`](@ref CliffordGeometry.CGA3D.Point): the null vector `x + ½x² e∞ + e₀`; [`Infinity`](@ref CliffordGeometry.CGA3D.Infinity) is `e∞`.
- [`Sphere`](@ref CliffordGeometry.CGA3D.Sphere): a sphere, or a plane (a sphere through infinity, see [`Plane`](@ref CliffordGeometry.CGA3D.Plane)).
- [`Circle`](@ref CliffordGeometry.CGA3D.Circle): a circle, e.g. the intersection of two spheres, or a line (see [`Line`](@ref CliffordGeometry.CGA3D.Line)).
- [`PointPair`](@ref CliffordGeometry.CGA3D.PointPair): a pair of points, e.g. where a circle crosses a sphere.
- [`Versor`](@ref CliffordGeometry.CGA3D.Versor): a conformal map (translations, rotations, dilations, inversions, …).

Round objects with negative squared radius are imaginary. Conformal objects are
unoriented: `x ≈ -x`.

```julia
using CliffordGeometry.CGA3D
s1 = Sphere(Point(0, 0, 0), 1)
s2 = Sphere(Point(1, 0, 0), 1)
c = s1 ∧ s2                           # Circle(Point(0.5, 0.0, 0.0), (1.0, 0.0, 0.0), 0.866)
points(c ∧ Plane(0, 1, 0, 0))         # two points with y = 0
inversion(s1)(Plane(0, 0, 1, -2))     # a sphere through the origin
```
"""
module CGA3D

using CliffordAlgebras
using CliffordAlgebras: MultiVector
using ..CliffordGeometry
using ..CliffordGeometry: Transformation
using ..CliffordGeometry: _gradeblock, _evenblock, _oddblock, _relayout, _coef, _numtype, _tol, _normalize_by, _vec
using ..CliffordGeometry: _s, _tuple, _unpack, Primitive, PointPrim, LinePrim, CirclePrim, PlanePrim, SpherePrim
import ..CliffordGeometry: multivector, coordinates, weight, isideal, isflat, isimaginary, meet, distance,
    signed_distance, project, reflect, center, radius, normal, direction, points, carrier, power,
    circumcircle, inversion, reflection, primitives, _unoriented, ∧, ∨
import LinearAlgebra: normalize

export draw, draw!
export Point, Infinity, Sphere, Plane, Circle, Line, PointPair, Versor
export multivector, coordinates, weight, isideal, isflat, isimaginary, meet, distance, signed_distance
export project, reflect, center, radius, normal, direction, points, carrier, power, circumcircle
export translation, rotation, dilation, inversion, reflection, normalize, ∧, ∨

"The algebra Cl(4,1) used by this frontend."
const ALGEBRA = CliffordAlgebra(:CGA3D)
const CA = typeof(ALGEBRA)
const _e1, _e2, _e3, _ep, _em = ALGEBRA.e1, ALGEBRA.e2, ALGEBRA.e3, ALGEBRA.e₊, ALGEBRA.e₋
const _EUCLID = (_e1, _e2, _e3)
const _ei = _em + _ep
const _eo = (_em - _ep) / 2
const _E123 = _e1 * _e2 * _e3
const _E = _ei ∧ _eo
const _I = pseudoscalar(ALGEBRA)
const _G1, _G2, _G3 = _gradeblock(CA, 1), _gradeblock(CA, 2), _gradeblock(CA, 3)
const _EV, _OD = _evenblock(CA), _oddblock(CA)
const _NV = length(_EV)

const VecMV{T} = MultiVector{CA,T,_G1,5}
const BivMV{T} = MultiVector{CA,T,_G2,10}
const TriMV{T} = MultiVector{CA,T,_G3,10}

"""
    Point(x, y, z)
    Point(mv::MultiVector)

A point of space, embedded as the null vector `x e1 + y e2 + z e3 + ½(x² + y² + z²) e∞ + e₀`.
"""
struct Point{T<:Real} <: GeometricObject
    mv::VecMV{T}
    Point{T}(mv::VecMV{T}) where {T<:Real} = new{T}(mv)
end
Point(mv::MultiVector{CA,T}) where {T} = Point{T}(_relayout(VecMV{T}, mv))
function Point(x::Real, y::Real, z::Real)
    T = _numtype(x, y, z)
    Point(_up((T(x), T(y), T(z))))
end
Point(v::Union{AbstractVector,Tuple}) = Point(_unpack(v, Val(3))...)

"""
    Sphere(center::Point, r)
    Sphere(p, q, r, s)
    Sphere(mv::MultiVector)

The sphere with the given center and radius (imaginary for `r = ρ * im`), or the sphere
through four points (a plane if they are coplanar). Planes are spheres through infinity,
see [`Plane`](@ref CliffordGeometry.CGA3D.Plane).
"""
struct Sphere{T<:Real} <: GeometricObject
    mv::VecMV{T}
    Sphere{T}(mv::VecMV{T}) where {T<:Real} = new{T}(mv)
end
Sphere(mv::MultiVector{CA,T}) where {T} = Sphere{T}(_relayout(VecMV{T}, mv))
Sphere(c::Point, r::Real) = Sphere(normalize(_finite(c)).mv - (r^2 / 2) * _ei)
function Sphere(c::Point, r::Complex)
    iszero(real(r)) || throw(DomainError(r, "the radius must be real or imaginary"))
    Sphere(normalize(_finite(c)).mv + (imag(r)^2 / 2) * _ei)
end
Sphere(p::Point, q::Point, r::Point, s::Point) = p ∨ q ∨ r ∨ s

"""
    Plane(a, b, c, d)
    Plane(p::Point, q::Point, r::Point)

The plane `a x + b y + c z + d = 0`, or the plane through three points, as a
[`Sphere`](@ref CliffordGeometry.CGA3D.Sphere) through infinity.
"""
function Plane(a::Real, b::Real, c::Real, d::Real)
    T = _numtype(a, b, c, d)
    Sphere(T(a) * _e1 + T(b) * _e2 + T(c) * _e3 - T(d) * _ei)
end
Plane(p::Point, q::Point, r::Point) = p ∨ q ∨ r ∨ Infinity()

"""
    Circle(p::Point, q::Point, r::Point)
    Circle(center::Point, normal, r)
    Circle(mv::MultiVector)

The circle through three points (a line if they are collinear), or the circle with the
given center, normal vector `(nx, ny, nz)` and radius. Lines are circles through infinity,
see [`Line`](@ref CliffordGeometry.CGA3D.Line).
"""
struct Circle{T<:Real} <: GeometricObject
    mv::BivMV{T}
    Circle{T}(mv::BivMV{T}) where {T<:Real} = new{T}(mv)
end
Circle(mv::MultiVector{CA,T}) where {T} = Circle{T}(_relayout(BivMV{T}, mv))
Circle(p::Point, q::Point, r::Point) = p ∨ q ∨ r
function Circle(c::Point, n::NTuple{3,Real}, r::Union{Real,Complex})
    x, y, z = coordinates(c)
    Sphere(c, r) ∧ Plane(n..., -(n[1] * x + n[2] * y + n[3] * z))
end

"""
    Line(p::Point, q::Point)

The line through `p` and `q`, as a [`Circle`](@ref CliffordGeometry.CGA3D.Circle) through infinity. Its
[`direction`](@ref CliffordGeometry.direction) is `q - p`.
"""
Line(p::Point, q::Point) = p ∨ q ∨ Infinity()

"""
    PointPair(p::Point, q::Point)
    PointPair(mv::MultiVector)

The pair of points `p` and `q` (same as `p ∨ q`). Point pairs also arise as intersections
`c ∧ s` of circles and spheres; use [`points`](@ref CliffordGeometry.points) to extract them.
"""
struct PointPair{T<:Real} <: GeometricObject
    mv::TriMV{T}
    PointPair{T}(mv::TriMV{T}) where {T<:Real} = new{T}(mv)
end
PointPair(mv::MultiVector{CA,T}) where {T} = PointPair{T}(_relayout(TriMV{T}, mv))

_unoriented(::Union{Point,Sphere,Circle,PointPair}) = true

include("conformal_common.jl")

# ---------------------------------------------------------------------------------------
# Spheres and planes

weight(s::Sphere) = -_dot(s.mv, _ei)
isflat(s::Sphere) = _isflat_vector(s.mv)
isimaginary(s::Sphere) = _dot(s.mv, s.mv) < 0

function normalize(s::Sphere)
    w = weight(s)
    iszero(w) && return _normalize_by(s, sqrt(sum(abs2, coordinates(s)[1:3])))
    _normalize_by(s, w)
end

"""
    coordinates(pl::Sphere)

`(a, b, c, d)` for a plane `a x + b y + c z + d = 0`; throws a `DomainError` for round
spheres (use [`center`](@ref CliffordGeometry.center) and [`radius`](@ref CliffordGeometry.radius)).
"""
function coordinates(s::Sphere)
    isflat(s) || throw(DomainError(s, "a round sphere has no plane coordinates; use center and radius"))
    (_coef(s.mv, _e1), _coef(s.mv, _e2), _coef(s.mv, _e3), _dot(s.mv, _eo))
end

function center(s::Sphere)
    isflat(s) && throw(DomainError(s, "a plane has no center"))
    Point(_centercoords(s.mv)...)
end
_radius2(s::Sphere) = _dot(s.mv, s.mv) / weight(s)^2
function radius(s::Sphere)
    isflat(s) && throw(DomainError(s, "a plane has no radius"))
    r2 = _radius2(s)
    r2 < 0 && throw(DomainError(s, "an imaginary sphere has an imaginary radius $(sqrt(-r2))im"))
    sqrt(r2)
end

"""
    normal(pl::Sphere)
    normal(c::Circle)

Unit normal `(nx, ny, nz)` of a plane, or of the plane containing a circle.
"""
function normal(s::Sphere)
    a, b, c, _ = coordinates(s)
    n = sqrt(a^2 + b^2 + c^2)
    (a / n, b / n, c / n)
end

"""
    signed_distance(p::Point, s::Sphere)

Signed distance from a plane (positive on the side of its normal), or for a round sphere
the distance from the sphere, positive outside.
"""
function signed_distance(p::Point, s::Sphere)
    if isflat(s)
        a, b, c, _ = coordinates(s)
        return _dot(normalize(_finite(p)).mv, s.mv) / sqrt(a^2 + b^2 + c^2)
    end
    distance(p, center(s)) - radius(s)
end
signed_distance(s::Sphere, p::Point) = signed_distance(p, s)
distance(p::Point, s::Sphere) = abs(signed_distance(p, s))
distance(s::Sphere, p::Point) = distance(p, s)

function power(p::Point, s::Sphere)
    isflat(s) && throw(DomainError(s, "the power of a point is defined for round spheres"))
    -2 * _dot(normalize(_finite(p)).mv, normalize(s).mv)
end

"""
    angle(s1::Sphere, s2::Sphere)

Intersection angle of two spheres or planes in `[0, π]`.
"""
function Base.angle(a::Sphere, b::Sphere)
    na, nb = _dot(a.mv, a.mv), _dot(b.mv, b.mv)
    (na <= 0 || nb <= 0) && throw(DomainError((a, b), "angles are defined between real spheres"))
    acos(clamp(_dot(a.mv, b.mv) / sqrt(na * nb), -1, 1))
end

# ---------------------------------------------------------------------------------------
# Circles and lines

isflat(c::Circle) = _isflat(_outer(c.mv))
isimaginary(c::Circle) = !isflat(c) && _radius2(_outer(c.mv), 3) < 0
normalize(c::Circle) = _normalize_by(c, sqrt(sum(abs2, coefficients(c.mv))))

function center(c::Circle)
    isflat(c) && throw(DomainError(c, "a line has no center"))
    Point(_center(_outer(c.mv))...)
end
function radius(c::Circle)
    isflat(c) && throw(DomainError(c, "a line has no radius"))
    r2 = _radius2(_outer(c.mv), 3)
    r2 < 0 && throw(DomainError(c, "an imaginary circle has an imaginary radius $(sqrt(-r2))im"))
    sqrt(r2)
end

"""
    carrier(c::Circle)

The plane containing a round circle.
"""
function carrier(c::Circle)
    isflat(c) && throw(DomainError(c, "a line lies in many planes"))
    Sphere(_inner(_outer(c.mv) ∧ _ei))
end
normal(c::Circle) = normal(carrier(c))

"""
    direction(l::Circle)

Unit direction `(dx, dy, dz)` of a line; `Line(p, q)` has direction `q - p`.
"""
function direction(l::Circle)
    isflat(l) || throw(DomainError(l, "a round circle has no direction"))
    d = -((_eo ∧ _ei) ⨼ _outer(l.mv))
    v = (_coef(d, _e1), _coef(d, _e2), _coef(d, _e3))
    n = sqrt(sum(abs2, v))
    v ./ n
end

_unit_sphere(p::Point) = Sphere(p, 1)
_foot(p::Point, l::Circle) = center(l ∧ _unit_sphere(p))

"""
    project(p::Point, x)

The point of the sphere, plane, circle or line `x` closest to `p`.
"""
function project(p::Point, s::Sphere)
    isflat(s) && return center(Circle(s.mv ∧ _unit_sphere(p).mv))
    _radial(p, center(s), radius(s))
end
function project(p::Point, c::Circle)
    isflat(c) && return _foot(p, c)
    q = project(p, carrier(c))
    _radial(q, center(c), radius(c))
end
function _radial(p::Point, c::Point, r)
    (x, y, z), (cx, cy, cz) = coordinates(p), coordinates(c)
    d = sqrt((x - cx)^2 + (y - cy)^2 + (z - cz)^2)
    iszero(d) && throw(DomainError(p, "the center has no unique closest point"))
    Point(cx + r * (x - cx) / d, cy + r * (y - cy) / d, cz + r * (z - cz) / d)
end
distance(p::Point, c::Circle) = distance(p, project(p, c))
distance(c::Circle, p::Point) = distance(p, c)

circumcircle(p::Point, q::Point, r::Point) = Circle(p, q, r)

# ---------------------------------------------------------------------------------------
# Joins and meets

"""
    p ∨ q              # point pair
    p ∨ q ∨ r          # circle through three points (a line if collinear)
    p ∨ q ∨ r ∨ s      # sphere through four points (a plane if coplanar)
"""
Base.join(pp::PointPair, r::Point) = Circle(_inner(_outer(pp.mv) ∧ r.mv))
Base.join(c::Circle, r::Point) = Sphere(_inner(_outer(c.mv) ∧ r.mv))
Base.join(p::Point, x::Union{PointPair,Circle}) = join(x, p)
∨(x::Union{PointPair,Circle}, p::Point) = join(x, p)
∨(p::Point, x::Union{PointPair,Circle}) = join(x, p)

"""
    s1 ∧ s2            # circle where two spheres (or planes) meet
    c ∧ s, s ∧ c       # point pair where a circle (or line) crosses a sphere (or plane)
"""
meet(a::Sphere, b::Sphere) = Circle(a.mv ∧ b.mv)
meet(c::Circle, s::Sphere) = PointPair(c.mv ∧ s.mv)
meet(s::Sphere, c::Circle) = meet(c, s)
∧(a::Sphere, b::Sphere) = meet(a, b)
∧(c::Circle, s::Sphere) = meet(c, s)
∧(s::Sphere, c::Circle) = meet(s, c)

# ---------------------------------------------------------------------------------------
# Versors

(V::Versor)(p::Point) = Point(V.mv ≀ p.mv)
(V::Versor)(s::Sphere) = Sphere(V.mv ≀ s.mv)
(V::Versor)(c::Circle) = Circle(V.mv ≀ c.mv)
(V::Versor)(pp::PointPair) = PointPair(V.mv ≀ pp.mv)

"""
    rotation(axis::Circle, θ)

Rotation by `θ` about the line `axis` (right-handed about its [`direction`](@ref CliffordGeometry.direction)).
"""
function rotation(axis::Circle, θ::Real)
    d = direction(axis)
    s, c = sincos(θ / 2)
    B = (d[1] * _e1 + d[2] * _e2 + d[3] * _e3) * _E123
    t = _translator(_foot(Point(0, 0, 0), axis))
    t * Versor{:even}(c - s * B) * inv(t)
end

"""
    inversion(s::Sphere)

Inversion in the sphere `s` (reflection if `s` is a plane).
"""
inversion(s::Sphere) = normalize(Versor{:odd}(s.mv))

"""
    reflection(pl::Sphere)

Reflection in the plane `pl` (inversion if `pl` is a round sphere).
"""
reflection(s::Sphere) = inversion(s)

"""
    reflect(x, s::Sphere)

Inverts a point, sphere, circle or point pair in the sphere `s`, or reflects it in the
plane `s`.
"""
reflect(x::Union{Point,Sphere,Circle,PointPair}, s::Sphere) = inversion(s)(x)

# ---------------------------------------------------------------------------------------
# Display and plotting

function _showradius(io, r2)
    r2 < 0 ? (_s(io, sqrt(-r2)); print(io, "im")) : _s(io, sqrt(r2))
end

function Base.show(io::IO, s::Sphere)
    if isflat(s)
        print(io, "Plane("); _tuple(io, coordinates(s)); print(io, ")")
    else
        print(io, "Sphere("); show(io, center(s)); print(io, ", "); _showradius(io, _radius2(s)); print(io, ")")
    end
end

function Base.show(io::IO, c::Circle)
    if isflat(c)
        p = _foot(Point(0, 0, 0), c)
        x, y, z = coordinates(p)
        dx, dy, dz = direction(c)
        print(io, "Line("); show(io, p); print(io, ", "); show(io, Point(x + dx, y + dy, z + dz)); print(io, ")")
    else
        X = _outer(c.mv)
        print(io, "Circle("); show(io, Point(_center(X)...)); print(io, ", ("); _tuple(io, normal(c)); print(io, "), ")
        _showradius(io, _radius2(X, 3)); print(io, ")")
    end
end

function primitives(s::Sphere)
    if isflat(s)
        n = normal(s)
        return Primitive[PlanePrim(_vec(coordinates(project(Point(0, 0, 0), s))), _vec(n))]
    end
    isimaginary(s) && return Primitive[]
    Primitive[SpherePrim(_vec(coordinates(center(s))), Float64(radius(s)))]
end
function primitives(c::Circle)
    isflat(c) && return Primitive[LinePrim(_vec(coordinates(_foot(Point(0, 0, 0), c))), _vec(direction(c)))]
    isimaginary(c) && return Primitive[]
    Primitive[CirclePrim(_vec(coordinates(center(c))), Float64(radius(c)), _vec(normal(c)))]
end

end
