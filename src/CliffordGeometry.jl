"""
    CliffordGeometry

Typed geometric frontends for [CliffordAlgebras.jl](https://github.com/ATell-SoundTheory/CliffordAlgebras.jl).

Each submodule wraps one geometric algebra and represents its geometric objects (points,
lines, circles, motors, …) as small immutable types around a `MultiVector`, so that
operations dispatch on what an object *is*:

| Submodule | Algebra | Objects |
|-----------|---------|---------|
| [`PGA2D`](@ref CliffordGeometry.PGA2D) | Cl(2,0,1) | `Point`, `Line`, `Motor` |
| [`PGA3D`](@ref CliffordGeometry.PGA3D) | Cl(3,0,1) | `Point`, `Line`, `Plane`, `Motor` |
| [`CGA2D`](@ref CliffordGeometry.CGA2D) | Cl(3,1)   | `Point`, `Circle`, `PointPair`, `Versor` |
| [`CGA3D`](@ref CliffordGeometry.CGA3D) | Cl(4,1)   | `Point`, `Sphere`, `Circle`, `PointPair`, `Versor` |
| [`LSG2D`](@ref CliffordGeometry.LSG2D) | Cl(3,2)   | `Cycle` (oriented circles, lines, points), `Versor` |
| [`VGA2D`](@ref CliffordGeometry.VGA2D) | Cl(2)     | `Vector2`, `Rotor` |
| [`VGA3D`](@ref CliffordGeometry.VGA3D) | Cl(3)     | `Vector3`, `Bivector3`, `Rotor` |
| [`STA`](@ref CliffordGeometry.STA)     | Cl(1,3)   | `FourVector`, `Field`, `Lorentz` |
| [`CSTA`](@ref CliffordGeometry.CSTA)   | Cl(2,4)   | `Event`, `Versor`, `Twistor` |

The generic verbs (`meet`, `join`, `distance`, `project`, `reflect`, …) are defined here and
shared by all frontends.
"""
module CliffordGeometry

using CliffordAlgebras
using CliffordAlgebras: MultiVector, CliffordAlgebra
import CliffordAlgebras: ∧, ∨
# meet, project and reject extend the CliffordAlgebras functions (which act on blades), so
# that loading both packages does not make the names ambiguous.
import CliffordAlgebras: meet, project, reject
import LinearAlgebra
import LinearAlgebra: normalize

export GeometricObject, LinearObject
export multivector, coordinates, isideal, isflat, isimaginary, weight
export meet, distance, signed_distance, signed_angle
export project, reject, reflect, perpendicular, parallel, midpoint, bisector, bisectors
export center, radius, normal, direction, points, carrier, power
export area, perimeter, centroid, incenter, circumcenter, orthocenter, incircle, circumcircle
export inversion, reflection, motor, interpolate, homogeneous_matrix
export normalize, ∧, ∨
export draw, draw!

"""
    GeometricObject

Supertype of all typed geometric objects. Every object wraps a `MultiVector` with a fixed
coefficient layout; [`multivector`](@ref CliffordGeometry.multivector) returns it.
"""
abstract type GeometricObject end

"""
    Transformation <: GeometricObject

Supertype of versor-based transformations (motors, rotors, Lorentz transformations, …).
A transformation `T` is applied to an object `x` by calling it, `T(x)`, and transformations
compose with `*` (`(T1 * T2)(x) == T1(T2(x))`).
"""
abstract type Transformation <: GeometricObject end

"""
    multivector(x::GeometricObject)

Returns the `MultiVector` that represents `x` in its geometric algebra.
"""
multivector(x::GeometricObject) = getfield(x, :mv)

CliffordAlgebras.algebra(x::GeometricObject) = CliffordAlgebras.algebra(multivector(x))

_kind(x) = Base.typename(typeof(x))

Base.:(==)(a::GeometricObject, b::GeometricObject) = _kind(a) === _kind(b) && multivector(a) == multivector(b)
Base.hash(x::GeometricObject, h::UInt) = hash(multivector(x), hash(_kind(x).name, h))
Base.zero(x::GeometricObject) = (m = multivector(x); typeof(x)(_relayout(typeof(m), zero(m))))
Base.eltype(::Type{<:GeometricObject}) = Any
Base.eltype(x::GeometricObject) = eltype(multivector(x))
Base.broadcastable(x::GeometricObject) = Ref(x)
Base.iszero(x::GeometricObject) = iszero(multivector(x))

"""
    isapprox(a::GeometricObject, b::GeometricObject; atol = 1e-8, rtol = 1e-8)

Geometric equality up to the projective scale: both objects are normalized before their
coefficients are compared. Transformations `T` and `-T` act identically and compare equal,
and so do unoriented objects (e.g. conformal circles) `x` and `-x`.
"""
function Base.isapprox(a::GeometricObject, b::GeometricObject; atol::Real = 1e-8, rtol::Real = 1e-8)
    _kind(a) === _kind(b) || return false
    ca = collect(coefficients(multivector(normalize(a))))
    cb = collect(coefficients(multivector(normalize(b))))
    isapprox(ca, cb; atol, rtol) || (_unoriented(a) && isapprox(ca, -cb; atol, rtol))
end

# Objects whose sign carries no geometric meaning compare equal to their negatives.
_unoriented(::GeometricObject) = false
_unoriented(::Transformation) = true

"""
    LinearObject <: GeometricObject

Supertype of objects that form a vector space and whose magnitude matters (vectors,
bivectors, four-vectors, field strengths). They support `+`, `-`, multiplication and
division by scalars, and `≈` compares them exactly rather than up to scale.
"""
abstract type LinearObject <: GeometricObject end

_wrap(x::GeometricObject, mv) = typeof(x).name.wrapper(mv)
Base.:+(a::LinearObject, b::LinearObject) =
    _kind(a) === _kind(b) ? _wrap(a, multivector(a) + multivector(b)) : throw(MethodError(+, (a, b)))
Base.:-(a::LinearObject, b::LinearObject) = a + (-b)
Base.:-(a::LinearObject) = _wrap(a, -multivector(a))
Base.:*(s::Real, a::LinearObject) = _wrap(a, s * multivector(a))
Base.:*(a::LinearObject, s::Real) = s * a
Base.:/(a::LinearObject, s::Real) = _wrap(a, multivector(a) / s)

function Base.isapprox(a::LinearObject, b::LinearObject; atol::Real = 1e-8, rtol::Real = 1e-8)
    _kind(a) === _kind(b) || return false
    isapprox(collect(coefficients(multivector(a))), collect(coefficients(multivector(b))); atol, rtol)
end

# ---------------------------------------------------------------------------------------
# Fixed coefficient layouts. Every object type stores its multivector with one constant set
# of basis indices, which keeps all operations type stable.

"""
    _gradeblock(CA, k)

Basis indices of the grade-`k` blades of the algebra type `CA` (indices are ordered by grade).
"""
function _gradeblock(::Type{CA}, k::Integer) where {CA<:CliffordAlgebra}
    n = order(CA)
    lo = 1 + sum((binomial(n, j) for j in 0:k-1); init = 0)
    Tuple(lo:lo+binomial(n, k)-1)
end

_gradesblock(::Type{CA}, ks) where {CA} = Tuple(sort!(collect(Iterators.flatten(_gradeblock(CA, k) for k in ks))))
_evenblock(::Type{CA}) where {CA} = _gradesblock(CA, 0:2:order(CA))
_oddblock(::Type{CA}) where {CA} = _gradesblock(CA, 1:2:order(CA))

"""
    _relayout(MultiVector{CA,T,BI,K}, mv)

Re-expresses `mv` in the layout `BI`, converting the coefficients to `T`. Components outside
`BI` are dropped, so this doubles as a projection.
"""
@generated function _relayout(::Type{MultiVector{CA,T,BI,K}}, mv::MultiVector{CA,S,BIx}) where {CA,T,BI,K,S,BIx}
    args = map(BI) do i
        n = findfirst(==(i), BIx)
        n === nothing ? :(zero($T)) : :(convert($T, coefficients(mv)[$n]))
    end
    :(MultiVector{CA,T,BI,K}(($(args...),)))
end
_relayout(::Type{MultiVector{CA,T,BI,K}}, a::Real) where {CA,T,BI,K} = _relayout(MultiVector{CA,T,BI,K}, MultiVector(CA, a))

"""
    _coef(mv, blade)

Coefficient of `mv` along the signed basis blade `blade` (a single-component multivector
such as `e2 * e0`), so that `mv == Σ _coef(mv, b) * b`.
"""
@inline _coef(mv::MultiVector, b::MultiVector) = coefficients(b)[1] * coefficient(mv, baseindices(b)[1])

# Coefficient type used when objects are built from user-supplied numbers: integers become
# floats; rationals, BigFloats etc. are kept, so exact constructions stay exact.
_numtype(xs::Real...) = (T = promote_type(map(typeof, xs)...); T <: Integer ? float(T) : T)

_tol(::Type{T}) where {T<:AbstractFloat} = sqrt(eps(T))
_tol(::Type{T}) where {T} = 0

# Compact number display for `show` methods. Floating-point values within a few ulps of zero
# relative to `scale` (rounding noise such as 2.2e-16) print as 0.0, and so do negative zeros.
_snap(x::AbstractFloat, scale) = abs(x) <= 16 * eps(oftype(x, abs(scale))) ? zero(x) : x + zero(x)
_snap(x::Real, scale) = x
_s(io::IO, x::Real, scale = x) = show(IOContext(io, :compact => true), _snap(x, scale))
function _tuple(io::IO, xs)
    scale = maximum(abs, xs)
    for (i, x) in enumerate(xs)
        i > 1 && print(io, ", ")
        _s(io, x, scale)
    end
end

# The n coordinates of a vector or tuple as a tuple, for constructors such as Point(v).
function _unpack(v::Union{AbstractVector,Tuple}, ::Val{n}) where {n}
    length(v) == n || throw(DimensionMismatch("expected $n coordinates, got $(length(v))"))
    ntuple(i -> v[firstindex(v)+i-1], Val(n))
end

# Unit quaternion (w, x, y, z) of a 3×3 rotation matrix, by Shepperd's method.
function _quaternion(M::AbstractMatrix{<:Real})
    size(M) == (3, 3) || throw(DimensionMismatch("expected a 3×3 rotation matrix"))
    t = M[1, 1] + M[2, 2] + M[3, 3]
    if t > 0
        s = 2 * sqrt(t + 1)
        w, x, y, z = s / 4, (M[3, 2] - M[2, 3]) / s, (M[1, 3] - M[3, 1]) / s, (M[2, 1] - M[1, 2]) / s
    elseif M[1, 1] > M[2, 2] && M[1, 1] > M[3, 3]
        s = 2 * sqrt(1 + M[1, 1] - M[2, 2] - M[3, 3])
        w, x, y, z = (M[3, 2] - M[2, 3]) / s, s / 4, (M[1, 2] + M[2, 1]) / s, (M[1, 3] + M[3, 1]) / s
    elseif M[2, 2] > M[3, 3]
        s = 2 * sqrt(1 + M[2, 2] - M[1, 1] - M[3, 3])
        w, x, y, z = (M[1, 3] - M[3, 1]) / s, (M[1, 2] + M[2, 1]) / s, s / 4, (M[2, 3] + M[3, 2]) / s
    else
        s = 2 * sqrt(1 + M[3, 3] - M[1, 1] - M[2, 2])
        w, x, y, z = (M[2, 1] - M[1, 2]) / s, (M[1, 3] + M[3, 1]) / s, (M[2, 3] + M[3, 2]) / s, s / 4
    end
    n = sqrt(w^2 + x^2 + y^2 + z^2)
    (w / n, x / n, y / n, z / n)
end

function _normalize_by(x, s)
    iszero(s) && throw(DomainError(x, "cannot be normalized"))
    typeof(x).name.wrapper(multivector(x) / s)
end

# ---------------------------------------------------------------------------------------
# Generic verbs. Frontends add methods.

"""
    coordinates(x)

Euclidean coordinates of a geometric object, e.g. `(x, y)` for a 2D point or `(a, b, c)`
for the line `a x + b y + c = 0`. See the frontend documentation for each type.
"""
function coordinates end

"""
    weight(x)

The homogeneous weight of a point (zero for ideal points / directions).
"""
function weight end

"""
    isideal(x)

True if `x` lies entirely at infinity, e.g. an ideal point (a direction) in PGA.
"""
function isideal end

"""
    isflat(x)

True for flat conformal objects: lines and planes are circles and spheres through infinity.
"""
function isflat end

"""
    isimaginary(x)

True for conformal objects with negative squared radius (imaginary circles, spheres and
point pairs), which carry no real points.
"""
function isimaginary end

"""
    meet(a, b)
    a ∧ b

Intersection of two objects, e.g. the point where two lines meet.
"""
function meet end

"""
    join(a, b)
    a ∨ b

The smallest object containing both arguments, e.g. the line through two points.
"""
Base.join(a::GeometricObject, b::GeometricObject) = throw(MethodError(join, (a, b)))

"""
    distance(a, b)

Euclidean distance between two objects (the shortest distance between their points).
"""
function distance end

"""
    signed_distance(a, b)

Oriented distance, e.g. positive if a point lies on the side of a line its normal points to.
"""
function signed_distance end

"""
    angle(a, b)

Unsigned angle between two objects (lines, planes, directions, vectors) in radians.
"""
Base.angle(a::GeometricObject, b::GeometricObject) = throw(MethodError(angle, (a, b)))

"""
    signed_angle(a, b)

Counterclockwise angle from `a` to `b` in `(-π, π]`.
"""
function signed_angle end

"""
    project(x, onto)

Orthogonal projection of `x` onto `onto`, e.g. the foot of the perpendicular from a point
onto a line.
"""
function project end

"""
    reflect(x, mirror)

Reflection of `x` in `mirror` (a line, plane, point, circle, sphere, …).
"""
function reflect end

"""
    perpendicular(x, through)

The object perpendicular to `x` through `through`, e.g. the line perpendicular to a line
through a given point.
"""
function perpendicular end

"""
    parallel(x, through)

The object parallel to `x` through `through`.
"""
function parallel end

"""
    midpoint(a, b)

The point halfway between two points.
"""
function midpoint end

"""
    bisector(a, b)

The perpendicular bisector of two points: the set of points equidistant from both.
"""
function bisector end

"""
    bisectors(a, b)

Both angle bisectors of two lines (or planes), as a tuple.
"""
function bisectors end

"""
    center(x)

Center point of a circle, sphere or point pair, or the fixed point of a rotation.
"""
function center end

"""
    radius(x)

Radius of a circle, sphere or point pair. Imaginary objects have imaginary radius;
`radius` throws a `DomainError` for them.
"""
function radius end

"""
    normal(x)

Normal of a line, plane or circle.
"""
function normal end

"""
    direction(x)

Direction of a line (or other flat object).
"""
function direction end

"""
    points(x)

The points of a point pair (or of a flat point pair, one finite point and infinity).
"""
function points end

"""
    carrier(x)

The flat carrier of a round object, e.g. the plane containing a circle.
"""
function carrier end

"""
    power(p, x)

Power of the point `p` with respect to the circle or sphere `x`: `d² - r²`, where `d` is the
distance from `p` to the center.
"""
function power end

"""
    area(p1, p2, p3)
    area(points)

Signed area of a triangle or polygon, positive for counterclockwise orientation.
"""
function area end

"""
    perimeter(points)

Length of the closed polygon through `points`.
"""
function perimeter end

"""
    centroid(points...)

Center of mass of equally weighted points.
"""
function centroid end

"""
    incenter(p1, p2, p3)

Center of the inscribed circle of a triangle.
"""
function incenter end

"""
    circumcenter(p1, p2, p3)

Center of the circumscribed circle of a triangle.
"""
function circumcenter end

"""
    orthocenter(p1, p2, p3)

Intersection of the altitudes of a triangle.
"""
function orthocenter end

"""
    incircle(p1, p2, p3)

Inscribed circle of a triangle.
"""
function incircle end

"""
    circumcircle(p1, p2, p3)

Circumscribed circle of a triangle (or the circle through three points).
"""
function circumcircle end

"""
    inversion(x)

Conformal transformation that inverts in the circle or sphere `x`.
"""
function inversion end

"""
    reflection(mirror)

Transformation that reflects in `mirror`.
"""
function reflection end

"""
    motor(a => b)

The rigid motion that maps `a` onto `b` (e.g. two lines or two planes).
"""
function motor end

"""
    interpolate(T1, T2, t)

Interpolates between two transformations along the shortest path; `t = 0` gives `T1` and
`t = 1` gives `T2`.
"""
function interpolate end

"""
    homogeneous_matrix(M)

The homogeneous transformation matrix of a rigid motion `M` (3×3 in the plane, 4×4 in
space): `[R t; 0 1]` with the rotation matrix `R` and the translation `t`, so that it maps
homogeneous coordinates `(x, y, 1)` or `(x, y, z, 1)` of points like `M` does. The motor
constructor `Motor(H)` converts back.
"""
function homogeneous_matrix end

# ---------------------------------------------------------------------------------------
# Plotting. Objects describe themselves as primitives; the Makie and Plots extensions draw
# those.

abstract type Primitive end
struct PointPrim <: Primitive
    p::Vector{Float64}
end
"Infinite line through `p` with direction `d`."
struct LinePrim <: Primitive
    p::Vector{Float64}
    d::Vector{Float64}
end
"Circle with center `c`, radius `r` and (in 3D) unit normal `n`."
struct CirclePrim <: Primitive
    c::Vector{Float64}
    r::Float64
    n::Vector{Float64}
end
"Infinite plane through `p` with unit normal `n`."
struct PlanePrim <: Primitive
    p::Vector{Float64}
    n::Vector{Float64}
end
struct SpherePrim <: Primitive
    c::Vector{Float64}
    r::Float64
end
"Arrow from `o` along `v`."
struct ArrowPrim <: Primitive
    o::Vector{Float64}
    v::Vector{Float64}
end
"Oriented plane element at `o` spanned by `u` and `v` (drawn as a parallelogram)."
struct BivectorPrim <: Primitive
    o::Vector{Float64}
    u::Vector{Float64}
    v::Vector{Float64}
end

_vec(t) = Float64[t...]

"""
    primitives(x::GeometricObject) -> Vector{Primitive}

Drawing primitives for `x`, used by the plotting extensions. Objects without a drawable
geometry (transformations, imaginary objects, objects at infinity) return an empty vector.
"""
primitives(::GeometricObject) = Primitive[]
primitives(xs::Union{AbstractArray,Tuple}) = reduce(vcat, (primitives(x) for x in xs); init = Primitive[])

"""
    draw(objects...; kwargs...)
    draw!(ax, objects...; kwargs...)

Draws geometric objects with Makie (requires a Makie backend such as CairoMakie or
GLMakie to be loaded). `draw` creates a new figure with a 2D or 3D axis as appropriate;
`draw!` adds to an existing axis. Keyword arguments such as `color` and `linewidth` are
passed on to the Makie plotting functions; `extent` sets the half-size of the region in
which infinite lines and planes are drawn.

With Plots.jl, use `plot(objects...)` and `plot!(objects...)` instead.
"""
function draw end
@doc (@doc draw) function draw! end

include("PGA2D.jl")
include("PGA3D.jl")
include("CGA2D.jl")
include("CGA3D.jl")
include("VGA2D.jl")
include("LSG2D.jl")
include("VGA3D.jl")
include("STA.jl")
include("CSTA.jl")

end
