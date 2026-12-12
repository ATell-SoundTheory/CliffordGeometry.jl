"""
    CliffordGeometry.LSG2D

Lie sphere geometry of the plane in Cl(3,2) (basis `e1, e2, e₊, e₋, e₅` with
`e₊² = 1`, `e₋² = e₅² = -1`; `e∞ = e₋ + e₊`, `e₀ = (e₋ - e₊)/2` as in [`CGA2D`](@ref CliffordGeometry.CGA2D)).

Lie sphere geometry treats oriented circles, oriented lines and points alike: all of them
are *cycles*, represented by null vectors of Cl(3,2), and two cycles are in *oriented contact*
(touch with matching orientations at the point of contact) exactly when their inner product
vanishes. Tangency problems therefore become linear algebra, and transformations that preserve
oriented contact (Lie transformations) can map circles to points or lines.

Objects:
- [`Cycle`](@ref CliffordGeometry.LSG2D.Cycle): an oriented circle `c + ½(c² - r²) e∞ + e₀ + r e₅`
  (counterclockwise for `r > 0`), a point (`r = 0`), an oriented line `n + d e∞ + e₅` (unit normal
  `n`, `n ⋅ x = d`, traversed with the normal on its left) or the point at infinity `e∞`. Create
  them with [`Point`](@ref CliffordGeometry.LSG2D.Point), [`Circle`](@ref CliffordGeometry.LSG2D.Circle),
  [`Line`](@ref CliffordGeometry.LSG2D.Line) and [`Infinity`](@ref CliffordGeometry.LSG2D.Infinity).
- [`Versor`](@ref CliffordGeometry.LSG2D.Versor): a Lie transformation: the Möbius transformations
  of [`CGA2D`](@ref CliffordGeometry.CGA2D) (translations, rotations, dilations, inversions) and the
  Laguerre [`offset`](@ref CliffordGeometry.LSG2D.offset), which grows all radii by the same amount.

```julia
using CliffordGeometry.LSG2D
a = Circle(0, 0, 1)                   # counterclockwise unit circle
istangent(a, Circle(3, 0, -2))        # true: external contact needs opposite orientations
istangent(a, Circle(3, 0, 2))         # false
istangent(a, Line(0, 1, -1))          # true: the line y = -1, traversed in +x direction
offset(0.5)(a)                        # Circle(0.0, 0.0, 1.5)
apollonius(Circle(-2, 0, 1), Circle(2, 0, 1), Circle(0, 3, 1))   # the oriented tangent circles
```
"""
module LSG2D

using CliffordAlgebras
using CliffordAlgebras: MultiVector
using ..CliffordGeometry
using ..CliffordGeometry: Transformation, CGA2D
using ..CliffordGeometry: _gradeblock, _evenblock, _oddblock, _relayout, _coef, _numtype, _tol, _vec, _unpack
using ..CliffordGeometry: _s, _tuple, Primitive, PointPrim, LinePrim, CirclePrim, ArrowPrim
import ..CliffordGeometry: multivector, coordinates, weight, center, radius, normal, distance, primitives,
    inversion
import LinearAlgebra
import LinearAlgebra: normalize

export draw, draw!
export Cycle, Point, Circle, Line, Infinity, Versor
export multivector, coordinates, weight, center, radius, normal, distance, normalize
export ispoint, iscircle, isline, isinfinity, flip, istangent, tangent_length, apollonius, conformal
export translation, rotation, dilation, inversion, offset

"The algebra Cl(3,2) used by this frontend."
const ALGEBRA = CliffordAlgebra(3, 2, 0, (:e1, :e2, :e₊, :e₋, :e₅))
const CA = typeof(ALGEBRA)
const _e1, _e2, _ep, _em, _e5 = ALGEBRA.e1, ALGEBRA.e2, ALGEBRA.e₊, ALGEBRA.e₋, ALGEBRA.e₅
const _ei = _em + _ep
const _eo = (_em - _ep) / 2
const _G1 = _gradeblock(CA, 1)
const _BASIS1 = map(i -> basevector(CA, i), _G1)
const _EV, _OD = _evenblock(CA), _oddblock(CA)
const _NV = length(_EV)

const VecMV{T} = MultiVector{CA,T,_G1,5}

_dot(a, b) = scalar(a ⋅ b)

"""
    Cycle(mv::MultiVector)

An oriented circle, oriented line, point, or the point at infinity, represented by a null
vector of Cl(3,2). Cycles are projective: `c` and `s * c` represent the same cycle for any
nonzero `s`. Construct them with [`Point`](@ref CliffordGeometry.LSG2D.Point),
[`Circle`](@ref CliffordGeometry.LSG2D.Circle), [`Line`](@ref CliffordGeometry.LSG2D.Line) and
[`Infinity`](@ref CliffordGeometry.LSG2D.Infinity).
"""
struct Cycle{T<:Real} <: GeometricObject
    mv::VecMV{T}
    Cycle{T}(mv::VecMV{T}) where {T<:Real} = new{T}(mv)
end
Cycle(mv::MultiVector{CA,T}) where {T} = Cycle{T}(_relayout(VecMV{T}, mv))

"""
    Point(x, y)
    Point(v::AbstractVector), Point(t::Tuple)

The point `(x, y)`: a cycle of radius zero.
"""
Point(x::Real, y::Real) = Circle(x, y, 0)
Point(v::Union{AbstractVector,Tuple}) = Point(_unpack(v, Val(2))...)

"""
    Circle(x, y, r)
    Circle(center::Cycle, r)

The circle with center `(x, y)` and signed radius `r`: counterclockwise for `r > 0`, clockwise
for `r < 0`, the point `(x, y)` for `r = 0`.
"""
function Circle(x::Real, y::Real, r::Real)
    T = _numtype(x, y, r)
    x, y, r = T(x), T(y), T(r)
    Cycle(x * _e1 + y * _e2 + ((x^2 + y^2 - r^2) / 2) * _ei + _eo + r * _e5)
end
Circle(c::Cycle, r::Real) = (ispoint(c) || throw(ArgumentError("the center must be a point")); Circle(center(c)..., r))

"""
    Line(nx, ny, d)
    Line(p::Cycle, q::Cycle)

The oriented line `nx x + ny y = d` (the normal is normalized), traversed so that the normal
points to its left; or the line through the points `p` and `q`, traversed from `p` to `q`.
Counterclockwise circles touch an oriented line from its left side.
"""
function Line(nx::Real, ny::Real, d::Real)
    T = _numtype(nx, ny, d)
    n = hypot(T(nx), T(ny))
    iszero(n) && throw(ArgumentError("the normal must be nonzero"))
    Cycle((T(nx) / n) * _e1 + (T(ny) / n) * _e2 + (T(d) / n) * _ei + _e5)
end
function Line(p::Cycle, q::Cycle)
    (ispoint(p) && ispoint(q)) || throw(ArgumentError("expected two points"))
    (px, py), (qx, qy) = center(p), center(q)
    # the normal is the direction rotated counterclockwise by a quarter turn
    nx, ny = -(qy - py), qx - px
    Line(nx, ny, nx * px + ny * py)
end

"""
    Infinity()

The point at infinity `e∞`, which lies on every line.
"""
Infinity() = Cycle(1.0 * _ei)

# Coefficients along e∞, e₀ and e₅, and the Euclidean part.
_cinf(m) = -_dot(m, _eo)
_czero(m) = -_dot(m, _ei)
_cfive(m) = -_dot(m, _e5)
_euclid(m) = (_coef(m, _e1), _coef(m, _e2))

"""
    weight(c::Cycle)

The coefficient of `e₀`: nonzero for circles and points, zero for lines and infinity.
"""
weight(c::Cycle) = _czero(c.mv)

_scale(c::Cycle) = sqrt(sum(abs2, coefficients(c.mv)))
_iszero(x, c::Cycle) = abs(x) <= _tol(typeof(x)) * _scale(c)

isinfinity(c::Cycle) = _iszero(weight(c), c) && _iszero(_cfive(c.mv), c) && _iszero(hypot(_euclid(c.mv)...), c)
isline(c::Cycle) = _iszero(weight(c), c) && !isinfinity(c)
ispoint(c::Cycle) = !_iszero(weight(c), c) && _iszero(_cfive(c.mv), c)
iscircle(c::Cycle) = !_iszero(weight(c), c) && !ispoint(c)

"""
    normalize(c::Cycle)

The representative with `e₀` coefficient 1 (circles and points), `e₅` coefficient 1 (lines) or
`e∞` coefficient 1 (infinity).
"""
function normalize(c::Cycle)
    m = c.mv
    s = !_iszero(weight(c), c) ? weight(c) : !_iszero(_cfive(m), c) ? _cfive(m) : _cinf(m)
    Cycle(m / s)
end

"""
    center(c::Cycle)
    radius(c::Cycle)

Center `(x, y)` and signed radius of a circle or point (radius zero).
"""
center(c::Cycle) = (w = weight(c); _euclid(c.mv) ./ w)
radius(c::Cycle) = _cfive(c.mv) / weight(c)

"""
    normal(l::Cycle)
    distance(l::Cycle)

Unit normal `n` and signed distance `d` of an oriented line `n ⋅ x = d`.
"""
normal(l::Cycle) = (f = _cfive(l.mv); _euclid(l.mv) ./ f)
distance(l::Cycle) = _cinf(l.mv) / _cfive(l.mv)

"""
    coordinates(c::Cycle)

`(x, y, r)` of a circle or point, `(nx, ny, d)` of a line, `()` for infinity.
"""
function coordinates(c::Cycle)
    isinfinity(c) && return ()
    isline(c) && return (normal(c)..., distance(c))
    (center(c)..., radius(c))
end

"""
    flip(c::Cycle)

The cycle with the opposite orientation (a point is its own flip).
"""
flip(c::Cycle) = Cycle(c.mv - 2 * _cfive(c.mv) * _e5)

"""
    istangent(a::Cycle, b::Cycle; rtol)

Whether `a` and `b` are in oriented contact: they touch, and their orientations agree at the
point of contact (two points touch only if they coincide; a point touches the cycles through
it).
"""
istangent(a::Cycle, b::Cycle; rtol::Real = sqrt(_tol(Float64))) =
    abs(_dot(a.mv, b.mv)) <= rtol * _scale(a) * _scale(b)

"""
    tangent_length(a::Cycle, b::Cycle)

Length of the common tangent segment of two oriented circles or points,
`√(|c_a - c_b|² - (r_a - r_b)²)`, the Lie-invariant "distance" of Laguerre geometry; zero for
cycles in oriented contact. Throws a `DomainError` if there is no common oriented tangent.
"""
function tangent_length(a::Cycle, b::Cycle)
    t2 = -2 * _dot(normalize(a).mv, normalize(b).mv)
    t2 >= -_tol(typeof(t2)) * (1 + abs(t2)) || throw(DomainError((a, b), "the cycles have no common oriented tangent"))
    sqrt(max(t2, zero(t2)))
end

"""
    apollonius(a::Cycle, b::Cycle, c::Cycle; orientations = :given)

Cycles in oriented contact with all of `a`, `b` and `c` (Apollonius' problem), as a vector of
up to two cycles. With `orientations = :all`, all orientations of `b` and `c` are tried,
giving up to eight solutions: the circles tangent to three unoriented circles.
"""
function apollonius(a::Cycle, b::Cycle, c::Cycle; orientations::Symbol = :given)
    orientations in (:given, :all) || throw(ArgumentError("orientations must be :given or :all"))
    orientations === :given && return _apollonius(a, b, c)
    sols = Cycle[]
    for bb in (b, flip(b)), cc in (c, flip(c))
        for s in _apollonius(a, bb, cc)
            any(t -> t ≈ s || t ≈ flip(s), sols) || push!(sols, s)
        end
    end
    sols
end

_metric() = [_dot(u, v) for u in _BASIS1, v in _BASIS1]

function _apollonius(a::Cycle, b::Cycle, c::Cycle)
    G = _metric()
    A = reduce(vcat, (collect(coefficients(normalize(x).mv))' * G for x in (a, b, c)))
    N = LinearAlgebra.nullspace(A)
    size(N, 2) == 2 || throw(ArgumentError("degenerate configuration: the cycles are not independent"))
    λ, V = LinearAlgebra.eigen(LinearAlgebra.Symmetric(N' * G * N))
    sols = Cycle[]
    λ[1] * λ[2] <= 0 || return sols
    for σ in (1, -1)
        x = N * (V[:, 1] * sqrt(abs(λ[2])) + σ * V[:, 2] * sqrt(abs(λ[1])))
        s = Cycle(sum(x[i] * _BASIS1[i] for i in eachindex(x)))
        (isinfinity(s) || any(t -> t ≈ s, sols)) || push!(sols, normalize(s))
    end
    sols
end

# ---------------------------------------------------------------------------------------
# Lie transformations

"""
    Versor

A Lie transformation of cycles, acting by the sandwich product. Even versors include the
Möbius transformations [`translation`](@ref CliffordGeometry.LSG2D.translation),
[`rotation`](@ref CliffordGeometry.LSG2D.rotation) and [`dilation`](@ref CliffordGeometry.LSG2D.dilation)
and the Laguerre [`offset`](@ref CliffordGeometry.LSG2D.offset); [`inversion`](@ref CliffordGeometry.LSG2D.inversion)
is odd. Any [`CGA2D.Versor`](@ref CliffordGeometry.CGA2D.Versor) lifts with `Versor(V)`. Apply by
calling, `V(c)`; compose with `*`.
"""
struct Versor{P,T<:Real,M<:MultiVector{CA,T}} <: Transformation
    mv::M
    function Versor{P}(mv::MultiVector{CA,T}) where {P,T<:Real}
        P in (:even, :odd) || throw(ArgumentError("versor parity must be :even or :odd"))
        m = _relayout(MultiVector{CA,T,P === :even ? _EV : _OD,_NV}, mv)
        new{P,T,typeof(m)}(m)
    end
end
Versor() = Versor{:even}(MultiVector(CA, 1.0))

# Cl(3,1) embeds into Cl(3,2): every basis blade is the product of its generators, and the
# first four generators of both algebras coincide.
function _embed(m::MultiVector)
    B = CliffordAlgebras._basis(typeof(algebra(m)))
    gens = (_e1, _e2, _ep, _em)
    sum(c * prod((gens[g] for g in B.blades[i]); init = MultiVector(CA, 1.0))
        for (i, c) in zip(baseindices(m), coefficients(m)))
end

Versor(V::CGA2D.Versor{P}) where {P} = Versor{P}(_embed(multivector(V)))

(V::Versor)(c::Cycle) = Cycle(V.mv ≀ c.mv)
_odd(P, Q) = (P === :odd) ⊻ (Q === :odd) ? :odd : :even
Base.:*(V::Versor{P}, W::Versor{Q}) where {P,Q} = Versor{_odd(P, Q)}(V.mv * W.mv)
Base.inv(V::Versor{P}) where {P} = Versor{P}(reverse(V.mv) / scalar(V.mv * reverse(V.mv)))
Base.one(::Versor) = Versor()
CliffordGeometry._unoriented(::Versor) = true
function normalize(V::Versor{P}) where {P}
    s = scalar(V.mv * reverse(V.mv))
    iszero(s) && throw(DomainError(V, "cannot be normalized"))
    Versor{P}(V.mv / sqrt(abs(s)))
end

"""
    translation(dx, dy)
    rotation(α), rotation(center::Cycle, α)
    dilation(k), dilation(center::Cycle, k)

The Möbius transformations of [`CGA2D`](@ref CliffordGeometry.CGA2D), acting on cycles.
"""
translation(dx::Real, dy::Real) = Versor(CGA2D.translation(dx, dy))
rotation(α::Real) = Versor(CGA2D.rotation(α))
rotation(c::Cycle, α::Real) = Versor(CGA2D.rotation(CGA2D.Point(center(c)...), α))
dilation(k::Real) = Versor(CGA2D.dilation(k))
dilation(c::Cycle, k::Real) = Versor(CGA2D.dilation(CGA2D.Point(center(c)...), k))
@doc (@doc translation) rotation
@doc (@doc translation) dilation

"""
    inversion(c::Cycle)

Inversion in the circle `c` (reflection if `c` is a line). Like the point map, it reverses
orientations: the image of a cycle is traversed in the order of the images of its points.
"""
# The CGA2D inversion leaves e₅ alone; composing with the reflection in e₅ (`flip`) makes the
# orientation follow the (orientation-reversing) point map.
inversion(c::Cycle) = Versor(CGA2D.inversion(conformal(c))) * Versor{:odd}(1.0 * _e5)

"""
    offset(δ)

The Laguerre transformation that adds `δ` to the signed radius of every circle (points become
circles of radius `δ`) and moves every oriented line by `δ` to its right, so that oriented
contact is preserved: the offset (parallel) curves of a configuration.
"""
offset(δ::Real) = Versor{:even}(1 + (float(δ) / 2) * (_ei * _e5))

"""
    conformal(c::Cycle)

The unoriented [`CGA2D`](@ref CliffordGeometry.CGA2D) object of a cycle: a `CGA2D.Point`, or a
`CGA2D.Circle` for circles and lines.
"""
function conformal(c::Cycle)
    ispoint(c) && return CGA2D.Point(center(c)...)
    isinfinity(c) && return CGA2D.Infinity()
    if isline(c)
        (nx, ny), d = normal(c), distance(c)
        return CGA2D.Line(nx, ny, -d)
    end
    CGA2D.Circle(CGA2D.Point(center(c)...), abs(radius(c)))
end

# ---------------------------------------------------------------------------------------
# Display and plotting

function Base.show(io::IO, c::Cycle)
    isinfinity(c) && return print(io, "Infinity()")
    name = isline(c) ? "Line(" : ispoint(c) ? "Point(" : "Circle("
    xs = ispoint(c) ? center(c) : coordinates(c)
    print(io, name); _tuple(io, xs); print(io, ")")
end
Base.show(io::IO, V::Versor{P}) where {P} = (print(io, "Versor{:", P, "}("); show_multivector(io, V.mv); print(io, ")"))

function primitives(c::Cycle)
    isinfinity(c) && return Primitive[]
    if ispoint(c)
        return Primitive[PointPrim(_vec(center(c)))]
    elseif isline(c)
        n, d = _vec(normal(c)), distance(c)
        p, dir = d * n, [n[2], -n[1]]
        return Primitive[LinePrim(p, dir), ArrowPrim(p - dir / 4, dir / 2)]
    end
    x, r = _vec(center(c)), radius(c)
    # an arrow at the rightmost point shows the orientation
    Primitive[CirclePrim(x, abs(r), Float64[]), ArrowPrim(x + [abs(r), 0], [0, r / 3])]
end

end
